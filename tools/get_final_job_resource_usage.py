#!/usr/bin/env python3
"""Collect final Slurm statistics and plot job memory data collected by jobmem_watch.py."""

from __future__ import annotations

import argparse
import csv
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import datetime, timezone
import math
from email.utils import format_datetime
import os
from pathlib import Path
import re
import sys
import subprocess
import time
import tempfile
import textwrap

def load_plotting():
    """Load optional plotting libraries only when memory data are available."""
    global np, plt, mdates, PdfPages, LogNorm, Normalize, ScalarFormatter
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.colors import LogNorm, Normalize
    from matplotlib.ticker import ScalarFormatter


NODE_HEADER = ('timestamp_utc', 'elapsed', 'jobid', 'stepid', 'node', 'node_used',
               'node_available', 'mpi_current', 'mpi_peak')
SLURM_HEADER = ('timestamp_utc', 'elapsed', 'jobid', 'stepid', 'ntasks', 'ave_rss',
                'max_rss', 'max_rss_node', 'max_rss_task')
MEM_FIELDS = NODE_HEADER[5:]
MEM_LABELS = ('Whole-node used memory', 'Whole-node available memory',
              'MPI current memory', 'MPI peak memory')
UNIT_BYTES = {'MiB': 2**20, 'GiB': 2**30, 'TiB': 2**40}
PAGE_SIZE = (14.4, 8.1)


SEPARATOR = '=' * 87


def timestamp():
    return format_datetime(datetime.now().astimezone())


def determine_jobid(jobid=None):
    """Use explicit job ID or the original working-directory detection rules."""

    if not jobid:
        matches = []

        # Search for slurm-N.out files in the current directory.
        for path in Path.cwd().glob('slurm-*.out'):
            match = re.fullmatch(r'slurm-([0-9]+)\.out', path.name)
            if path.is_file() and match:
                matches.append(match.group(1))

        if len(matches) == 1:
            jobid = matches[0]
        elif len(matches) > 1:
            raise ValueError(
                'Multiple slurm-N.out files found.\n'
                'Please specify a job ID explicitly.'
            )
        elif Path('jobid.txt').is_file():
            with Path('jobid.txt').open(encoding='utf-8', newline='') as file:
                jobid = file.readline().rstrip('\n')
        else:
            raise ValueError('Neither slurm-N.out nor jobid.txt found.')

    if not re.fullmatch(r'[0-9]+', jobid):
        raise ValueError(f'Invalid job ID: {jobid}')

    return jobid


def run_section(report, title, *command):
    print(f'\n\n{SEPARATOR}\nBEGIN: {title}\n{SEPARATOR}', file=report)
    report.flush()

    try:
        result = subprocess.run(
            command,
            stdout=report,
            stderr=subprocess.STDOUT,
            check=False,
        )
        status = result.returncode
        if status < 0:
            status = 128 - status  # Bash convention for signal termination.
    except OSError as error:
        print(f'{command[0]}: {error}', file=report)
        status = 127 if isinstance(error, FileNotFoundError) else 126

    if status != 0:
        print(f'WARNING: {title} failed with exit status {status}', file=report)

    print(f'{SEPARATOR}\nEND: {title}\n{SEPARATOR}', file=report)


def collect_statistics(jobid):
    started = time.monotonic()
    script_name = Path(__file__).name
    script_path = Path(__file__).resolve()
    output_file = Path(f'resource_usage_{jobid}.txt')

    with output_file.open('w', encoding='utf-8') as report:
        print(f'Time stamp: {timestamp()}\n', file=report)
        print(f'Script file: {script_path}\n', file=report)
        print(f'START: {script_name}\n', file=report)
        print(f'Current folder: {Path.cwd()}', file=report)
        print(f'Job ID: {jobid}', file=report)

        run_section(
            report, 'sacct: basics', 'sacct',
            '--format=JobID,State,Elapsed,Submit,Start,End,AllocCPUS,ReqMem',
            '-j', jobid,
        )
        run_section(
            report, 'sacct: details', 'sacct',
            '--format=JobID,State,ExitCode,NTasks,MaxRSS,AveRSS,MaxRSSNode,MaxRSSTask',
            '-j', jobid,
        )
        run_section(report, 'seff', 'seff', '-d', jobid)
        run_section(report, 'sacct --long', 'sacct', '--long', '-j', jobid)
        run_section(report, 'sacct --format=ALL', 'sacct', '--format=ALL', '-j', jobid)
        run_section(report, 'scontrol show job', 'scontrol', 'show', 'job', jobid)

        print(f'\nFINISHED: {script_name}\n', file=report)
        print(f'Time stamp: {timestamp()}', file=report)
        elapsed = int(time.monotonic() - started)
        hours, remainder = divmod(elapsed, 3600)
        minutes, seconds = divmod(remainder, 60)
        print(f'Elapsed time: {hours:02d}:{minutes:02d}:{seconds:02d}\n', file=report)

    print(f'Report saved to: {output_file}')
    return 0


def warn(message):
    print(f'WARNING: {message}', file=sys.stderr)


@contextmanager
def read_lock(directory):
    """Cooperate with a running collector when its lock is available."""
    path = directory / '.jobmem.lock'
    try:
        import fcntl
    except ImportError:
        yield
        return
    try:
        lock = path.open('rb')
    except FileNotFoundError:
        yield
        return
    with lock:
        fcntl.flock(lock, fcntl.LOCK_SH)
        yield


def read_tsv(path, header):
    """Read complete records from a snapshot of a TSV file."""
    with path.open('r', encoding='utf-8', newline='') as stream:
        lines = stream.readlines()
    if lines and not lines[-1].endswith('\n'):
        warn(f'{path}: ignoring unterminated final line')
        lines.pop()
    if not lines:
        warn(f'{path}: no complete records')
        return []
    reader = csv.reader(lines, delimiter='\t', quoting=csv.QUOTE_NONE)
    if tuple(next(reader)) != header:
        raise ValueError(f'{path}: incompatible TSV header')
    result = []
    for number, row in enumerate(reader, 2):
        if len(row) != len(header):
            raise ValueError(f'{path}:{number}: expected {len(header)} columns')
        record = dict(zip(header, row))
        try:
            stamp = datetime.fromisoformat(record['timestamp_utc'].replace('Z', '+00:00'))
            if stamp.tzinfo is None:
                raise ValueError('timestamp must include a UTC offset')
            record['stamp'] = stamp.astimezone(timezone.utc)
            if not all(re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.-]*', record[k])
                       for k in ('jobid', 'stepid')):
                raise ValueError('invalid job or step identifier')
            for key in ('elapsed',) + (MEM_FIELDS if header == NODE_HEADER else ('ntasks', 'ave_rss', 'max_rss')):
                raw = record[key]
                if raw.lower() in ('nan', 'inf', '+inf', '-inf'):
                    record[key] = np.nan
                elif re.fullmatch(r'[0-9]+', raw):
                    record[key] = int(raw)
                else:
                    raise ValueError(f'invalid nonnegative integer for {key}: {raw!r}')
            if header == NODE_HEADER and record['node'] != path.stem[len('jobmem_nodes_'):]:
                raise ValueError('node column does not match filename')
        except (ValueError, OverflowError) as exc:
            raise ValueError(f'{path}:{number}: {exc}') from exc
        result.append(record)
    if not result:
        warn(f'{path}: header only')
    return result


def read_directory(directory):
    with read_lock(directory):
        nodes = []
        for path in sorted(directory.glob('jobmem_nodes_*.tsv')):
            nodes.extend(read_tsv(path, NODE_HEADER))
        path = directory / 'jobmem_slurm.tsv'
        slurm = read_tsv(path, SLURM_HEADER) if path.is_file() else []
    return nodes, slurm


def grouped(records, keys):
    groups = {}
    for row in records:
        groups.setdefault(tuple(row[key] for key in keys), []).append(row)
    return groups


@dataclass
class Series:
    stamps: list
    elapsed: np.ndarray
    names: list
    values: dict


def align(records, entity, fields, timeline=()):
    """Align by UTC snapshot, retaining missing entities as NaN."""
    stamps = sorted({r['stamp'] for r in records} | {r['stamp'] for r in timeline})
    names = sorted({r[entity] for r in records})
    ti = {stamp: i for i, stamp in enumerate(stamps)}
    ni = {name: i for i, name in enumerate(names)}
    elapsed = np.full(len(stamps), np.nan)
    values = {field: np.full((len(names), len(stamps)), np.nan) for field in fields}
    for row in timeline:
        i = ti[row['stamp']]
        e = row['elapsed']
        if np.isfinite(e):
            if np.isfinite(elapsed[i]) and elapsed[i] != e:
                raise ValueError(f'inconsistent elapsed time at {stamps[i].isoformat()}')
            elapsed[i] = e
    seen = set()
    for row in records:
        i, j = ti[row['stamp']], ni[row[entity]]
        if (j, i) in seen:
            raise ValueError(f"duplicate snapshot: {row['jobid']}/{row['stepid']} {row[entity]} {row['stamp'].isoformat()}")
        seen.add((j, i))
        e = row['elapsed']
        if np.isfinite(e):
            if np.isfinite(elapsed[i]) and elapsed[i] != e:
                raise ValueError(f'inconsistent elapsed time at {stamps[i].isoformat()}')
            elapsed[i] = e
        for field in fields:
            values[field][j, i] = row[field]
    return Series(stamps, elapsed, names, values)


def select(series, args):
    """Keep the observed entity set even when filtering the time interval."""
    h = series.elapsed / 3600
    keep = np.ones(len(h), dtype=bool)
    if args.time == 'elapsed' or args.tmin is not None or args.tmax is not None:
        keep &= np.isfinite(h)
        if not np.all(np.isfinite(h)):
            warn('snapshots without elapsed time omitted from elapsed axis/filter')
    if args.tmin is not None:
        keep &= h >= args.tmin
    if args.tmax is not None:
        keep &= h <= args.tmax
    if not np.any(keep):
        return None
    return Series([s for s, k in zip(series.stamps, keep) if k], series.elapsed[keep],
                  series.names, {k: v[:, keep] for k, v in series.values.items()})


def axis_time(series, args):
    if args.time == 'utc':
        return mdates.date2num(series.stamps)
    return series.elapsed / 3600


def statistics(values):
    """Per-snapshot statistics of valid nodes; totals require complete coverage."""
    valid = np.isfinite(values)
    count = valid.sum(axis=0)
    total = np.where(valid, values, 0).sum(axis=0)
    minimum = np.where(valid, values, np.inf).min(axis=0)
    maximum = np.where(valid, values, -np.inf).max(axis=0)
    minimum[count == 0] = np.nan
    maximum[count == 0] = np.nan
    average = np.divide(total, count, out=np.full(total.shape, np.nan), where=count > 0)
    coverage = 100.0 * count / values.shape[0]
    total[count != values.shape[0]] = np.nan
    return minimum, average, maximum, total, coverage


def utilization(used, available):
    total = used + available
    return np.divide(100 * used, total, out=np.full_like(total, np.nan),
                     where=np.isfinite(total) & (total > 0))


@dataclass
class Panel:
    title: str
    unit: str
    values: np.ndarray
    labels: list
    shade: bool = False
    heatmap: bool = False
    note: str = ''
    colors: list = None


def node_colors(n):
    if n <= 10:
        return [plt.get_cmap('tab10')(i) for i in range(n)]
    if n <= 20:
        return [plt.get_cmap('tab20')(i) for i in range(n)]
    return [plt.get_cmap('turbo')(i / max(1, n - 1)) for i in range(n)]


def memory_unit(values, requested):
    """Choose a single binary memory unit from the largest finite plotted value."""
    if requested != 'auto':
        return requested
    finite = values[np.isfinite(values)]
    maximum = finite.max() if finite.size else 0
    for unit in ('TiB', 'GiB'):
        if maximum >= UNIT_BYTES[unit]:
            return unit
    return 'MiB'


def memory_panel(title, values, labels, args, **kwargs):
    """Convert all curves in a panel to the same memory unit."""
    unit = memory_unit(values, args.units)
    return Panel(title, unit, values / UNIT_BYTES[unit], labels, **kwargs)


def build_node_panels(series, args):
    raw = series.values
    util = utilization(raw['node_used'], raw['node_available'])
    matrices = [raw[k] for k in MEM_FIELDS] + [util]
    titles = list(MEM_LABELS) + ['Whole-node memory utilization']
    stats = [statistics(v) for v in matrices]
    summary = [memory_panel('Total ' + (titles[i] if i == 2 else titles[i].lower()),
                            stats[i][3][None, :], ['Total'], args,
                            note='Only shown with complete observed-node coverage')
               for i in range(3)]
    summary += [memory_panel(t, np.vstack(s[:3]), ['Minimum', 'Average', 'Maximum'], args,
                             shade=True, note='Statistics over valid measurements')
                for t, s in zip(titles[:4], stats[:4])]
    summary.append(Panel(titles[4], '%', np.vstack(stats[4][:3]), ['Minimum', 'Average', 'Maximum'],
                         shade=True, note='Statistics over valid measurements'))
    lo, _, hi, _, _ = stats[2]
    ratio = np.divide(hi, lo, out=np.full_like(hi, np.nan), where=(lo > 0))
    summary.append(Panel('MPI current memory imbalance (max/min)', '1', ratio[None, :],
                         ['Max/min'], note='Valid nodes; undefined when minimum is zero'))
    summary.append(Panel('Measurement coverage', '%', np.vstack([s[4] for s in stats[:4]]),
                         list(MEM_LABELS), note='Denominator: all nodes observed for this job and step'))
    heatmap = args.nodes == 'heatmap' or (args.nodes == 'auto' and len(series.names) > 16)
    # Distinct cells require increasing horizontal coordinates. UTC remains
    # available for requeues or repeated elapsed values.
    if heatmap and np.any(np.diff(axis_time(series, args)) <= 0):
        warn('heatmap time coordinates are not strictly increasing; using lines (try --time utc)')
        heatmap = False
    style = dict(heatmap=heatmap, colors=node_colors(len(series.names)),
                 note='Snapshot cells; grey = missing or masked' if heatmap else '')
    individual = [memory_panel(t, v, series.names, args, **style)
                  for t, v in zip(titles[:4], matrices[:4])]
    individual.append(Panel(titles[4], '%', util, series.names, **style))
    return summary, individual


def build_slurm_panels(series, args):
    colors = node_colors(len(series.names))
    return [memory_panel(title, series.values[field], series.names, args, colors=colors)
            for title, field in (('Average task RSS', 'ave_rss'), ('Maximum task RSS', 'max_rss'))] + [
                Panel('Number of tasks', '#', series.values['ntasks'], series.names, colors=colors)]


def choose_scale(values, args):
    finite = values[np.isfinite(values)]
    if args.scale == 'lin' or not finite.size or np.any(finite < 0) or finite.min() == finite.max():
        return 'linear'
    pos = finite[finite > 0]
    if not pos.size:
        return 'linear'
    if pos.min() == pos.max():
        return 'linear'
    if args.scale == 'log' or np.log10(pos.max()) - np.log10(pos.min()) >= args.log_decades:
        return 'log'
    return 'linear'


def cell_edges(x, utc=False):
    if len(x) == 1:
        delta = 1 / 1440 if utc else 1 / 60
        return np.array([x[0] - delta / 2, x[0] + delta / 2])
    mid = x[:-1] + np.diff(x) / 2
    return np.r_[x[0] - (mid[0] - x[0]), mid, x[-1] + (x[-1] - mid[-1])]


def plot_panel(fig, ax, panel, x, args, compact):
    y = panel.values.copy()
    scale = choose_scale(y, args)
    zeros = int(np.count_nonzero(y == 0)) if scale == 'log' else 0
    if scale == 'log':
        y[y <= 0] = np.nan
    title = panel.title + (' (log)' if scale == 'log' else '')
    notes = [panel.note] if panel.note else []
    if zeros:
        notes.append(f'{zeros} zero samples omitted on log scale')
    if not np.any(np.isfinite(y)):
        notes.append('No valid samples')
    ax.set_title(title + ('\n' + '; '.join(notes) if notes else ''), fontsize=9 if compact else 12)
    if panel.heatmap:
        cmap = plt.get_cmap('viridis').copy()
        cmap.set_bad('#dddddd')
        valid = y[np.isfinite(y)]
        norm = LogNorm(vmin=valid.min(), vmax=valid.max()) if scale == 'log' and valid.size else Normalize(
            vmin=valid.min() if valid.size else 0, vmax=valid.max() if valid.size else 1)
        mesh = ax.pcolormesh(cell_edges(x, args.time == 'utc'), np.arange(len(panel.labels) + 1),
                             np.ma.masked_invalid(y), cmap=cmap, norm=norm, shading='flat', rasterized=True)
        stride = max(1, math.ceil(len(panel.labels) / (12 if compact else 30)))
        indexes = list(range(0, len(panel.labels), stride))
        if indexes[-1] != len(panel.labels) - 1:
            indexes.append(len(panel.labels) - 1)
        ax.set_yticks(np.array(indexes) + 0.5)
        ax.set_yticklabels([panel.labels[i] for i in indexes])
        ax.invert_yaxis()
        ax.set_ylabel('Node')
        fig.colorbar(mesh, ax=ax, label=panel.unit, pad=0.02)
        handles = []
    else:
        handles = []
        colors = panel.colors or (['#5b87b2', '#174d7b', '#c47636'] if panel.shade else node_colors(len(y)))
        if panel.shade:
            ax.fill_between(x, y[0], y[2], color='#5b87b2', alpha=0.16)
        for i, (label, row) in enumerate(zip(panel.labels, y)):
            # Mark isolated samples without cluttering long continuous curves.
            valid = np.isfinite(row)
            isolated = valid & ~np.r_[False, valid[:-1]] & ~np.r_[valid[1:], False]
            line, = ax.plot(x, row, color=colors[i], label=label, linewidth=1.6 if panel.shade and i == 1 else 1.0,
                            linestyle=('-', '--', ':', '-.')[i // 20 % 4], marker='o' if len(x) == 1 else None,
                            markersize=3)
            if len(x) > 1 and np.any(isolated):
                ax.plot(x[isolated], row[isolated], linestyle='none', marker='o', markersize=3, color=colors[i])
            handles.append(line)
        ax.set_yscale(scale)
        if panel.title == 'Measurement coverage' and scale == 'linear':
            ax.set_ylim(-2, 102)
        ax.set_ylabel(panel.unit if panel.unit != '1' else 'Ratio')
        if scale == 'linear':
            ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False, useMathText=True))
        ax.grid(True, alpha=0.22, which='both' if scale == 'log' else 'major')
    if args.time == 'utc':
        locator = mdates.AutoDateLocator(minticks=3, maxticks=5 if compact else 9, tz=timezone.utc)
        ax.xaxis.set_major_locator(locator)
        ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(locator, tz=timezone.utc))
        ax.set_xlabel('UTC date and time')
    else:
        ax.set_xlabel('Elapsed job time [h]')
        ax.xaxis.set_major_formatter(ScalarFormatter(useOffset=False))
    ax.tick_params(labelsize=8 if compact else 10)
    return handles


def layout_legends(fig, entries):
    """Consolidate identical line legends and reserve a measured footer."""
    groups = {}
    for ax, handles in entries:
        if not handles:
            continue
        key = tuple((h.get_label(), h.get_color(), h.get_linestyle(), h.get_linewidth(), h.get_marker()) for h in handles)
        if key not in groups:
            groups[key] = (handles, [])
        groups[key][1].append(ax)
    if not groups:
        return
    renderer = fig.canvas.get_renderer()
    legends = []
    for number, (handles, panels) in enumerate(groups.values(), 1):
        title = None
        if len(panels) != len(entries):
            title = f'Legend {number}'
            for ax in panels:
                first, sep, rest = ax.get_title().partition('\n')
                ax.set_title(f'{first} [{title}]{sep}{rest}', fontsize=ax.title.get_fontsize())
        labels = [h.get_label() for h in handles]
        width = max(map(len, labels))
        while True:
            wrapped = [textwrap.fill(label, width=width, break_on_hyphens=False) for label in labels]
            legend = None
            for ncols in range(min(8, len(labels)), 0, -1):
                candidate = fig.legend(handles, wrapped, title=title, ncol=ncols, loc='lower center',
                                       bbox_to_anchor=(0.5, 0), frameon=False, fontsize=9,
                                       title_fontsize=9, borderaxespad=0)
                if candidate.get_window_extent(renderer).width <= fig.bbox.width * 0.94:
                    legend = candidate
                    break
                candidate.remove()
            if legend is not None:
                break
            if width == 1:
                raise ValueError('legend cannot fit')
            width = max(1, int(width * 0.75))
        legends.append((legend, legend.get_window_extent(renderer).height / fig.dpi))
    footer = 0.30 + sum(h for _, h in legends) + 0.10 * (len(legends) - 1)
    width, height = fig.get_size_inches()
    height = max(height, 7.2 + footer)
    fig.set_size_inches(width, height)
    y = footer - 0.14
    for legend, h in legends:
        y -= h
        legend.set_bbox_to_anchor((0.5, y / height), transform=fig.transFigure)
        y -= 0.10
    if hasattr(fig, 'get_layout_engine'):
        fig.get_layout_engine().set(rect=(0, footer / height, 1, 1 - footer / height))
    else:
        fig.set_constrained_layout(False)
        fig.tight_layout(rect=(0, footer / height, 1, 1))


def write_pdf(path, title, source, panels, series, args):
    x = axis_time(series, args)
    compact = args.layout == 'compact'
    # Four panels per compact page leave room for colorbars and long labels.
    nrows, ncols = (2, 2) if compact else (1, 1)
    per_page = nrows * ncols
    page_count = math.ceil(len(panels) / per_page)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not args.quiet:
        print(f'{path}: {len(panels)} diagnostics, {page_count} pages', flush=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f'.{path.stem}-', suffix='.pdf', delete=False) as f:
        temp = Path(f.name)
    try:
        with PdfPages(temp, metadata={'Title': title}) as pdf:
            for page, start in enumerate(range(0, len(panels), per_page), 1):
                remaining = min(per_page, len(panels) - start)
                rows, cols = (1, 1) if remaining == 1 else (1, 2) if remaining == 2 else (nrows, ncols)
                fig, axes = plt.subplots(rows, cols, figsize=PAGE_SIZE, squeeze=False, constrained_layout=True)
                try:
                    heading = f'{args.title} | {title}' if args.title else title
                    source_lines = textwrap.fill(str(source.resolve()), width=135, break_on_hyphens=False)
                    fig.suptitle(f'{heading}   |   {page}/{page_count}\n{source_lines}', fontsize=11)
                    entries = []
                    for i, ax in enumerate(axes.flat):
                        if start + i >= len(panels):
                            ax.set_visible(False)
                            continue
                        entries.append((ax, plot_panel(fig, ax, panels[start+i], x, args, compact)))
                    layout_legends(fig, entries)
                    pdf.savefig(fig)
                finally:
                    plt.close(fig)
        os.replace(temp, path)
    finally:
        if temp.exists():
            temp.unlink()


def has_tsv(path):
    return path.is_dir() and (any(path.glob('jobmem_nodes_*.tsv')) or (path / 'jobmem_slurm.tsv').is_file())


def discover(paths):
    found = []
    missing = 0
    for path in paths or [Path.cwd()]:
        candidates = [path] if has_tsv(path) else sorted(p for p in path.glob('jobmem_*') if has_tsv(p))
        if not candidates:
            warn(f'{path}: no memory TSV files found')
            missing += 1
        for candidate in candidates:
            resolved = candidate.resolve()
            if resolved not in found:
                found.append(resolved)
    return found, missing


def process_directory(directory, output, args, source_suffix=""):
    nodes, slurm = read_directory(directory)
    # Job and step IDs prevent reports for different jobs from overwriting
    # one another now that all PDFs share the working directory.
    if args.jobid is not None:
        nodes = [r for r in nodes if r['jobid'] == args.jobid]
        slurm = [r for r in slurm if r['jobid'] == args.jobid]
    node_groups = grouped(nodes, ('jobid', 'stepid'))
    slurm_groups = grouped(slurm, ('jobid',))
    count = 0
    for (job, step), rows in sorted(node_groups.items()):
        series = select(align(rows, 'node', MEM_FIELDS), args)
        if series is None:
            warn(f'{directory}: no node samples in requested interval for {job}.{step}')
            continue
        summary, individual = build_node_panels(series, args)
        prefix = f'jobmem_{job}'
        suffix = f'_{step}{source_suffix}'
        title = f'Job {job}, step {step} | {len(series.names)} observed nodes'
        write_pdf(output / f'{prefix}{suffix}.pdf', title + ' | Memory summary', directory, summary, series, args)
        write_pdf(output / f'{prefix}_nodes{suffix}.pdf', title + ' | Node memory', directory, individual, series, args)
        count += 2
    for (job,), rows in sorted(slurm_groups.items()):
        timeline = [row for row in nodes if row['jobid'] == job]
        series = select(align(rows, 'stepid', ('ntasks', 'ave_rss', 'max_rss'), timeline), args)
        if series is None:
            warn(f'{directory}: no Slurm samples in requested interval for {job}')
            continue
        write_pdf(output / f'jobmem_{job}_slurm{source_suffix}.pdf', f'Job {job} | Slurm task statistics', directory,
                  build_slurm_panels(series, args), series, args)
        count += 1
    return count


def finite_number(value):
    try:
        n = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError('expected a finite number')
    if not math.isfinite(n):
        raise argparse.ArgumentTypeError('expected a finite number')
    return n


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('jobid', nargs='?', help='numeric Slurm job ID; auto-detected if omitted')
    parser.add_argument('--memory-dir', '--directory', dest='directories', action='append', type=Path,
                        help='memory directory or parent containing jobmem_* directories; repeatable')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--stats-only', action='store_true', help='collect Slurm statistics without plotting')
    mode.add_argument('--plots-only', action='store_true', help='plot without Slurm commands; all recorded jobs if no job ID')
    parser.add_argument('--layout', choices=('single', 'compact'), default='single')
    parser.add_argument('--scale', choices=('auto', 'lin', 'log'), default='lin', help='numeric axis or heatmap color scale')
    parser.add_argument('--log-decades', type=finite_number, default=2.0)
    parser.add_argument('--time', choices=('elapsed', 'utc'), default='elapsed', help='horizontal coordinate')
    parser.add_argument('--units', choices=('auto', *UNIT_BYTES), default='auto',
                        help='memory units; auto selects by maximum finite value in each panel')
    parser.add_argument('--tmin', type=finite_number, metavar='HOURS', help='minimum elapsed job time, even with UTC axis')
    parser.add_argument('--tmax', type=finite_number, metavar='HOURS', help='maximum elapsed job time, even with UTC axis')
    parser.add_argument('--nodes', choices=('auto', 'lines', 'heatmap'), default='auto', help='auto uses heatmaps for more than 16 nodes')
    parser.add_argument('--title', help='report title prefix')
    parser.add_argument('--quiet', action='store_true', help='suppress progress, not warnings')
    args = parser.parse_intermixed_args(argv)
    if args.log_decades <= 0:
        parser.error('--log-decades must be positive')
    if any(v is not None and v < 0 for v in (args.tmin, args.tmax)):
        parser.error('elapsed time limits must be nonnegative')
    if args.tmin is not None and args.tmax is not None and args.tmin > args.tmax:
        parser.error('--tmin must not exceed --tmax')
    if args.jobid is not None and not re.fullmatch(r'[0-9]+', args.jobid):
        parser.error('job ID must contain only decimal digits')
    if not args.plots_only:
        try:
            args.jobid = determine_jobid(args.jobid)
            collect_statistics(args.jobid)
        except (OSError, ValueError) as exc:
            print(f'ERROR: {exc}', file=sys.stderr)
            return 1
    if args.stats_only:
        return 0
    directories, missing = discover(args.directories)
    if not directories:
        # Accounting is still useful if the optional memory collector was not run.
        return 1 if args.plots_only or args.directories else 0
    try:
        load_plotting()
    except ImportError as exc:
        print(f'ERROR: plotting requires NumPy and Matplotlib: {exc}', file=sys.stderr)
        return 1
    errors = missing if args.directories else 0
    count = 0
    output = Path.cwd()
    for index, directory in enumerate(directories, 1):
        # Distinguish input directories without creating output subdirectories.
        source_suffix = f'_source{index}' if len(directories) > 1 else ''
        try:
            count += process_directory(directory, output, args, source_suffix)
        except (OSError, ValueError, csv.Error) as exc:
            print(f'ERROR: {directory}: {exc}', file=sys.stderr)
            errors += 1
    if not count:
        warn('no memory PDFs generated' + (f' for job {args.jobid}' if args.jobid else ''))
    return 1 if errors or (not count and (args.plots_only or args.directories)) else 0


if __name__ == '__main__':
    sys.exit(main())
