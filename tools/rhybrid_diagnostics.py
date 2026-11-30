#!/usr/bin/env python3
"""Plot RHybrid diagnostic logs as PDFs."""

import argparse
import os
from pathlib import Path
import re
import sys
import tempfile
import textwrap

import numpy as np
import matplotlib
matplotlib.use("Agg")  # Also works on headless HPC systems.
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import ScalarFormatter
from matplotlib.colors import to_rgba

PAGE_SIZE = (14.4, 8.1)  # 16:9; grow vertically for unusually large legends.
LEGEND_FONT_SIZE = 9


# Only physically nonnegative diagnostics are eligible for log scaling.
# Unrecognized quantities, signed components and divergence without an
# explicit absolute value remain linear, even if all samples are positive.
NONNEGATIVE_NAMES = {
    "Particles", "Macroparticles", "Kinetic energy",
    "Escape rate", "Impact rate", "Inject rate", "Macroparticle inject rate",
    "Kinetic energy escape rate", "Kinetic energy impact rate",
    "Kinetic energy inject rate",
    "Minimum electron inertial length", "Maximum electron inertial length",
    "Minimum proton inertial length", "Maximum proton inertial length",
    "Minimum ion Larmor period", "Maximum Alfven speed",
    "Maximum electron fluid speed",
    "Computational load", "Particle count",
    "Load imbalance ratio", "Particle imbalance ratio", "Constraint rates",
}


def log_eligible(label):
    """Classify the original diagnostic description, independent of units."""
    name = re.sub(r"\s*\[[^\[\]]+\]$", "", label).strip()
    return (name in NONNEGATIVE_NAMES
            or re.fullmatch(r"(?:avg|max|min)\(\|.+\|\)", name) is not None
            or name.startswith("energy(sum(")
            or re.fullmatch(r"Constraint .+ rate(?: \(.+\))?", name) is not None)


def choose_yscale(values, mode="auto", log_decades=2.0, signed=False):
    """Choose a shared y scale from finite samples across all runs."""
    if mode == "lin" or signed:
        return "linear"
    y = np.concatenate(values)
    y = y[np.isfinite(y)]
    if y.size == 0 or np.any(y < 0) or y.min() == y.max():
        return "linear"
    positive = y[y > 0]
    if positive.size == 0:
        return "linear"
    if mode == "log":
        return "log"
    # Subtract logs instead of taking max/min, which can overflow.
    decades = np.log10(positive.max()) - np.log10(positive.min())
    return "log" if decades >= log_decades else "linear"


# Fixed plotting units for comparable diagnostics across simulation runs.
# Mapping: original unit -> (plot unit, multiplier).
UNIT_CONVERSIONS = {
    "T":     ("nT",    1e9),
    "T/m":   ("nT/km", 1e12),
    "A/m^2": ("nA/m^2", 1e9),
    "V/m":   ("mV/m",  1e3),
    "m/s":   ("km/s",  1e-3),
    "m":     ("km",    1e-3),
    "J/s":   ("W",     1.0),
}


def plot_unit(label, si=False):
    """Return a display label and scale factor without changing the log header."""
    if not si:
        match = re.fullmatch(r"(.*)\[([^\[\]]+)\]", label)
        if match and match[2] in UNIT_CONVERSIONS:
            unit, factor = UNIT_CONVERSIONS[match[2]]
            return f"{match[1]}[{unit}]", factor
    return label, 1.0


def warn(message):
    print(f"WARNING: {message}", file=sys.stderr)


LOAD_HEADER = ("timestep time load(min) load(max) load(avg) load(imbalance_ratio) "
               "Np(min) Np(max) Np(avg) Np(imbalance_ratio)")
LOAD_LABELS = ["Time [s]", "Load minimum [s/cell]", "Load maximum [s/cell]",
               "Load average [s/cell]", "Load imbalance ratio [1]",
               "Particle minimum [#/cell]", "Particle maximum [#/cell]",
               "Particle average [#/cell]", "Particle imbalance ratio [1]"]


def read_log(path):
    """Read a snapshot of a log; ignore an incomplete final data record."""
    with path.open() as f:
        lines = f.readlines()
    count, descriptions = None, {}
    headers = []
    is_loads = path.name == "loads.log"
    rows = []
    for number, line in enumerate(lines, 1):
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("%"):
            if not rows:
                header = stripped[1:].strip()
                headers.append(" ".join(header.split()))
                match = re.fullmatch(r"columns\s*=\s*(\d+)", header)
                if match:
                    count = int(match[1])
                match = re.fullmatch(r"(\d+)\.\s+(.+)", header)
                if match:
                    descriptions[int(match[1])] = match[2]
            continue
        rows.append((number, line))
    if not rows:
        warn(f"{path}: no data rows; skipping")
        return None
    if is_loads:
        if not all(h in headers for h in (LOAD_HEADER, "load = seconds per cell",
                                          "Np = number of particles per cell")):
            raise ValueError(f"{path}: unrecognized loads.log header or units")
        count, labels = 10, LOAD_LABELS.copy()
    else:
        if count is None or count < 2 or set(descriptions) != set(range(1, count + 1)):
            raise ValueError(f"{path}: missing or inconsistent column descriptions")
        labels = [descriptions[i] for i in range(1, count + 1)]
        if labels[0] != "Time [s]":
            raise ValueError(f"{path}: first column is not Time [s]")
    # RHybrid writes newline-terminated records. Even a parseable final
    # token could be incomplete if the final newline is missing.
    number, last = rows[-1]
    if (number == len(lines) and not last.endswith("\n")) or len(last.split()) < count:
        warn(f"{path}:{number}: ignoring incomplete final data row")
        rows.pop()
    if not rows:
        warn(f"{path}: no complete data rows; skipping")
        return None
    for number, line in rows:
        if len(line.split()) != count:
            raise ValueError(f"{path}:{number}: expected {count} data columns")
    try:
        data = np.loadtxt([line for _, line in rows], comments=None, ndmin=2)
    except ValueError as exc:
        raise ValueError(f"{path}: malformed numeric data: {exc}") from exc
    invalid = ~np.isfinite(data) | (np.abs(data) >= 0.999 * np.finfo(float).max)
    if invalid.any():
        warn(f"{path}: masking {invalid.sum()} invalid/sentinel values")
        data[invalid] = np.nan
    if is_loads:
        data = data[:, 1:]  # Use physical time, not the timestep counter.
    times = data[np.isfinite(data[:, 0]), 0]
    if np.unique(times).size != times.size:
        warn(f"{path}: duplicate simulation times (retaining original order)")
    if np.any(times[1:] < times[:-1]):
        warn(f"{path}: nonmonotonic simulation times (retaining original order)")
    return labels, data


def select_time(data, tmin, tmax):
    """Select an inclusive time interval without joining across invalid rows."""
    t = data[:, 0]
    selected = np.isfinite(t)
    if tmin is not None:
        selected &= t >= tmin
    if tmax is not None:
        selected &= t <= tmax
    if not selected.any():
        return None
    data = data.copy()
    data[~selected] = np.nan
    indices = np.flatnonzero(selected)
    return data[indices[0]:indices[-1] + 1]


def split_label(label):
    match = re.fullmatch(r"(.*)\[([^\[\]]+)\]", label)
    return (match[1].strip(), match[2]) if match else (label, "")


def axis_exponent(samples):
    """Choose an explicit power of ten for very large/small linear values."""
    largest = max((np.max(np.abs(y[np.isfinite(y)]), initial=0.0)
                   for y in samples), default=0.0)
    if largest == 0:
        return 0
    exponent = int(np.floor(np.log10(largest)))
    return max(-323, exponent) if exponent >= 4 or exponent <= -3 else 0


def linear_formatter(axis):
    formatter = ScalarFormatter(useOffset=False, useMathText=True)
    formatter.set_scientific(False)
    axis.set_major_formatter(formatter)


def plot_diagnostic(ax, index, label, runs, names, args, always_legend,
                    title_override=None, shade_range=False):
    samples = [data[:, index] for data in runs]
    scale = choose_yscale(samples, args.scale, args.log_decades,
                          signed=not log_eligible(label))
    logscale = scale == "log"
    display_label, factor = plot_unit(label, args.units == "si")
    description, unit = split_label(display_label)
    unit = unit.replace("^2", "²").replace("^3", "³")
    converted = []
    for sample in samples:
        with np.errstate(over="ignore", invalid="ignore", under="ignore"):
            y = sample * factor
        y[~np.isfinite(y)] = np.nan
        converted.append(y)
    exponent = 0 if logscale else axis_exponent(converted)
    divisor = 10.0 ** exponent
    if exponent:
        unit = rf"$10^{{{exponent}}}$" + (f" {unit}" if unit else "")

    has_data = False
    omitted_zeros = 0
    plotted = []
    for name, data, y in zip(names, runs, converted):
        t = data[:, 0]
        if logscale:
            omitted_zeros += np.count_nonzero(np.isfinite(t) & (data[:, index] == 0))
            y[y <= 0] = np.nan
        else:
            y = y / divisor
        valid = np.isfinite(t) & np.isfinite(y)
        has_data |= valid.any()
        y[~valid] = np.nan
        line, = ax.plot(t, y, linewidth=1, label=name)
        plotted.append(y)
        isolated = valid & ~np.r_[False, valid[:-1]] & ~np.r_[valid[1:], False]
        if isolated.any():
            ax.plot(t[isolated], y[isolated], linestyle="none", marker=".",
                    color=line.get_color())
    if shade_range:
        # Single-run load statistics are ordered minimum, average, maximum.
        # Masked endpoints also mask the envelope; never bridge missing data.
        lower, _, upper = plotted
        ax.fill_between(runs[0][:, 0], lower, upper, alpha=0.12,
                        color="gray", linewidth=0, zorder=0)
    if logscale:
        ax.set_yscale("log", nonpositive="mask")
        ax.grid(axis="y", which="minor", alpha=0.12, linewidth=0.5)
        if not has_data:
            ax.set_ylim(1, 10)
    else:
        linear_formatter(ax.yaxis)
    linear_formatter(ax.xaxis)
    if not has_data:
        ax.text(0.5, 0.5, "No positive finite data" if logscale else "No finite data",
                transform=ax.transAxes, ha="center", va="center")
    compact = args.layout == "compact"
    title = title_override or f"{index + 1:02d}. {description}"
    if compact:
        title = textwrap.fill(title, width=52)
    if logscale:
        title += "\nLog scale"
        if omitted_zeros:
            title += f"; {omitted_zeros} zero samples omitted"
    ax.set_title(title, fontsize=9 if compact else 12)
    ax.set_ylabel(f"[{unit}]" if unit else "")
    ax.grid(which="major", alpha=0.25)
    if always_legend or len(runs) > 1 or args.layout == "single":
        return ax.get_legend_handles_labels()
    return [], []


def legend_signature(handles, labels):
    """Only share legends when the labels and displayed line styles agree."""
    return tuple((label, to_rgba(line.get_color(), line.get_alpha()),
                  line.get_linestyle(), line.get_linewidth(), line.get_marker(),
                  line.get_markersize(), line.get_fillstyle(),
                  to_rgba(line.get_markerfacecolor()),
                  to_rgba(line.get_markeredgecolor()))
                 for line, label in zip(handles, labels))


def fit_legend(fig, handles, labels, title, renderer):
    """Find a readable multi-column legend that fits the actual page width."""
    max_width = 0.94 * fig.bbox.width
    # Preserve the font size; only wrap exceptionally wide individual labels.
    # Width is measured again after wrapping, since glyph widths vary.
    wrap_width = max(map(len, labels), default=1)
    while True:
        wrapped = ["\n".join(textwrap.fill(part, width=wrap_width,
                                           break_on_hyphens=False)
                             for part in label.split("\n")) for label in labels]
        for ncols in range(min(8, len(labels)), 0, -1):
            legend = fig.legend(handles, wrapped, title=title, ncol=ncols,
                                loc="lower center", bbox_to_anchor=(0.5, 0),
                                borderaxespad=0, frameon=False,
                                fontsize=LEGEND_FONT_SIZE,
                                title_fontsize=LEGEND_FONT_SIZE,
                                handlelength=2.2, columnspacing=1.5)
            if legend.get_window_extent(renderer).width <= max_width:
                return legend
            legend.remove()
        if wrap_width == 1:
            raise ValueError("legend cannot fit on the page")
        wrap_width = max(1, int(wrap_width * 0.75))


def layout_page_legends(fig, entries):
    """Place unique legends in a measured footer, outside every panel.

    Entries are (axes, handles, labels) for visible panels. If a legend
    applies to only a subset, tag the corresponding panel titles.
    """
    groups = {}
    for ax, handles, labels in entries:
        if handles:
            key = legend_signature(handles, labels)
            if key not in groups:
                groups[key] = (handles, labels, [])
            groups[key][2].append(ax)
    if not groups:
        return []
    # Obtain an Agg renderer for measuring without drawing the whole page.
    renderer = fig.canvas.get_renderer()
    legends, heights = [], []
    for number, (handles, labels, panels) in enumerate(groups.values(), 1):
        title = None
        if len(panels) != len(entries):
            # Explicitly link each distinct legend to its panels, without
            # repeating long diagnostic names in the footer.
            tag = f"Legend {number}"
            title = tag
            for ax in panels:
                first, sep, rest = ax.get_title().partition("\n")
                ax.set_title(f"{first} [{tag}]{sep}{rest}",
                             fontsize=ax.title.get_fontsize())
        legend = fit_legend(fig, handles, labels, title, renderer)
        legends.append(legend)
        heights.append(legend.get_window_extent(renderer).height / fig.dpi)
    # Dimensions in inches: retain a minimum plot height even for many rows.
    bottom_pad, gap, top_pad = 0.16, 0.10, 0.15
    footer = bottom_pad + sum(heights) + gap * (len(legends) - 1) + top_pad
    width, height = fig.get_size_inches()
    height = max(height, 7.2 + footer)
    fig.set_size_inches(width, height)
    y = footer - top_pad
    for legend, legend_height in zip(legends, heights):
        y -= legend_height
        legend.set_bbox_to_anchor((0.5, y / height), transform=fig.transFigure)
        y -= gap
    # Constrained layout accommodates shared axes and title spacing.
    # Older Matplotlib versions lack the configurable layout-engine rectangle.
    if hasattr(fig, "get_layout_engine"):
        fig.get_layout_engine().set(rect=(0, footer / height, 1, 1 - footer / height))
    else:
        fig.set_constrained_layout(False)
        fig.tight_layout(rect=(0, footer / height, 1, 1))
    return legends


def plot_series(paths, names, output, title_prefix, args, always_legend=False,
                load_report=False):
    """Plot compatible logs in original column order, excluding time."""
    labels, runs, active_names = None, [], []
    reference = None
    for path, name in zip(paths, names):
        if not path.is_file() and path.name.startswith("pop"):
            warn(f"{path}: missing population log; skipping")
            continue
        if not path.is_file() and load_report:
            warn(f"{path}: missing load log; skipping")
            continue
        result = read_log(path)
        if result is None:
            continue
        other_labels, data = result
        if labels is None:
            labels, reference = other_labels, path
        elif other_labels != labels:
            raise ValueError(f"{path}: column descriptions differ from {reference}")
        data = select_time(data, args.tmin, args.tmax)
        if data is None:
            warn(f"{path}: no valid times in selected interval; skipping")
            continue
        runs.append(data)
        active_names.append(name)
    if not runs:
        warn(f"{title_prefix}: no usable data; no PDF written")
        return False

    return write_report(labels, runs, active_names, output, title_prefix, args,
                        always_legend=always_legend, load_report=load_report)


def write_report(labels, runs, active_names, output, title_prefix, args,
                 always_legend=False, load_report=False, single_title=None):
    """Render prepared series with the common page layout and atomic output."""
    # Each load panel uses all the relevant recorded columns on one axis.
    if load_report:
        panels = [
            ("Computational load [s/cell]", (1, 3, 2)),
            ("Load imbalance ratio [1]", (4,)),
            ("Particle count [#/cell]", (5, 7, 6)),
            ("Particle imbalance ratio [1]", (8,)),
        ]
    else:
        panels = [(label, (i,)) for i, label in enumerate(labels[1:], 1)]
    output = args.output_dir / output
    if not args.quiet:
        print(f"Plotting {title_prefix}: {len(panels)} diagnostics, "
              f"{len(runs)} series -> {output}", flush=True)
    compact = args.layout == "compact"
    nrows, ncols = ((2, 2) if load_report else (3, 2)) if compact else (1, 1)
    per_page = nrows * ncols
    page_count = (len(panels) - 1) // per_page + 1
    report_title = f"{args.title} | {title_prefix}" if args.title else title_prefix
    output.parent.mkdir(parents=True, exist_ok=True)
    # Same directory ensures atomic replacement on successful completion.
    with tempfile.NamedTemporaryFile(dir=output.parent, prefix=f".{output.stem}-",
                                     suffix=".pdf", delete=False) as tmp:
        temporary = Path(tmp.name)
    try:
        with PdfPages(temporary, metadata={"Title": report_title}) as pdf:
            for page, start in enumerate(range(0, len(panels), per_page), 1):
                indices = list(range(start, min(start + per_page, len(panels))))
                fig, axes = plt.subplots(nrows, ncols, figsize=PAGE_SIZE,
                                         squeeze=False, sharex=compact,
                                         constrained_layout=True)
                try:
                    if hasattr(fig, "get_layout_engine"):
                        fig.get_layout_engine().set(w_pad=0.14, h_pad=0.10)
                    fig.suptitle(f"{report_title}   |   {page}/{page_count}", fontsize=13)
                    legend_entries = []
                    for pos, ax in enumerate(axes.flat):
                        if pos >= len(indices):
                            ax.set_visible(False)
                            continue
                        index = indices[pos]
                        label, columns = panels[index]
                        if load_report and len(columns) == 3:
                            series, series_names = [], []
                            for name, data in zip(active_names, runs):
                                for column, statistic in zip(columns, ("Minimum", "Average", "Maximum")):
                                    series.append(data[:, [0, column]])
                                    series_names.append(statistic if len(runs) == 1 and compact
                                                        else f"{name}: {statistic}")
                            handles, legend_labels = plot_diagnostic(ax, 1, label, series, series_names, args, True,
                                            title_override=split_label(label)[0],
                                            shade_range=len(runs) == 1)
                        else:
                            handles, legend_labels = plot_diagnostic(ax, columns[0], label, runs,
                                            active_names, args, always_legend,
                                            title_override=split_label(label)[0] if load_report else single_title)
                        legend_entries.append((ax, handles, legend_labels))
                        bottom = pos + ncols >= len(indices)
                        ax.tick_params(labelbottom=bottom, labelsize=8 if compact else 10)
                        if bottom:
                            ax.set_xlabel("Time [s]")
                    layout_page_legends(fig, legend_entries)
                    pdf.savefig(fig)
                finally:
                    plt.close(fig)
        os.replace(temporary, output)
    finally:
        if temporary.exists():
            temporary.unlink()
    return True


def plot_log(filename, dirs, args):
    paths = [directory / filename for directory in dirs]
    return plot_series(paths, [str(path.parent.resolve()) for path in paths],
                       Path(filename).with_suffix(".pdf").name, filename, args,
                       load_report=filename == "loads.log")


def plot_populations(dirs, args):
    """Overlay every population using its own time samples (no interpolation)."""
    paths, names = [], []
    for directory in dirs:
        population_paths = sorted(p for p in directory.glob("pop*.log") if p.is_file())
        if not population_paths:
            warn(f"{directory}: no pop*.log files found")
        for path in population_paths:
            paths.append(path)
            name = path.stem
            if len(dirs) > 1 or args.layout == "single":
                name += f" ({directory.resolve()})"
            names.append(name)
    if not paths:
        return False
    return plot_series(paths, names, "pop_all.pdf", "All populations", args,
                       always_legend=True)


def plot_constraints(dirs, args):
    """Overlay all recorded constraint rates, preserving each log's time grid."""
    runs, names = [], []
    for directory in dirs:
        paths = [directory / "field.log"]
        paths += sorted(p for p in directory.glob("pop*.log") if p.is_file())
        if len(paths) == 1:
            warn(f"{directory}: no pop*.log files found")
        for path in paths:
            if not path.is_file():
                warn(f"{path}: missing constraint source log; skipping")
                continue
            result = read_log(path)
            if result is None:
                continue
            labels, data = result
            data = select_time(data, args.tmin, args.tmax)
            if data is None:
                warn(f"{path}: no valid times in selected interval; skipping")
                continue
            for i, label in enumerate(labels[1:], 1):
                description, unit = split_label(label)
                if not re.fullmatch(r"Constraint .+ rate(?: \(.+\))?", description):
                    continue
                if unit != "#/dt":
                    raise ValueError(f"{path}: incompatible constraint unit in {label}")
                # Preserve the physical diagnostic name, population and run.
                name = description[len("Constraint "):]
                name = f"{name} - {path.stem} ({directory.resolve()})"
                valid = np.isfinite(data[:, 0]) & np.isfinite(data[:, i])
                if valid.any() and np.all(data[valid, i] == 0):
                    name += " [all zero]"
                elif not valid.any():
                    name += " [no finite data]"
                runs.append(data[:, [0, i]])
                names.append(name)
    if not runs:
        warn("Constraints: no usable constraint rates; no PDF written")
        return False
    # Always one full-size panel, including when the other reports are compact.
    page_args = argparse.Namespace(**vars(args))
    page_args.layout = "single"
    return write_report(["Time [s]", "Constraint rates [#/dt]"], runs, names,
                        "constraints.pdf", "All constraints", page_args,
                        always_legend=True, single_title="Constraint rates")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("logfile", nargs="?", default="all", metavar="TARGET",
                        help="field.log, a pop*.log filename, pop (combined populations), loads or loads.log, constraints (combined constraint rates), or all (default)")
    parser.add_argument("dirs", nargs="*", type=Path, metavar="DIR",
                        help="simulation directories (default: current directory)")
    parser.add_argument("--scale", choices=("auto", "lin", "log"), default="auto",
                        help="y-axis scaling (default: auto; log only for nonnegative diagnostics)")
    parser.add_argument("--log-decades", type=float, default=2.0,
                        help="minimum positive dynamic range in decades for auto mode (default: 2)")
    parser.add_argument("--units", choices=("plasma", "si"), default="plasma",
                        help="plotting units (default: plasma; si retains original log units)")
    parser.add_argument("--layout", choices=("single", "compact"), default="single",
                        help="one diagnostic per page, or compact multipanel pages (default: single)")
    parser.add_argument("--tmin", type=float, help="minimum simulation time in seconds (inclusive)")
    parser.add_argument("--tmax", type=float, help="maximum simulation time in seconds (inclusive)")
    parser.add_argument("--output-dir", type=Path, default=Path("."),
                        help="PDF output directory (default: current directory)")
    parser.add_argument("--title", help="optional title prefix on each page")
    parser.add_argument("--quiet", action="store_true", help="suppress progress, not warnings or errors")
    args = parser.parse_intermixed_args()
    if not np.isfinite(args.log_decades) or args.log_decades <= 0:
        parser.error("--log-decades must be finite and greater than zero")
    for name in ("tmin", "tmax"):
        value = getattr(args, name)
        if value is not None and not np.isfinite(value):
            parser.error(f"--{name} must be finite")
    if args.tmin is not None and args.tmax is not None and args.tmin > args.tmax:
        parser.error("--tmin must not exceed --tmax")
    dirs = args.dirs or [Path(".")]
    if args.logfile == "all":
        filenames = sorted(p.name for p in dirs[0].glob("pop*.log") if p.is_file()) + ["field.log", "loads.log"]
    elif args.logfile in ("pop", "constraints"):
        filenames = []
    elif args.logfile in ("loads", "loads.log"):
        filenames = ["loads.log"]
    elif args.logfile == "field.log" or re.fullmatch(r"pop[^/]*\.log", args.logfile):
        filenames = [args.logfile]
    else:
        parser.error("TARGET must be all, pop, loads, loads.log, constraints, field.log or a pop*.log filename")
    try:
        written = 0
        for filename in filenames:
            written += plot_log(filename, dirs, args)
        if args.logfile in ("all", "pop"):
            written += plot_populations(dirs, args)
        if args.logfile in ("all", "constraints"):
            written += plot_constraints(dirs, args)
        if not written:
            warn("no reports generated")
            return 1
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
