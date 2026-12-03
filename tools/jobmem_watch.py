#!/usr/bin/env python3
"""Slurm job memory monitoring."""

import argparse
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
from decimal import Decimal
import fcntl
import io
import math
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import time
from typing import List, Optional

SLURM_TIMEOUT = 30
ACTIVE_STATES = {"RUNNING", "COMPLETING", "SUSPENDED"}
WAIT_STATES = {"PENDING", "CONFIGURING", "REQUEUED", "REQUEUE_HOLD", "RESIZING"}
TERMINAL_STATES = {"COMPLETED", "CANCELLED", "FAILED", "TIMEOUT", "NODE_FAIL",
                   "OUT_OF_MEMORY", "PREEMPTED", "BOOT_FAIL", "DEADLINE", "REVOKED", "SPECIAL_EXIT", "STOPPED"}
NODE_HEADER = ("timestamp_utc", "elapsed", "jobid", "stepid", "node", "node_used",
               "node_available", "mpi_current", "mpi_peak")
SLURM_HEADER = ("timestamp_utc", "elapsed", "jobid", "stepid", "ntasks", "ave_rss",
                "max_rss", "max_rss_node", "max_rss_task")
MEM_LABELS = ("Node used", "Node available", "MPI current", "MPI peak")

# Locate the selected step cgroup through a process ID on the compute node.
# Send the measurement program over SSH standard input.
REMOTE = r'''
export LC_ALL=C
job=$1
step=$2
used=-
avail=-
current=-
peak=-

# /proc/meminfo is in KiB. Convert to bytes, including zero available.
if mem=$(awk '
    /^MemTotal:/     {t=$2; ht=1}
    /^MemAvailable:/ {a=$2; ha=1}
    END {
        if (ht && ha && t>0 && a>=0 && a<=t)
            printf "%.0f %.0f\n", (t-a)*1024, a*1024
        else exit 1
    }' /proc/meminfo); then
    read -r used avail <<< "$mem"
fi

# cgroup v2: use a PID from the specified Slurm step on this node.
# Find its step ancestor, independent of numeric job ID / SLUID paths.
if [[ -f /sys/fs/cgroup/cgroup.controllers ]]; then
    while read -r pid rest; do
        [[ $pid =~ ^[0-9]+$ ]] || continue
        cg=$(awk -F: '$1=="0" && $2=="" {print $3; exit}' \
             "/proc/$pid/cgroup" 2>/dev/null) || continue
        [[ $cg == /* ]] || continue
        path="/sys/fs/cgroup${cg%/}"
        while [[ $path == /sys/fs/cgroup/* ]]; do
            if [[ ${path##*/} == "step_$step" ]]; then
                if IFS= read -r value 2>/dev/null < "$path/memory.current" &&
                   [[ $value =~ ^[0-9]+$ ]]; then
                    current=$value
                fi
                if IFS= read -r value 2>/dev/null < "$path/memory.peak" &&
                   [[ $value =~ ^[0-9]+$ ]]; then
                    peak=$value
                fi
                break
            fi
            path=${path%/*}
        done
        [[ $current != '-' || $peak != '-' ]] && break
    done < <(scontrol listpids "$job.$step")
fi
printf 'JOBMEM|%s|%s|%s|%s\n' "$used" "$avail" "$current" "$peak"
'''


class CommandError(RuntimeError):
    """External command failed or timed out."""


@dataclass(frozen=True)
class JobInfo:
    jobid: str
    user: str
    partition: str
    state: str
    elapsed: str
    limit: str
    nnodes: str
    cpus: str
    nodelist: str
    name: str


@dataclass(frozen=True)
class SlurmStat:
    job_step: str
    ntasks: Optional[int]
    ave_rss: Optional[int]
    max_rss: Optional[int]
    max_rss_node: Optional[str]
    max_rss_task: Optional[int]


@dataclass(frozen=True)
class NodeMemory:
    node: str
    used: Optional[int] = None
    available: Optional[int] = None
    current: Optional[int] = None
    peak: Optional[int] = None

    @property
    def values(self):
        return self.used, self.available, self.current, self.peak


@dataclass
class Snapshot:
    timestamp: int
    job: JobInfo
    step: str
    nodes: List[NodeMemory]
    slurm: List[SlurmStat]
    warnings: List[str]
    completed: int


def run_command(args, timeout=SLURM_TIMEOUT, input_text=None):
    """Execute directly (no local shell), with bounded runtime and C locale."""
    try:
        proc = subprocess.run(args, input=input_text, stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, text=True, errors="replace",
                              timeout=timeout, env=dict(os.environ, LC_ALL="C"))
    except subprocess.TimeoutExpired as exc:
        raise CommandError(f"{args[0]} timed out after {timeout:g} s") from exc
    except OSError as exc:
        raise CommandError(f"{args[0]}: {exc}") from exc
    if proc.returncode:
        detail = proc.stderr.strip() or proc.stdout.strip() or f"exit {proc.returncode}"
        raise CommandError(f"{args[0]}: {detail}")
    return proc.stdout


def uint(value):
    return int(value) if re.fullmatch(r"[0-9]+", value or "") else None


def elapsed_seconds(value):
    """Slurm MM:SS, HH:MM:SS or D-HH:MM:SS; missing -> None."""
    if not re.fullmatch(r"(?:[0-9]+-)?[0-9]+:[0-9]+(?::[0-9]+)?", value):
        return None
    day, sep, clock = value.partition("-")
    days = int(day) if sep else 0
    parts = list(map(int, (clock if sep else day).split(":")))
    if sep and len(parts) != 3:
        return None
    if parts[-1] >= 60 or (len(parts) == 3 and parts[-2] >= 60):
        return None
    return days * 86400 + sum(v * 60**i for i, v in enumerate(reversed(parts)))


def rss_bytes(value):
    """Convert sstat --noconvert binary suffixes to bytes (bare = bytes).

    Use integer arithmetic for exact decimal conversion, rounded to the
    nearest byte (ties to even).
    """
    match = re.fullmatch(r"([0-9]+(?:\.[0-9]+)?)([KMGTPE]?)", value.strip().upper())
    if not match:
        return None
    number, unit = match.groups()
    numerator, denominator = Decimal(number).as_integer_ratio()
    multiplier = 1024 ** ("KMGTPE".index(unit) + 1) if unit else 1
    q, r = divmod(numerator * multiplier, denominator)
    return q + int(2 * r > denominator or (2 * r == denominator and q % 2 == 1))


def human(value):
    if value is None:
        return "-"
    for unit, divisor in (("TiB", 2**40), ("GiB", 2**30), ("MiB", 2**20)):
        if value >= divisor or unit == "MiB":
            return f"{value / divisor:.2f} {unit}"


def get_job_info(jobid):
    try:
        output = run_command(["squeue", "-h", "-j", jobid, "-o",
                              "%i|%u|%P|%T|%M|%l|%D|%C|%N|%j"])
    except CommandError as exc:
        # Slurm can return an invalid-ID error once a finished job leaves squeue.
        if "invalid job id" in str(exc).lower():
            return None
        raise
    rows = output.strip().splitlines()
    if not rows:
        return None
    fields = rows[0].split("|", 9)
    if len(rows) != 1 or len(fields) != 10 or fields[0] != jobid:
        raise ValueError("Expected exactly one active job; use its numeric job ID.")
    return JobInfo(*fields)


def get_job_nodes(job):
    if not job.nodelist or job.nodelist == "(null)":
        raise CommandError("Job has no allocated nodes to query")
    nodes = run_command(["scontrol", "show", "hostnames", job.nodelist]).splitlines()
    nodes = list(dict.fromkeys(n.strip() for n in nodes if n.strip()))
    if not nodes or any(not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", n) for n in nodes):
        raise CommandError("Could not expand allocated node list into valid hostnames")
    return nodes


def get_slurm_stats(jobid):
    output = run_command(["sstat", "-j", jobid, "-a", "-n", "-P", "--noconvert",
                          "--format=JobID,NTasks,AveRSS,MaxRSS,MaxRSSNode,MaxRSSTask"])
    rows = []
    for line in output.splitlines():
        fields = line.split("|")
        if len(fields) < 6 or not fields[0]:
            continue
        step, tasks, ave, peak, node, task = (f.strip() for f in fields[:6])
        rows.append(SlurmStat(step, uint(tasks), rss_bytes(ave), rss_bytes(peak),
                              node if node not in ("", "-") else None, uint(task)))
    return rows


def query_node(node, jobid, step, timeout):
    """Return one node row, including failed queries, and any warnings."""
    try:
        reply = run_command(["ssh", "-T", "-o", "BatchMode=yes", "-o", "ConnectTimeout=5",
                             "-o", "ServerAliveInterval=5", "-o", "ServerAliveCountMax=2",
                             node, "bash", "-s", "--", jobid, step],
                            timeout=timeout, input_text=REMOTE)
        markers = [line for line in reply.splitlines() if line.startswith("JOBMEM|")]
        if not markers or not re.fullmatch(r"JOBMEM(?:\|(?:[0-9]+|-)){4}", markers[-1]):
            raise CommandError("No valid JOBMEM record in SSH response")
        row = NodeMemory(node, *(uint(v) for v in markers[-1].split("|")[1:]))
    except CommandError as exc:
        return NodeMemory(node), [f"Could not query {node}: {exc}"]
    warnings = []
    if row.used is None or row.available is None:
        warnings.append(f"No whole-node RAM data on {node}")
    if row.current is None:
        warnings.append(f"Step {jobid}.{step} current memory unavailable on {node}")
    if row.peak is None:
        warnings.append(f"Step {jobid}.{step} peak memory unavailable on {node}")
    return row, warnings


def collect_snapshot(job, step, timestamp, ssh_timeout=20):
    """Collect once; both output formats use these exact same measurements."""
    hosts = get_job_nodes(job)
    warnings = []
    expected = uint(job.nnodes)
    if expected is not None and expected != len(hosts):
        # Do not silently publish a potentially incomplete allocation list.
        raise CommandError(f"Allocated node count changed: expected {expected}, found {len(hosts)}")
    try:
        stats = get_slurm_stats(job.jobid)
    except CommandError as exc:
        stats = []
        warnings.append(f"sstat failed; continuing with node measurements: {exc}")
    nodes = []
    # Sequential by design, to avoid bursts of SSH connections on HPC systems.
    for host in hosts:
        row, notes = query_node(host, job.jobid, step, ssh_timeout)
        nodes.append(row)
        warnings.extend(notes)
    nodes.sort(key=lambda n: (n.used is None, n.used or 0, n.node))
    return Snapshot(timestamp, job, step, nodes, stats, warnings, int(time.time()))


def date_label(timestamp):
    return datetime.fromtimestamp(timestamp).astimezone().strftime("%Y-%m-%d %H:%M:%S %Z (%z)")


def timestamp_utc(timestamp):
    """Format the snapshot start time as an ISO 8601 UTC timestamp."""
    return datetime.fromtimestamp(timestamp, timezone.utc).isoformat(timespec="seconds")


def present(value, missing="-"):
    return missing if value is None else str(value)


def format_report(snapshot):
    job = snapshot.job
    lines = ["=" * 60, "                    JOB MEMORY REPORT", "=" * 60,
             f"Timestamp: {date_label(snapshot.timestamp)}", "",
             "-------------------- Job information -----------------------", ""]
    for label, value in (("Job ID", job.jobid), ("Job name", job.name), ("User", job.user),
                         ("Partition", job.partition), ("State", job.state), ("Elapsed", job.elapsed),
                         ("Time limit", job.limit), ("Allocated CPUs", job.cpus),
                         ("Allocated nodes", len(snapshot.nodes)), ("Node list", job.nodelist),
                         ("MPI step", f"{job.jobid}.{snapshot.step}")):
        lines.append(f"{label + ':':17s}{value}")
    lines.extend(["", "-------------------- Slurm statistics ----------------------", "",
                  f"{'JobID':22s} {'NTasks':>8s} {'AveRSS':>14s} {'MaxRSS':>14s} {'MaxRSSNode':16s} {'MaxRSSTask':>12s}"])
    for s in snapshot.slurm:
        lines.append(f"{s.job_step:22s} {present(s.ntasks):>8s} {human(s.ave_rss):>14s} "
                     f"{human(s.max_rss):>14s} {present(s.max_rss_node):16s} {present(s.max_rss_task):>12s}")
    if not snapshot.slurm:
        lines.append("No running step statistics available.")
    lines.extend(["", "-------------------- Node memory usage ---------------------", "",
                  f"{'NODE':16s}" + "".join(f" {s:>16s}" for s in MEM_LABELS)])
    for node in snapshot.nodes:
        lines.append(f"{node.node:16s}" + "".join(f" {human(v):>16s}" for v in node.values))
    lines.extend(["", "-------------------- Memory summary ------------------------", "",
                  f"{'METRIC':12s}" + "".join(f" {s:>25s}" for s in MEM_LABELS)])
    columns = [[(n.values[i], n.node) for n in snapshot.nodes if n.values[i] is not None]
               for i in range(4)]
    expected = len(snapshot.nodes)
    def cell(col, i, kind):
        if kind == "Nodes":
            return f"{len(col)}/{expected}"
        if not col:
            return "-"
        lo, lonode = min(col, key=lambda x: x[0])
        hi, hinode = max(col, key=lambda x: x[0])
        total = sum(v for v, _ in col)
        if kind == "Min":
            return f"{human(lo)} ({lonode})"
        if kind == "Max":
            return f"{human(hi)} ({hinode})"
        if kind == "Avg":
            return human(total / len(col))
        if kind == "Total":
            return "-" if i == 3 else human(total)
        return f"{hi / lo:.2f}x" if lo else "-"
    for kind in ("Min", "Max", "Avg", "Total", "Max/Min", "Nodes"):
        lines.append(f"{kind:12s}" + "".join(f" {cell(col, i, kind):>25s}" for i, col in enumerate(columns)))
    if any(len(col) < expected for col in columns):
        lines.append("\nWARNING: Incomplete data; summaries use available measurements only.")
    lines.append("\nNo total MPI peak is shown: node peaks may occur at different times.")
    if snapshot.warnings:
        lines.extend(["", *[f"WARNING: {note}" for note in snapshot.warnings]])
    lines.extend(["", f"Completed: {date_label(snapshot.completed)}", "=" * 60])
    return "\n".join(lines) + "\n"


def tsv_text(rows):
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
    writer.writerows([[present(v, "NaN") for v in row] for row in rows])
    return buffer.getvalue().encode("utf-8")


def validate_tsv(path, header):
    """Must run under the directory lock. Return whether header is needed."""
    if not path.exists() or path.stat().st_size == 0:
        return True
    with path.open("rb") as f:
        if f.readline() != tsv_text([header]):
            raise ValueError(f"Incompatible TSV header: {path}")
        f.seek(-1, os.SEEK_END)
        if f.read(1) != b"\n":
            raise ValueError(f"Unterminated TSV row: {path}")
    return False


def append_tsv(snapshot, output_dir):
    """Append one time series per node and a shared Slurm time series.

    Validate all destination files under the directory lock before writing.
    Appends across multiple files are not transactional.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = (timestamp_utc(snapshot.timestamp), elapsed_seconds(snapshot.job.elapsed), snapshot.job.jobid)
    files = []
    seen = set()
    for n in snapshot.nodes:
        if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", n.node):
            raise ValueError(f"Invalid node hostname: {n.node!r}")
        if n.node in seen:
            raise ValueError(f"Duplicate node hostname: {n.node}")
        seen.add(n.node)
        row = (*prefix, snapshot.step, n.node, *n.values)
        files.append((output_dir / f"jobmem_nodes_{n.node}.tsv", NODE_HEADER, tsv_text([row])))
    slurm_rows = [(*prefix, s.job_step.split(".", 1)[1], s.ntasks, s.ave_rss,
                   s.max_rss, s.max_rss_node, s.max_rss_task)
                  for s in snapshot.slurm if "." in s.job_step]
    files.append((output_dir / "jobmem_slurm.tsv", SLURM_HEADER, tsv_text(slurm_rows)))
    with (output_dir / ".jobmem_watch.lock").open("ab") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        new = [validate_tsv(path, header) for path, header, _ in files]
        for (path, header, data), needs_header in zip(files, new):
            with path.open("ab") as f:
                f.write((tsv_text([header]) if needs_header else b"") + data)
        # Closing the lock descriptor releases it, including on exceptions.


def save_report(snapshot, output_dir):
    """Avoid overwriting a report when two snapshots start in the same second."""
    stamp = datetime.fromtimestamp(snapshot.timestamp).strftime("%Y-%m-%d_%H-%M-%S")
    report = format_report(snapshot)
    i = 0
    while True:
        suffix = f"_{i}" if i else ""
        path = output_dir / f"jobmem_{stamp}{suffix}.log"
        try:
            with path.open("x", encoding="utf-8") as f:
                f.write(report)
            return path
        except FileExistsError:
            i += 1


def progress(args, text, warning=False):
    if warning or not args.quiet:
        print(f"{date_label(time.time())}: {text}", file=sys.stderr, flush=True)


def monitor_job(args):
    output_dir = args.output_dir or Path(f"jobmem_{args.jobid}")
    output_dir.mkdir(parents=True, exist_ok=True)
    seen_active = False
    last_state = None
    while True:
        timestamp = int(time.time())
        try:
            job = get_job_info(args.jobid)
        except CommandError as exc:
            progress(args, f"WARNING: Job query failed; retrying: {exc}", warning=True)
            time.sleep(args.wait_interval)
            continue
        if job is None or job.state in TERMINAL_STATES:
            state = job.state if job else "not found"
            progress(args, f"Job {args.jobid}: {state}. Memory monitoring finished.")
            return 0 if seen_active else 1
        if job.state in WAIT_STATES:
            if last_state != job.state:
                progress(args, f"Job {args.jobid} is {job.state}. Waiting...")
            last_state = job.state
            time.sleep(args.wait_interval)
            continue
        if job.state not in ACTIVE_STATES:
            progress(args, f"WARNING: Unrecognized job state {job.state}; retrying", warning=True)
            time.sleep(args.wait_interval)
            continue
        if last_state != job.state:
            progress(args, f"Job {args.jobid} is {job.state}.")
        last_state = job.state
        seen_active = True
        try:
            snapshot = collect_snapshot(job, args.step, timestamp, args.ssh_timeout)
        except CommandError as exc:
            progress(args, f"WARNING: Snapshot collection failed; retrying: {exc}", warning=True)
        else:
            # Filesystem/schema errors are fatal; do not loop and repeatedly
            # attempt to append to an incompatible or damaged output file.
            append_tsv(snapshot, output_dir)
            path = save_report(snapshot, output_dir)
            progress(args, f"Saved {path}")
            if snapshot.warnings:
                progress(args, f"WARNING: {len(snapshot.warnings)} measurement warning(s); see {path}", warning=True)
        time.sleep(args.interval * 60)


def numeric_id(value):
    if not re.fullmatch(r"[0-9]+", value):
        raise argparse.ArgumentTypeError("expected a numeric Slurm ID")
    return value


def positive(value):
    try:
        number = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError("expected a positive finite number")
    if not math.isfinite(number) or number <= 0:
        raise argparse.ArgumentTypeError("expected a positive finite number")
    return number


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("jobid", nargs="?", type=numeric_id, default=os.environ.get("SLURM_JOB_ID"),
                        help="numeric Slurm job ID (or SLURM_JOB_ID)")
    parser.add_argument("--step", type=numeric_id, default="0", help="Slurm MPI step ID")
    parser.add_argument("--watch", action="store_true", help="wait for job and monitor continuously")
    parser.add_argument("--interval", type=positive, default=10, metavar="MINUTES", help="watch sampling interval (after collection)")
    parser.add_argument("--wait-interval", type=positive, default=120, metavar="SECONDS", help="pending job / query retry interval")
    parser.add_argument("--output-dir", type=Path, metavar="DIR", help="append per-node and Slurm TSV files here (watch default: jobmem_JOBID)")
    parser.add_argument("--ssh-timeout", type=positive, default=20, metavar="SECONDS", help="timeout per node")
    parser.add_argument("--quiet", action="store_true", help="suppress watch progress, not warnings or single reports")
    args = parser.parse_args(argv)
    if args.jobid is None:
        parser.error("provide JOBID or set SLURM_JOB_ID")
    missing = [cmd for cmd in ("squeue", "scontrol", "sstat", "ssh") if not shutil.which(cmd)]
    if missing:
        print("ERROR: Required commands not found: " + ", ".join(missing), file=sys.stderr)
        return 1
    # SIGTERM and Ctrl+C interrupt collection/sleep; the lock context is released.
    def terminate(signum, frame):
        raise KeyboardInterrupt
    previous = signal.signal(signal.SIGTERM, terminate)
    try:
        if args.watch:
            return monitor_job(args)
        timestamp = int(time.time())
        job = get_job_info(args.jobid)
        if job is None or job.state not in ACTIVE_STATES:
            raise ValueError(f"Job {args.jobid} has no currently running allocation to monitor")
        snapshot = collect_snapshot(job, args.step, timestamp, args.ssh_timeout)
        print(format_report(snapshot), end="", flush=True)
        if args.output_dir is not None:
            append_tsv(snapshot, args.output_dir)
        return 0
    except KeyboardInterrupt:
        print("\nMemory monitoring interrupted.", file=sys.stderr)
        return 130
    except (CommandError, OSError, ValueError, csv.Error) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    finally:
        signal.signal(signal.SIGTERM, previous)


if __name__ == "__main__":
    sys.exit(main())
