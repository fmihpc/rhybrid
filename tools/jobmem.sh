#!/usr/bin/env bash
# Runtime memory report for a Slurm job
# Usage: ./jobmem.sh JOBID [STEPID]   (default step: 0)
set -uo pipefail
export LC_ALL=C

JOBID=${1:-${SLURM_JOB_ID:-}}
STEP=${2:-0}
if [[ ! $JOBID =~ ^[0-9]+$ || ! $STEP =~ ^[0-9]+$ || $# -gt 2 ]]; then
    echo "Usage: $0 JOBID [STEPID] (numeric IDs; default step: 0)" >&2
    exit 1
fi

# Shared AWK functions. All memory amounts passed to human() are bytes.
HUMAN_AWK='function human(b) {
    if (b == "-" || b == "") return "-"
    if (b >= 1099511627776) return sprintf("%.2f TiB", b/1099511627776)
    if (b >= 1073741824)    return sprintf("%.2f GiB", b/1073741824)
    return sprintf("%.2f MiB", b/1048576)
}
function rss(v,    u,b,i) {
    v=toupper(v)
    if (v !~ /^[0-9]+([.][0-9]+)?[KMGTPE]?$/) return "-"
    u=substr(v,length(v),1)
    i=index("KMGTPE",u)
    b=v+0
    if (i) b*=1024^i
    return human(b)
}'

printf '============================================================\n'
printf '                    JOB MEMORY REPORT\n'
printf '============================================================\n'
printf 'Timestamp: %s\n' "$(date '+%Y-%m-%d %H:%M:%S %Z (%z)')"

# 1. Basic job information (one squeue call).
printf '\n-------------------- Job information -----------------------\n\n'
if ! info=$(squeue -h -j "$JOBID" \
    -o '%i|%u|%P|%T|%M|%l|%D|%C|%N|%j'); then
    echo "Could not query job $JOBID." >&2
    exit 1
fi
if [[ -z $info || $info == *$'\n'* ]]; then
    echo 'Expected exactly one active job; use its numeric job ID.' >&2
    exit 1
fi
IFS='|' read -r id user part state elapsed limit nnodes cpus nodelist name <<< "$info"
printf 'Job ID:       %s\nJob name:     %s\nUser:         %s\nPartition:    %s\nState:        %s\nElapsed:      %s\nTime limit:   %s\nAllocated CPUs: %s\n' \
       "$id" "$name" "$user" "$part" "$state" "$elapsed" "$limit" "$cpus"
if [[ $state != RUNNING && $state != COMPLETING && $state != SUSPENDED ]] ||
   [[ -z $nodelist || $nodelist == '(null)' ]]; then
    echo 'Job has no currently running allocation to monitor.' >&2
    exit 1
fi
if ! hostlist=$(scontrol show hostnames "$nodelist") || [[ -z $hostlist ]]; then
    echo 'Could not expand allocated node list.' >&2
    exit 1
fi
mapfile -t HOSTS <<< "$hostlist"
printf 'Allocated nodes: %s\nNode list:       %s\nMPI step:        %s.%s\n' \
       "${#HOSTS[@]}" "$nodelist" "$JOBID" "$STEP"

# 2. Slurm task-level memory statistics, not per-node totals.
printf '\n-------------------- Slurm statistics ----------------------\n\n'
if ! sstat -j "$JOBID" -a -n -P --noconvert \
    --format=JobID,NTasks,AveRSS,MaxRSS,MaxRSSNode,MaxRSSTask |
    awk -F'|' "$HUMAN_AWK"'
    BEGIN {
        printf "%-22s %8s %14s %14s %-16s %12s\n", 
               "JobID","NTasks","AveRSS","MaxRSS","MaxRSSNode","MaxRSSTask"
    }
    NF>=6 {
        printf "%-22s %8s %14s %14s %-16s %12s\n", 
               $1,($2==""?"-":$2),rss($3),rss($4),
               ($5==""?"-":$5),($6==""?"-":$6)
        rows++
    }
    END { if (!rows) print "No running step statistics available." }'; then
    echo 'WARNING: sstat failed; continuing with node measurements.' >&2
fi

# 3. Query whole-node RAM and the selected step cgroup on each node.
# Do not use ssh -n: the remote Bash program is sent through stdin.
# The marker prevents incidental SSH banner output from being parsed.
query_node() {
    timeout 20s ssh -T -o BatchMode=yes -o ConnectTimeout=5 \
        -o ServerAliveInterval=5 -o ServerAliveCountMax=2 \
        "$1" bash -s -- "$JOBID" "$STEP" <<'REMOTE'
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
REMOTE
}

printf '\n-------------------- Node memory usage ---------------------\n\n'
# Gather one row per allocated node, including failed SSH queries.
# Sort by whole-node used RAM (unavailable values last).
for node in "${HOSTS[@]}"; do
    if reply=$(query_node "$node"); then
        row=$(awk -F'|' '$1=="JOBMEM" && NF==5 {line=$0} END {print line}' <<< "$reply")
    else
        row=''
    fi
    if [[ $row =~ ^JOBMEM\|([0-9]+|-)\|([0-9]+|-)\|([0-9]+|-)\|([0-9]+|-)$ ]]; then
        used=${BASH_REMATCH[1]}
        avail=${BASH_REMATCH[2]}
        current=${BASH_REMATCH[3]}
        peak=${BASH_REMATCH[4]}
        [[ $used != '-' ]] || echo "WARNING: No whole-node RAM data on $node" >&2
        [[ $current != '-' ]] || echo "WARNING: Step $JOBID.$STEP current memory unavailable on $node" >&2
        [[ $peak != '-' ]] || echo "WARNING: Step $JOBID.$STEP peak memory unavailable on $node" >&2
    else
        echo "WARNING: Could not query $node" >&2
        used=-; avail=-; current=-; peak=-
    fi
    if [[ $used == '-' ]]; then missing=1; else missing=0; fi
    printf '%s|%s|%s|%s|%s|%s\n' "$missing" "$node" "$used" "$avail" "$current" "$peak"
done | sort -t'|' -k1,1n -k3,3n -k2,2 | cut -d'|' -f2- |
awk -F'|' -v expected="${#HOSTS[@]}" "$HUMAN_AWK"'
    BEGIN {
        label[2]="Node used"; label[3]="Node available"
        label[4]="MPI current"; label[5]="MPI peak"
        printf "%-16s %16s %16s %16s %16s\n", 
            "NODE",label[2],label[3],label[4],label[5]
    }
    function cell(i,kind) {
        if (kind=="Nodes") return n[i]+0 "/" expected
        if (!n[i]) return "-"
        if (kind=="Min") return human(lo[i]) " (" lonode[i] ")"
        if (kind=="Max") return human(hi[i]) " (" hinode[i] ")"
        if (kind=="Avg") return human(sum[i]/n[i])
        if (kind=="Total") return i==5 ? "-" : human(sum[i])
        if (kind=="Max/Min") return lo[i]>0 ? sprintf("%.2fx",hi[i]/lo[i]) : "-"
    }
    function summary(kind,    i) {
        printf "%-12s",kind
        for(i=2;i<=5;i++) printf " %25s",cell(i,kind)
        print ""
    }
    {
        printf "%-16s %16s %16s %16s %16s\n", 
               $1,human($2),human($3),human($4),human($5)
        for(i=2;i<=5;i++) {
            if ($i !~ /^[0-9]+$/) continue
            b=$i+0
            if(!n[i] || b<lo[i]) {lo[i]=b; lonode[i]=$1}
            if(!n[i] || b>hi[i]) {hi[i]=b; hinode[i]=$1}
            n[i]++; sum[i]+=b
        }
    }
    END {
        print "\n-------------------- Memory summary ------------------------\n"
        printf "%-12s %25s %25s %25s %25s\n", "METRIC",label[2],label[3],label[4],label[5]
        summary("Min"); summary("Max"); summary("Avg"); summary("Total")
        summary("Max/Min"); summary("Nodes")
        for(i=2;i<=5;i++) if(n[i]<expected) incomplete=1
        if(incomplete) print "\nWARNING: Incomplete data; summaries use available measurements only."
        print "\nNo total MPI peak is shown: node peaks may occur at different times."
    }'

printf '\nCompleted: %s\n' "$(date '+%Y-%m-%d %H:%M:%S %Z (%z)')"
printf '============================================================\n'
