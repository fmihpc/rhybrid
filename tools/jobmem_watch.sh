#!/usr/bin/env bash

JOBID=${1:?Usage: $0 JOBID}
STEP=0   # Slurm job step ID to monitor (0 = first srun step).
N=10     # Interval between memory reports (minutes).
WAIT=120 # Interval between job state checks before execution (seconds).

mkdir -p "jobmem_${JOBID}"

# Wait until the job starts running.
while true
do
    if ! STATE=$(squeue -h -j "$JOBID" -o '%T'); then
        echo "ERROR: Could not query job $JOBID."
        exit 1
    fi

    case "$STATE" in
        RUNNING)
            echo "$(date): Job $JOBID is running."
            break
            ;;
        PENDING|CONFIGURING)
            echo "$(date): Job $JOBID is $STATE. Waiting..."
            sleep "$WAIT"
            ;;
        *)
            echo "$(date): Job $JOBID is no longer waiting to run (state: ${STATE:-not found})."
            exit 1
            ;;
    esac
done

# Monitor memory usage.
while ./jobmem.sh "$JOBID" "$STEP" \
    > "jobmem_${JOBID}/jobmem_$(date +%Y-%m-%d_%H-%M-%S).log" 2>&1
do
    sleep "${N}m"
done

echo "$(date): Memory monitoring finished."
