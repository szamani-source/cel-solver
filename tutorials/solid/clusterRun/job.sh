#!/bin/sh
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.4.0 of 2026-12-31
#
# Runs ./Allrun inside a cluster job and stops it cleanly before the job's time is up, so
# that the next job goes on from the last write. Write the job script around it and submit it
# more than once; the jobs wait for each other, and one that finds the run finished ends:
#   celfoam slurm -n 4 -t 00:30:00 -J tank -- ./job.sh
#   sbatch --dependency=singleton job.slurm      # repeat this line, one for each half hour
# Without SLURM, to try it: ./job.sh 0.5         # stops after half a minute
cd "${0%/*}" || exit
case=case                   # the folder with the Allrun and Allstop of the setup tool
margin=120                  # s kept for stopping and for joining the parts of the last write
status() { cat "$case/run.status" 2> /dev/null; }
# finished, and the end time was not raised since
finished() { status | grep -q '^finished' && [ ! "$case/system/controlDict" -nt "$case/run.status" ]; }

if finished; then
    echo "job.sh: nothing left to do: $(status)"
    exit 0
fi

now=$(date +%s)
if [ -n "$1" ]; then
    stop=$(awk -v t="$now" -v m="$1" 'BEGIN { printf "%d", t + 60*m }')
elif [ -n "$SLURM_JOB_END_TIME" ]; then
    stop=$((SLURM_JOB_END_TIME - margin))
else
    stop=""                 # no limit known: run to the end
fi

asked=""
./Allrun &                  # your own case: "./$case/Allrun" &
run=$!
while kill -0 "$run" 2> /dev/null; do
    if [ -n "$stop" ] && [ "$(date +%s)" -ge "$stop" ]; then
        [ -n "$asked" ] || echo "job.sh: time is nearly up"
        asked=yes
        # run.stop is the request; ask again if a run that was only starting removed it
        [ -x "$case/Allstop" ] && [ ! -f "$case/run.stop" ] && "./$case/Allstop"
    fi
    sleep 1
done
wait "$run"

echo "job.sh: $(status)"
finished || echo "job.sh: submit the job again to go on (or run ./job.sh)"
