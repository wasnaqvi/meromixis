#!/bin/bash
# Submit NSEG chained segments of one Stage B run (stageB_job.sh), each after the last succeeds.
#   submit_chain.sh RUN NSEG [extra sbatch options...]
#   submit_chain.sh T265_Z100_b2mixon_L80 10 --time=14:00:00 --cpus-per-task=8 --mem-per-cpu=1G
#   submit_chain.sh T265_Z100_b3on_L160 3 --dependency=afterok:<build job> ...
# NLEV is read from the run id (_L<n>).  Prints the job ids.
set -euo pipefail
RUN=$1; NSEG=$2; shift 2
NLEV=${RUN##*_L}
here=$(cd "$(dirname "$0")" && pwd)
dep=()
for arg in "$@"; do [[ $arg == --dependency=* ]] && dep=("$arg"); done
opts=()
for arg in "$@"; do [[ $arg == --dependency=* ]] || opts+=("$arg"); done
ids=""
for s in $(seq "$NSEG"); do
  id=$(sbatch --parsable -J "$RUN" "${opts[@]}" "${dep[@]}" --export=ALL,RUN="$RUN",NLEV="$NLEV" "$here/stageB_job.sh" 2>/dev/null)
  dep=("--dependency=afterok:$id")
  ids="$ids $id"
done
echo "$RUN:$ids"
