#!/bin/bash
#SBATCH --account=def-ncowan
#SBATCH --job-name=mm_coldtrap
#SBATCH --time=2:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --output=/scratch/%u/pcm/logs/coldtrap-%A_%a.out
#
# coldtrap_check.py on a list of runs, one per array task, so a dropped login link
# cannot kill the analysis.  Results go to $P/coldtrap/<run>.log and .npz.
#   sbatch --array=0-9 --export=ALL,RUNS="r1 r2 ...",DAYS=5000 coldtrap_check_job.sh
# REPO (default ~/meromixis) is the code copy to import; point it elsewhere while chains
# that use ~/meromixis are running.
set -uo pipefail
P=/scratch/$USER/pcm
read -ra runs <<< "$RUNS"
r=${runs[$SLURM_ARRAY_TASK_ID]}
mkdir -p $P/coldtrap
REPO=${REPO:-$HOME/meromixis}
cd "$REPO" || exit 1
MEROMIXIS_REPO=$REPO ~/envs/meromixis-env/bin/python -W ignore "${SCRIPT:-$P/analysis/coldtrap_check.py}" \
  $P/runs/$r --days "${DAYS:-5000}" --every "${EVERY:-1}" --out $P/coldtrap/$r.npz > $P/coldtrap/$r.log 2>&1
echo "$r rc=$?"
