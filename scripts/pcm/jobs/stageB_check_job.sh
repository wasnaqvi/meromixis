#!/bin/bash
#SBATCH --account=def-ncowan
#SBATCH --job-name=mm_stageBcheck
#SBATCH --time=4:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --output=/scratch/%u/pcm/logs/stageBcheck-%A_%a.out
#
# stageB_check.py on a list of Stage B runs, one per array task, so a dropped login
# link cannot kill the analysis.  Summaries go to $P/summaries/<run>.npz and .log.
#   sbatch --array=0-6 --export=ALL,RUNS="r1 r2 ...",EVERY=2 stageB_check_job.sh
set -uo pipefail
P=/scratch/$USER/pcm
read -ra runs <<< "$RUNS"
r=${runs[$SLURM_ARRAY_TASK_ID]}
mkdir -p $P/summaries
cd $HOME/meromixis || exit 1
MEROMIXIS_REPO=$HOME/meromixis ~/envs/meromixis-env/bin/python -W ignore scripts/pcm/checks/stageB_check.py \
  $P/runs/$r --every ${EVERY:-1} --out $P/summaries/$r.npz > $P/summaries/$r.log 2>&1
echo "$r rc=$?"
cp $P/runs/$r/manifest.json $P/summaries/$r.manifest.json
