#!/bin/bash
#SBATCH --account=def-ncowan
#SBATCH --job-name=mm_ckcheck
#SBATCH --time=0:30:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=/scratch/%u/pcm/logs/ckcheck-%j.out
#
# ck_sweep_check.py on the grey and correlated-k 1-D sweeps and the lid test, queued
# behind them so a dropped login link cannot stop it:
#   sbatch --dependency=afterany:<sweep job>:<lid-test job> ck_sweep_check_job.sh
# Writes $OUT.log and $OUT.npz.  REPO (default ~/meromixis) is the code copy to import.
set -uo pipefail
P=/scratch/$USER/pcm
R=$P/runs
REPO=${REPO:-$HOME/meromixis}
OUT=${OUT:-$P/coldtrap/ck_sweep}
LISTS=${LISTS:-"$R/sweep_t90_lid_L160_Z100.txt $R/sweep_t90_lid_L160_Z100_ck.txt $R/lidtest_T265_top2.txt"}
mkdir -p "$(dirname "$OUT")"
cd "$REPO" || exit 1
# shellcheck disable=SC2086  # LISTS is a list of paths
MEROMIXIS_REPO=$REPO ~/envs/meromixis-env/bin/python -W ignore "${SCRIPT:-$P/analysis/cksweep/ck_sweep_check.py}" \
  "$R" $LISTS --years "${YEARS:-10}" --out "$OUT.npz" > "$OUT.log" 2>&1
echo "rc=$? -> $OUT.log"
