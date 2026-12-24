#!/bin/bash
#SBATCH --account=def-ncowan
#SBATCH --job-name=mm_g1sweep
#SBATCH --time=16:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --output=/scratch/%u/pcm/logs/g1sweep-%A_%a.out
# One rcm1d run per array task, from a list written by make_greyp_sweep.py:
#   sbatch --array=0-13 --export=ALL,LIST=/scratch/$USER/pcm/runs/<name>.txt,NLEV=160 g1sweep_job.sh
# 36 500 days at 160 levels is ~5 h (20 000 days took 2.7-2.9 h).
set -uo pipefail
: "${LIST:?LIST must name a run list}"
NLEV=${NLEV:-160}
rid=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$LIST")
d=/scratch/$USER/pcm/runs/$rid
source /scratch/$USER/pcm/trunk/LMDZ.COMMON/arch/arch-FIR.env
ulimit -s unlimited
export OMP_STACKSIZE=400M OMP_NUM_THREADS=1
cd "$d" || exit 1
echo "=== $rid, $NLEV levels ==="
ln -sfn /scratch/$USER/pcm/datagcm datagcm
# The datagcm table is shared, so check its water row is the one this run was built for
# (h2o_row.txt; runs without one, before Dec 2026, used the liquid row).
row=$(grep -o 'delta_vapH=[0-9.]*' h2o_row.txt 2>/dev/null || echo delta_vapH=45038.2)
grep -E '^H2O[[:space:]]' datagcm/table_tracers_condensable | grep -qF "$row" \
  || { echo "$PWD needs the H2O row with $row in table_tracers_condensable"; exit 1; }
# The star's spectrum is shared too.  Runs before Dec 2026 name none (blackbody).
spec=$(sed -n 's/^stelspec_file *= *\([^ ]*\).*/\1/p' callphys.def)
[ -z "$spec" ] || cmp -s "$spec" "datagcm/stellar_spectra/$spec" \
  || { echo "copy $PWD/$spec into datagcm/stellar_spectra first"; exit 1; }
ln -sf /scratch/$USER/pcm/trunk/LMDZ.COMMON/bin/rcm1d_${NLEV}_phygeneric_b20x25_seq.e rcm1d.e
grep -E "^(ndt|corrkdir|intheat|Fat1AU|moist_convection_inhibition|virtual_theta_correction)" rcm1d.def callphys.def
head -2 profile
rm -f diagfi.nc restartfi.nc profile.out
./rcm1d.e > lrun_g1 2>&1
echo "rc=$?"
grep -E "inifis: (moist_convection_inhibition|virtual_theta)|USING DEFAULTS : (ichoice|moist_convection|virtual_theta)|kmatrix bounds" lrun_g1 | sort -u
grep -viE "^#[0-9]|^ *$" lrun_g1 | tail -4
ls -la *.nc
