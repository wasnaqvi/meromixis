#!/bin/bash
#SBATCH --account=def-ncowan
#SBATCH --job-name=mm_g23
#SBATCH --time=3:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --output=/scratch/%u/pcm/logs/g23-%A_%a.out
#SBATCH --array=0-2
#
# Gates G2 (dry dynamics) and G3 (lid survival, with its no-inhibition control),
# double-grey, 64x48x40.  One array task per run.
set -uo pipefail
RUNS=(T265_Z100_g2dry T265_Z100_g3lid T265_Z100_g3noinh)
d=/scratch/$USER/pcm/runs/${RUNS[$SLURM_ARRAY_TASK_ID]}

source /scratch/$USER/pcm/trunk/LMDZ.COMMON/arch/arch-FIR.env
ulimit -s unlimited
export OMP_STACKSIZE=400M
# One thread per rank: specie_parameters_table (generic_cloud_common_h.F90) opens
# table_tracers_condensable on the fixed unit 117 from every OpenMP thread, so with
# two threads one closes the file while the other reads it ("End of file" at its
# first read on 4 of 24 ranks).
export OMP_NUM_THREADS=1

cd "$d" || exit 1
echo "=== $(basename $d) in $d ==="
# Each run reads the datagcm it was built for: datagcm_icefit (make_datagcm_icefit.sh) if its
# h2o_row.txt names the ice-fit row, else datagcm (liquid row: runs before Dec 2026 have no
# h2o_row.txt).  DATAGCM=<path> overrides; the table and spectrum are checked either way.
row=$(grep -o 'delta_vapH=[0-9.]*' h2o_row.txt 2>/dev/null || echo delta_vapH=45038.2)
case $row in delta_vapH=45038.2) DG=datagcm ;; *) DG=datagcm_icefit ;; esac
DG=${DATAGCM:-/scratch/$USER/pcm/$DG}
ln -sfn "$DG" datagcm
grep -E '^H2O[[:space:]]' datagcm/table_tracers_condensable | grep -qF "$row" \
  || { echo "$PWD needs the H2O row with $row in $DG/table_tracers_condensable"; exit 1; }
spec=$(sed -n 's/^stelspec_file *= *\([^ ]*\).*/\1/p' callphys.def)  # none in blackbody runs
[ -z "$spec" ] || cmp -s "$spec" "datagcm/stellar_spectra/$spec" \
  || { echo "copy $PWD/$spec into $DG/stellar_spectra first"; exit 1; }
ln -sf /scratch/$USER/pcm/trunk/LMDZ.COMMON/bin/gcm_64x48x40_phygeneric_b20x25_para.e gcm.e
# The lon-lat core cannot cold-start generic physics; start files come from make_starts.sh.
ls -la start.nc startfi.nc || { echo "no start files: run make_starts.sh first"; exit 1; }
rm -f lrun_g23 used_*.def diagfi.nc restart.nc restartfi.nc

srun ./gcm.e > lrun_g23 2>&1
echo "gcm rc=$?"
grep -viE "^#[0-9]|^ *$" lrun_g23 | tail -25
echo "--- outputs ---"
ls -la *.nc 2>/dev/null
