#!/bin/bash
#SBATCH --account=def-ncowan
#SBATCH --job-name=mm_stageB
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --output=/scratch/%u/pcm/logs/stageB-%x-%j.out
#
# One segment of a Stage B run (make_stageB.py).  The first segment makes its own
# start files with newstart from the seed archive (the lon-lat core cannot cold-start
# generic physics); later segments continue from restart.nc / restartfi.nc.
#   sbatch -J <run_id> --export=ALL,RUN=<run_id>,NLEV=80 stageB_job.sh
#   sbatch -J <run_id> --cpus-per-task=4 --export=ALL,RUN=<run_id>,NLEV=80 stageB_job.sh   # OpenMP
# OpenMP > 1 needs the patched trunk (scripts/pcm/patch_trunk.py): unpatched, ranks race
# on the table_tracers_condensable read.
set -uo pipefail
: "${RUN:?RUN must name a run directory}"
NLEV=${NLEV:-80}
P=/scratch/$USER/pcm
SEED=$P/seed/reference_trappist1c_64x48x50_b32x36
d=$P/runs/$RUN

source $P/trunk/LMDZ.COMMON/arch/arch-FIR.env
ulimit -s unlimited
export OMP_STACKSIZE=400M
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

cd "$d" || exit 1
echo "=== $RUN: $SLURM_NTASKS ranks x $OMP_NUM_THREADS threads, $NLEV levels ==="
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
ln -sfn "$DG" datadir  # newstart
ln -sf $P/trunk/LMDZ.COMMON/bin/gcm_64x48x${NLEV}_phygeneric_b20x25_para.e gcm.e
grep -E "^ *(nday|moist_convection_inhibition|virtual_theta_correction|corrkdir|intheat) *=" run.def callphys.def

num=$(cat num_run 2>/dev/null || echo 0)
next=$((num + 1))
if [ "$num" -eq 0 ]; then
  echo "--- newstart ---"
  rm -f start.nc startfi.nc restart.nc restartfi.nc
  cp $SEED/start_archive.nc .
  timeout 900 $P/trunk/LMDZ.COMMON/bin/newstart_64x48x${NLEV}_phygeneric_b20x25_seq.e < newstart.in > lnewstart 2>&1
  echo "newstart rc=$?"
  grep -E "Could not find|problem reading|wrong input|not found|initialized using|found all expected" lnewstart | head
  [ -f restart.nc ] && [ -f restartfi.nc ] || { echo "newstart wrote no restart files"; tail -20 lnewstart; exit 1; }
  mv restart.nc start.nc; mv restartfi.nc startfi.nc; rm -f start_archive.nc
fi

rm -f used_*.def diagfi.nc restart.nc restartfi.nc
t0=$(date +%s)
# moistadj_generic prints "moist adjustment for GCS" on every call (~55 million lines,
# 1.5 GB per 1500-day segment); on a slow /scratch that write alone tripled the run time.
srun ./gcm.e 2>&1 | grep -av "moist adjustment for GCS" > lrun$next
rc=${PIPESTATUS[0]}
echo "gcm rc=$rc, $(( ($(date +%s) - t0) / 60 )) min"
grep -iE "^ *(moist_convection_inhibition|virtual_theta_correction|nday) *=" used_callphys.def used_run.def
grep -iE "kmatrix bounds|abort|Everything is cool" lrun$next | sort | uniq -c | head
grep -viE "^#[0-9]|^ *$" lrun$next | tail -6
ls -la *.nc
grep -q "Everything is cool" lrun$next || exit 1

mkdir -p segments
cp restart.nc "segments/restart${next}.nc"; cp restartfi.nc "segments/restartfi${next}.nc"
mv diagfi.nc "segments/diagfi${next}.nc"
mv restart.nc start.nc; mv restartfi.nc startfi.nc
echo "$next" > num_run
