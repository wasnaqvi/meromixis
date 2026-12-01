#!/bin/bash
#SBATCH --account=def-ncowan
#SBATCH --job-name=mm_gcmbuild
#SBATCH --time=3:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=4G
#SBATCH --output=/scratch/%u/pcm/logs/gcmbuild-%j.out
#
# newstart and the MPI/OpenMP gcm on a 64x48xNLEV grid, from the patched trunk
# (scripts/pcm/patch_trunk.py: zkh output, serialised table_tracers_condensable read).
#   sbatch --export=ALL,NLEV=80 gcm_build.sh            (TARGETS="gcm" to rebuild only the model)
# One after the other: two FCM builds must not share the tree.
set -uo pipefail
NLEV=${NLEV:-80}
P=/scratch/$USER/pcm
mkdir -p $P/logs
source $P/trunk/LMDZ.COMMON/arch/arch-FIR.env
module load perl/5.36.1
export PATH=$P/tools/modipsl_fcm/modipsl/modeles/LMDZ/tools/fcm/bin:$PATH
ulimit -s unlimited
cd $P/trunk/LMDZ.COMMON || exit 1
grep -c meromixis ../LMDZ.GENERIC/libf/phygeneric/vdifc_mod.F ../LMDZ.GENERIC/libf/phygeneric/generic_cloud_common_h.F90

rc_all=0
for target in ${TARGETS:-newstart gcm}; do
  par=""; [ $target = gcm ] && par="-parallel mpi_omp"
  log=$P/build_${target}_64x48x${NLEV}.log
  echo "=== $target 64x48x$NLEV $par ==="
  ./makelmdz_fcm -arch FIR -p generic -d 64x48x$NLEV -b 20x25 $par -j 8 $target > $log 2>&1
  rc=$?; echo "build rc=$rc"; rc_all=$((rc_all + rc))
  grep -iE "Build command finished|Error [0-9]|error #|Error:" $log | tail -5
done
ls -la bin/ | grep "64x48x$NLEV"
exit $rc_all
