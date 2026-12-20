#!/bin/bash
#SBATCH --account=def-ncowan
#SBATCH --job-name=mm_opacity_build
#SBATCH --time=0:40:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=/scratch/%u/pcm/logs/opacity-build-%j.out
#
# Inspect the opacity inputs, then build the variable-water corrk tables with the far-IR
# bands left to CIA (none) and filled from the 200-250 cm-1 band (fill).  Small and short,
# so it backfills: each build takes a few minutes and under 4 GB.
#   sbatch --export=ALL,DATA=/project/def-ncowan/$USER/opacity build_table_job.sh
set -uo pipefail
module load StdEnv/2023 python/3.12.4
source ~/envs/exok-env/bin/activate
A=/scratch/$USER/pcm/analysis/opacity
C=/scratch/$USER/pcm/datagcm/corrk_data
python -I $A/inspect_inputs.py "$DATA" $C/null_H2He_20x25
for mode in ${MODES:-none fill}; do
  python -I $A/build_table.py "$DATA" $C/null_H2He_20x25 $C/exomolop_Z100_h2ovar_farIR$mode --farir $mode || exit 1
done
