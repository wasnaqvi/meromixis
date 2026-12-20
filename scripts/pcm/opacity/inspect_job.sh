#!/bin/bash
#SBATCH --account=def-ncowan
#SBATCH --job-name=mm_opacity_inspect
#SBATCH --time=0:45:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --output=/scratch/%u/pcm/logs/opacity-inspect-%j.out
#
# Open the downloaded k-tables with exo_k and print grids, units and the PCM band files.
#   sbatch --export=ALL,DATA=/project/def-ncowan/$USER/opacity,CORRK=<corrk dir> inspect_job.sh
set -uo pipefail
module load StdEnv/2023 python/3.12.4
source ~/envs/exok-env/bin/activate
cd "$(dirname "$0")" 2>/dev/null || cd /scratch/$USER/pcm/analysis/opacity
python -I /scratch/$USER/pcm/analysis/opacity/inspect_inputs.py "$DATA" "$CORRK"
