#!/bin/bash
# Make datagcm_icefit next to datagcm on Fir, so runs on the two water rows can coexist.
#
#   bash scripts/pcm/make_datagcm_icefit.sh [/scratch/$USER/pcm]
#
# datagcm         the liquid H2O row: every run built before Dec 2026.  Only read here.
# datagcm_icefit  the row in experiments/table_tracers_condensable.H2O and the GJ 176 spectrum.
# Everything else (corrk_data, ...) is linked to datagcm, so new opacity tables reach both.
# The job scripts pick the directory from each run's h2o_row.txt.  Safe to run again.
set -euo pipefail
P=${1:-/scratch/$USER/pcm}
repo=$(cd "$(dirname "$0")/../.." && pwd)
old=$P/datagcm new=$P/datagcm_icefit
table=table_tracers_condensable spec=gj176_muscles_v22.txt

grep -E '^H2O[[:space:]]' "$old/$table" | grep -qF 'delta_vapH=45038.2' \
  || { echo "$old/$table does not hold the liquid H2O row (delta_vapH=45038.2); put it back first"; exit 1; }
row=$(grep -E '^H2O[[:space:]]' "$repo/experiments/$table.H2O")

mkdir -p "$new/stellar_spectra"
for f in "$old"/*; do
  case ${f##*/} in "$table"|stellar_spectra) ;; *) ln -sfn "$f" "$new/${f##*/}" ;; esac
done
for f in "$old"/stellar_spectra/*; do
  [ ! -e "$f" ] || [ "${f##*/}" = "$spec" ] || ln -sfn "$f" "$new/stellar_spectra/${f##*/}"
done
# write aside, then rename: a running job never sees half a file
cp "$repo/src/meromixis/data/$spec" "$new/stellar_spectra/.$spec.tmp"
mv -f "$new/stellar_spectra/.$spec.tmp" "$new/stellar_spectra/$spec"
awk -v row="$row" '/^H2O[[:space:]]/ {print row; next} {print}' "$old/$table" > "$new/.$table.tmp"
mv -f "$new/.$table.tmp" "$new/$table"

echo "datagcm:        $(grep -E '^H2O[[:space:]]' "$old/$table")"
echo "datagcm_icefit: $(grep -E '^H2O[[:space:]]' "$new/$table")"
ls -la "$new" "$new/stellar_spectra"
