#!/bin/bash
# Fetch the public inputs for the variable-water correlated-k table (Paper I):
# ExoMolOP R=1000 k-tables in petitRADTRANS HDF5 (Chubb et al. 2021) for H2O, CH4, CO2,
# CO and NH3, and the HITRAN 2011 H2-H2 and H2-He CIA.  Run on a Fir login node
# (compute nodes have no internet) under nohup, so a dropped link does not stop it:
#   nohup bash fetch_opacity.sh DATA_DIR > DATA_DIR/fetch.log 2>&1 &
# Re-running skips files already present.
set -uo pipefail
D=${1:?usage: fetch_opacity.sh DATA_DIR}
mkdir -p "$D/exomolop" "$D/cia"

get() {  # url file
  if [ -s "$2" ]; then echo "have $2"; return; fi
  if curl -fL --retry 3 --retry-delay 10 --connect-timeout 30 -o "$2.part" "$1"; then
    mv "$2.part" "$2"; echo "got $2 $(du -h "$2" | cut -f1)"
  else
    rm -f "$2.part"; echo "FAILED $1"
  fi
}

cd "$D/exomolop" || exit 1
E=https://www.exomol.com/db
get "https://zenodo.org/records/5722861/files/1H2-16O__POKAZATEL__R1000_0.3-50mu.ktable.petitRADTRANS.h5?download=1" \
    1H2-16O__POKAZATEL__R1000_0.3-50mu.ktable.petitRADTRANS.h5
get $E/CH4/12C-1H4/MM/12C-1H4__MM.R1000_0.3-50mu.ktable.petitRADTRANS.h5 12C-1H4__MM.R1000_0.3-50mu.ktable.petitRADTRANS.h5
get $E/CO2/12C-16O2/UCL-4000/12C-16O2__UCL-4000.R1000_0.3-50mu.ktable.petitRADTRANS.h5 12C-16O2__UCL-4000.R1000_0.3-50mu.ktable.petitRADTRANS.h5
get $E/CO/12C-16O/Li2015/12C-16O__Li2015.R1000_0.3-50mu.ktable.petitRADTRANS.h5 12C-16O__Li2015.R1000_0.3-50mu.ktable.petitRADTRANS.h5
get $E/NH3/14N-1H3/CoYuTe/14N-1H3__CoYuTe.R1000_0.3-50mu.ktable.petitRADTRANS.h5 14N-1H3__CoYuTe.R1000_0.3-50mu.ktable.petitRADTRANS.h5
echo "md5 H2O $(md5sum 1H2-16O__POKAZATEL__R1000_0.3-50mu.ktable.petitRADTRANS.h5 | cut -d' ' -f1) (Zenodo: fb8a63a6965456a7fb09574c50b063dc)"

cd "$D/cia" || exit 1
get https://hitran.org/data/CIA/main/H2-H2_2011.cia H2-H2_2011.cia
get https://hitran.org/data/CIA/main/H2-He_2011.cia H2-He_2011.cia

ls -l "$D/exomolop" "$D/cia"
echo FETCH DONE
