"""Stellar UV in the NH3 band: proxy spectra, NH3 absorption and water shielding.

K2-18's near-UV spectrum has not been measured.  The usual stand-ins are the M dwarfs
GJ 176 and GJ 436, whose MUSCLES spectra give ~1e11 photons cm-2 s-1 (global mean,
160-230 nm) at K2-18 b, about 1/100 of the 1e13 this project first assumed and 3-5 times
*below* a 3457 K blackbody: the photosphere is line-blanketed there, so a blackbody is not
a lower bound.  Stand-ins differ from K2-18 in age and activity, so treat the flux as
uncertain by a factor of several either way.

Water left above the cold trap absorbs the same light shortward of ~195 nm, where these
stars emit over half of the band's photons.  CO2 absorbs there too, but ~20 times more
weakly at 160 nm and >100 times beyond 170 nm, and is left out.  Cross-sections are for ~298 K; colder water absorbs less beyond
~180 nm, so shielding is slightly overestimated.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np

STARS = ("gj176", "gj436")
_TABLE = Path(__file__).with_name("data") / "uv_160_230.csv"


@lru_cache(maxsize=1)
def uv_table() -> dict:
    """1-nm bins: ``wl`` (nm), ``nh3`` and ``h2o`` cross-sections (m2), and each star's
    photons s-1 nm-1 per W of bolometric power."""
    lines = [ln for ln in _TABLE.read_text(encoding="utf-8").splitlines() if ln and not ln.startswith("#")]
    d = dict(zip(lines[0].split(","), np.loadtxt(lines[1:], delimiter=",").T))
    out = {"wl": d["wl_nm"], "nh3": d["sigma_nh3_cm2"] * 1e-4, "h2o": d["sigma_h2o_cm2"] * 1e-4}
    out.update({s: d[s] for s in STARS})
    return out


def photon_spectrum(star: str, insolation: float, geometry: float = 0.25) -> np.ndarray:
    """Photons m-2 s-1 per 1-nm bin at a planet with substellar flux ``insolation`` (W m-2).

    ``geometry`` = 1/4 converts the substellar flux to a global mean.
    """
    if star not in STARS:
        raise ValueError(f"star must be one of {STARS}")
    return geometry * insolation * uv_table()[star]
