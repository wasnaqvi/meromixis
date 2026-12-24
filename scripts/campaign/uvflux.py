"""The NH3-dissociating photon flux: proxy stars against a blackbody.

docs/VERIFY.md C4 flags the kill test's Phi_UV = 1e13 photons cm-2 s-1 as a hand
estimate.  We can do better than a guess without a measured spectrum, by noting that
for a blackbody the band-to-bolometric ratio is fixed by Teff alone, and the
bolometric flux is already set by the forcing label (F_sub = 4 sigma teq^4).  That
gives the *photospheric* flux exactly, with no stellar radius needed.

It is NOT a lower bound, as this file claimed until December 2026.  Line blanketing makes
an M-dwarf photosphere far fainter than a blackbody here, and the measured MUSCLES
spectra of GJ 176 and GJ 436, chromosphere included, lie 3-5 times BELOW the 3457 K
blackbody.  Because K_crit scales with eta * Phi_UV, that makes the ammonia barrier harder
to maintain.  The ensemble is now centred on GJ 176 (``proxy_photon_flux``).
"""
from __future__ import annotations

import numpy as np

H_PLANCK, C_LIGHT, K_BOLTZ = 6.62607015e-34, 2.99792458e8, 1.380649e-23
SIGMA_SB = 5.670374419e-8
NH3_BAND = (160.0, 230.0)  # nm: NH3 photodissociation continuum


def planck_lambda(wl_nm, teff: float):
    """B_lambda in W m-2 sr-1 nm-1."""
    wl = np.asarray(wl_nm, float) * 1e-9
    a = 2.0 * H_PLANCK * C_LIGHT**2 / wl**5
    return a / np.expm1(H_PLANCK * C_LIGHT / (wl * K_BOLTZ * teff)) * 1e-9


def photospheric_photon_flux(teq: float, teff: float = 3457.0, band=NH3_BAND,
                             geometry: float = 0.25) -> float:
    """Global-mean photon flux (m-2 s-1) in ``band`` for a blackbody star.

    Normalises a Planck spectrum to the substellar bolometric flux 4 sigma teq^4,
    so no stellar radius or orbital distance is required.
    """
    from meromixis.barrier import photon_flux_from_spectrum

    wl = np.geomspace(50.0, 50000.0, 20000)
    b = planck_lambda(wl, teff)
    f_sub = 4.0 * SIGMA_SB * teq**4
    spec = b * (f_sub / np.trapezoid(b, wl))  # W m-2 nm-1 at the planet
    return photon_flux_from_spectrum(wl, spec, band=band, geometry=geometry)


def proxy_photon_flux(teq: float, star: str = "gj176") -> float:
    """Global-mean photons m-2 s-1, 160-230 nm, from a MUSCLES stand-in for K2-18."""
    from meromixis.uv import photon_spectrum

    return float(photon_spectrum(star, 4.0 * SIGMA_SB * teq**4).sum())


if __name__ == "__main__":
    for t in (250.0, 300.0, 350.0):
        f = photospheric_photon_flux(t)
        g, h = proxy_photon_flux(t, "gj176"), proxy_photon_flux(t, "gj436")
        print(f"teq={t:5.0f} K  photons cm-2 s-1: blackbody {f * 1e-4:.2e}  GJ 176 {g * 1e-4:.2e}  "
              f"GJ 436 {h * 1e-4:.2e}  (first hand estimate 1e13)")
