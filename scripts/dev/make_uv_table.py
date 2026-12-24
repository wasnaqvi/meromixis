"""Build the stellar data in src/meromixis/data: the UV band of the kill test and the PCM's star.

* uv_160_230.csv: proxy M-dwarf photon spectra and UV cross-sections;
* gj176_muscles_v22.txt: the whole GJ 176 spectrum, for the PCM's ``stelspec_file``.

    python scripts/dev/make_uv_table.py DOWNLOAD_DIR      # needs astropy

DOWNLOAD_DIR is filled on the first run (about 10 MB) and reused after that.

* Stars: MUSCLES v2.2 adapt-const-res SEDs of GJ 176 and GJ 436, the usual stand-ins for
  K2-18, whose own near-UV spectrum has not been measured.  Stored as photons s-1 nm-1 per
  W of bolometric power, so a planet needs only its insolation.  Data: MUSCLES Treasury
  Survey, doi:10.17909/T9DG6F, CC BY 4.0 (France et al. 2016; Youngblood et al. 2016;
  Loyd et al. 2016).
* Cross-sections: NH3 and H2O photoabsorption near 298 K, from the files distributed with
  VULCAN (Tsai et al. 2017, 2021; Leiden-database format, Heays et al. 2017).  NH3 ends at
  226 nm and is set to zero beyond.

GJ 176 is measured (HST) from 0.12 to 0.57 um, 4% of its light; redward it is the PHOENIX
model MUSCLES fitted to the star, and beyond 5.5 um a 3632 K blackbody continues it here.

UV table, 1-nm bins: plain means of the cross-sections, integrals of the photon spectra.
"""
import sys
import urllib.request
from pathlib import Path

import numpy as np
from astropy.io import fits

MUSCLES = ("https://archive.stsci.edu/missions/hlsp/muscles/v22/{s}/"
           "hlsp_muscles_multi_multi_{s}_broadband_v22_adapt-const-res-sed.fits")
VULCAN = "https://raw.githubusercontent.com/exoclime/VULCAN/master/thermo/photo_cross/{m}/{m}_cross.csv"
EDGES = np.arange(160.0, 230.5, 1.0)  # nm
H, C = 6.62607015e-34, 2.99792458e8


def get(url: str, path: Path) -> Path:
    if not path.is_file():
        urllib.request.urlretrieve(url, path)
    return path


def bin_integral(x, y):
    """Integral of y(x) over each bin, exact for piecewise-linear y."""
    grid = np.union1d(x, EDGES)
    yg = np.interp(grid, x, y)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (yg[1:] + yg[:-1]) * np.diff(grid))])
    return np.diff(np.interp(EDGES, grid, cum))


def star(path: Path) -> np.ndarray:
    """Photons s-1 nm-1 per W bolometric in each bin."""
    d = fits.open(path)[1].data
    wl = np.asarray(d["WAVELENGTH"], float) / 10.0  # nm
    f = np.asarray(d["FLUX"], float)
    b = np.asarray(d["BOLOFLUX"], float)  # flux density / bolometric flux, per Angstrom
    ok = np.isfinite(f) & np.isfinite(b)
    ok &= np.concatenate([[True], np.diff(wl) > 0])
    return bin_integral(wl[ok], b[ok] * 10.0 * wl[ok] * 1e-9 / (H * C))


def bolometric(path: Path):
    """(um, share of the bolometric flux per um), strictly ascending."""
    d = fits.open(path)[1].data
    wl, b = np.asarray(d["WAVELENGTH"], float) / 1e4, np.asarray(d["BOLOFLUX"], float) * 1e4
    ok = np.isfinite(wl) & np.isfinite(b)
    wl, b = wl[ok], b[ok]
    up = np.concatenate([[True], np.diff(wl) > 0])
    return wl[up], b[up]


def write_pcm_spectrum(path: Path, out: Path, teff=3632.0, lo=0.1, hi=60.0, resolution=1000):
    """Two columns, um and flux per um, under exactly one header line, as the PCM reads them."""
    def planck(w):
        return 1.0 / w**5 / np.expm1(14387.77 / (w * teff))

    wl, b = bolometric(path)
    tail = np.geomspace(wl[-1], hi * 1.01, 4000)[1:]
    b = np.r_[b, planck(tail) * np.mean(b[wl > 5.3] / planck(wl[wl > 5.3]))]
    wl = np.r_[wl, tail]
    edge = np.geomspace(lo, hi, int(np.log(hi / lo) * resolution) + 1)
    cum = np.r_[0.0, np.cumsum(0.5 * (b[1:] + b[:-1]) * np.diff(wl))]
    flux = np.diff(np.interp(edge, wl, cum)) / np.diff(edge)  # bin means keep the energy
    head = ("wavelength(um) flux(per um, share of bolometric): GJ 176, MUSCLES v2.2, doi:10.17909/T9DG6F, CC BY 4.0; "
            "HST below 0.57 um, PHOENIX to 5.5 um, 3632 K blackbody beyond; R=1000 bins")
    rows = "".join(f"{w:.6e} {max(f, 0.0):.6e}\n" for w, f in zip(np.sqrt(edge[1:] * edge[:-1]), flux))
    out.write_text(head + "\n" + rows, encoding="ascii", newline="\n")
    print(f"wrote {out}: {len(flux)} points, {np.sum(flux * np.diff(edge)):.4f} of the bolometric flux")


def cross(path: Path) -> np.ndarray:
    d = np.genfromtxt(path, delimiter=",", comments="#")
    wl, s = np.r_[d[:, 0], d[-1, 0] + 1e-6, 400.0], np.r_[d[:, 1], 0.0, 0.0]
    return bin_integral(wl, s)


def main():
    src = Path(sys.argv[1])
    src.mkdir(parents=True, exist_ok=True)
    cols = {"wl_nm": 0.5 * (EDGES[1:] + EDGES[:-1])}
    for m in ("NH3", "H2O"):
        cols[f"sigma_{m.lower()}_cm2"] = cross(get(VULCAN.format(m=m), src / f"{m}.csv"))
    for s in ("gj176", "gj436"):
        cols[s] = star(get(MUSCLES.format(s=s), src / f"{s}.fits"))
    out = Path(__file__).resolve().parents[2] / "src/meromixis/data/uv_160_230.csv"
    head = ("# UV band of the NH3 kill test, 1-nm bins; written by scripts/dev/make_uv_table.py\n"
            "# gj176, gj436: photons s-1 nm-1 per W bolometric (MUSCLES v2.2, doi:10.17909/T9DG6F, CC BY 4.0)\n"
            "# sigma: photoabsorption near 298 K, cm2 (VULCAN distribution of the Leiden database)\n")
    rows = "\n".join(",".join([f"{cols['wl_nm'][i]:.1f}"] + [f"{cols[k][i]:.4e}" for k in list(cols)[1:]])
                     for i in range(len(EDGES) - 1))
    out.write_text(head + ",".join(cols) + "\n" + rows + "\n", encoding="utf-8", newline="\n")
    print(f"wrote {out}")
    write_pcm_spectrum(src / "gj176.fits", out.with_name("gj176_muscles_v22.txt"))


if __name__ == "__main__":
    main()
