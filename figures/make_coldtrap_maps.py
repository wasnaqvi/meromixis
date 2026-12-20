"""Where the 3-D cold trap dries the air, AAS style.

    python figures/make_coldtrap_maps.py <coldtrap_dir> <out_dir>

<coldtrap_dir> holds <run_id>.npz from scripts/pcm/checks/coldtrap_check.py: time means
over the last 5000 d of each run.  Writes PDF + PNG + SVG of coldtrap_maps.  For four
runs it shows the cold-trap temperature against its global mean (left), and the fraction
of outputs in which the column sits within 10% of saturation at its trap, i.e. is drying
the air that crosses it (right).  Longitude is counted from the substellar point; the
dashed lines are the terminators, the evening limb at +90 deg.  Prints the numbers behind
the figure.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import exoplot as xp  # noqa: E402

J = "aas"
RUNS = [("250 K, inhibition on, 80 levels", "T250_Z100_b1on_L80"),
        ("265 K, inhibition on, 80 levels", "T265_Z100_b1on_L80"),
        ("265 K, inhibition off, 80 levels", "T265_Z100_b1off_L80"),
        ("265 K, inhibition on, 160 levels", "T265_Z100_b3on_L160")]
DT = 2.0  # K, half-range of the temperature anomaly colour scale
AMAX = 0.8  # top of the drying-fraction colour scale


def area_mean(field, lat, mask=None):
    w = np.cos(np.deg2rad(lat))[:, None] * np.ones_like(field)
    if mask is not None:
        w = w * mask
    return float((field * w).sum() / w.sum())


def main(src: Path, out: Path):
    xp.use_style(fontsize=10.5)
    w = xp.figsize(J, "double")[0]
    fig = plt.figure(figsize=(w, 1.02 * w + 0.55))
    gs = fig.add_gridspec(len(RUNS) + 2, 2, height_ratios=[1] * len(RUNS) + [0.2, 0.07],
                          hspace=0.3, wspace=0.17, left=0.085, right=0.975, top=0.968, bottom=0.07)
    tags = iter("abcdefgh")
    print(f"{'run':36s} {'T_trap':>7s} {'sd':>5s} {'drying':>6s} {'day':>5s} {'east':>5s} {'west':>5s}")
    for i, (name, run) in enumerate(RUNS):
        z = np.load(src / f"{run}.npz")
        lon, lat = z["lon"] - float(z["lon0"]), z["lat"]
        tt, act = z["t_trap"], z["active"]
        tmean = area_mean(tt, lat)
        day = (np.abs(lon) < 90)[None, :] * np.ones_like(act)
        east = ((np.abs(lon - 90) <= 10)[None, :] * np.ones_like(act))
        west = ((np.abs(lon + 90) <= 10)[None, :] * np.ones_like(act))
        a_tot = area_mean(act, lat)
        share_day = area_mean(act * day, lat) / a_tot if a_tot > 0 else np.nan
        print(f"{name:36s} {tmean:7.1f} {np.sqrt(area_mean((tt - tmean) ** 2, lat)):5.2f} {a_tot:6.2f} "
              f"{share_day:5.2f} {area_mean(act, lat, east):5.2f} {area_mean(act, lat, west):5.2f}")
        for j, (field, cmap, vmin, vmax, line) in enumerate(
                ((tt - tmean, "RdBu_r", -DT, DT, "0.3"), (act, "Blues", 0.0, AMAX, "0.3"))):
            ax = fig.add_subplot(gs[i, j])
            pm = xp.plot_map(ax, lon, lat, field, cmap=cmap, vmin=vmin, vmax=vmax,
                             terminators=False, substellar=False, journal=J)
            for x in (-90, 90):
                ax.axvline(x, color=line, ls="--", lw=0.8)
            ax.plot(0, 0, "+", color="k", ms=7, mew=1.1)
            ax.set_xticks([-180, -90, 0, 90, 180])
            ax.set_xticks([-135, -45, 45, 135], minor=True)
            ax.set_yticks([-45, 45], minor=True)
            ax.set_xlabel("Longitude (\u00b0)")
            ax.set_ylabel("Latitude (\u00b0)")
            if i < len(RUNS) - 1:
                ax.set_xlabel("")
                ax.tick_params(labelbottom=False)
            if j == 1:
                ax.set_ylabel("")
                ax.tick_params(labelleft=False)
            ax.set_title(f"$\\bf{{{next(tags)}}}$   {name}", loc="left", fontsize=10, pad=3)
            if i == len(RUNS) - 1:
                cax = fig.add_subplot(gs[-1, j])
                cb = fig.colorbar(pm, cax=cax, orientation="horizontal")
                cb.ax.tick_params(direction="in", which="both", width=0.5)
                cb.outline.set_linewidth(0.6)
                cb.set_label("Cold-trap temperature minus global mean (K)" if j == 0
                             else "Fraction of outputs drying the air")
    paths = xp.finalize(fig, out / "coldtrap_maps")
    print("wrote", *paths)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
