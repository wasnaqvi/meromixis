"""Figures for gates G1 (rcm1d twins) and G2/G3 (64x48x40 grey GCM), AAS style.

    python figures/make_g1g3_figures.py <runs_dir> <out_dir>

<runs_dir> holds the copied run directories (T265_Z100_g1inh_1d, ..._g3lid, ...),
each with its diagfi.nc and the initial profiles the generator wrote
("profile"/"profile.in", "profile_H2O_vap").  Writes PDF + PNG + SVG per figure.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import exoplot as xp  # noqa: E402

from meromixis import diagnostics3d as d3  # noqa: E402
from meromixis.composition import Composition, q_to_x  # noqa: E402
from meromixis.inhibition import q_crit  # noqa: E402
from meromixis.pcm.io import open_run  # noqa: E402
from meromixis.thermo import Saturation  # noqa: E402

J = "aas"
G, Z, INTHEAT = 12.4133, 100.0, 0.3544
VM = {"q_vap": "H2O_vap", "q_ice": "H2O_ice"}
C_ON, C_OFF, C_DRY = "#b2182b", "#2166ac", "0.45"
H2O = xp.MOLECULE_COLORS.get("H2O", "#1f78b4")
COMP, SAT = Composition(Z), Saturation()
LEG = dict(fontsize=6.5, frameon=False, handlelength=1.8, borderaxespad=0.4)
TITLE = dict(fontsize=7.5, pad=4)
P_TICKS = (1e-3, 1e-2, 1e-1, 1, 10)


def _plain(v, _pos=None):
    return f"{v:g}"


def _initial(run: Path, nlev: int) -> tuple[np.ndarray, np.ndarray | None]:
    """Initial T and q per layer, from the generator's input files (surface value dropped)."""
    tfile = run / "profile" if (run / "profile").exists() else run / "profile.in"
    t0 = np.loadtxt(tfile)[1:nlev + 1]
    qf = run / "profile_H2O_vap"
    q0 = np.loadtxt(qf)[1:nlev + 1] if qf.exists() else None
    return t0, q0


def _pressure_axis(ax, label=True, lo=2e-4, hi=80.0):
    """Log pressure increasing downward, ticks as plain numbers (0.001 ... 10 bar)."""
    ax.set_yscale("log")
    ax.set_ylim(hi, lo)
    ax.yaxis.set_major_locator(FixedLocator(P_TICKS))
    ax.yaxis.set_major_formatter(FuncFormatter(_plain))
    ax.yaxis.set_minor_formatter(NullFormatter())
    if label:
        ax.set_ylabel(xp.label("Pressure", "bar", J))


def _colorbar(fig, m, ax, label, ticks=None):
    cb = fig.colorbar(m, cax=ax.inset_axes([1.03, 0.0, 0.045, 1.0]), ticks=ticks)
    cb.ax.tick_params(direction="in", labelsize=6.5, which="both")
    cb.outline.set_linewidth(0.6)
    cb.set_label(label, fontsize=7)
    return cb


# ---- G1 --------------------------------------------------------------------------------------

def _g1(runs: Path):
    d = {}
    for r in ("inh", "noinh"):
        run = runs / f"T265_Z100_g1{r}_1d"
        ds = open_run(run / "diagfi.nc", G, Z, varmap=VM).isel(lat=0, lon=0)
        fin = ds.isel(time=-1)
        p = fin["p"].values
        t0, q0 = _initial(run, p.size)
        d[r] = dict(ds=ds, day=float(fin["time"]), p=p / 1e5, T=fin["T"].values, T0=t0,
                    x=q_to_x(fin["q_vap"].values, COMP.mu_dry), x0=q_to_x(q0, COMP.mu_dry),
                    ratio=fin["q_vap"].values / np.asarray(q_crit(fin["T"].values, COMP, SAT)))
    return d


def fig_g1_profiles(runs: Path, out: Path):
    d = _g1(runs)
    on, off = d["inh"], d["noinh"]
    fig, ax = plt.subplots(1, 4, figsize=xp.figsize(J, "double", 0.46), sharey=True,
                           gridspec_kw=dict(wspace=0.1))

    # on drawn thick underneath, off thin on top: the two coincide almost everywhere
    for v, c, lw in ((on, C_ON, 1.8), (off, C_OFF, 0.9)):
        ax[0].plot(v["T"], v["p"], color=c, lw=lw)
        ax[0].plot(v["T0"], v["p"], color=c, lw=lw * 0.6, ls="--")
        ax[1].plot(v["x"], v["p"], color=c, lw=lw)
        ax[3].plot(v["ratio"], v["p"], color=c, lw=lw)
    xs = np.minimum(np.asarray(SAT.psat(on["T"])) / (on["p"] * 1e5), 1.0)
    ax[1].plot(xs, on["p"], color="k", lw=0.8, ls=":")
    ax[2].plot(on["T"] - off["T"], on["p"], color="k", lw=1.2)
    ax[2].plot(on["T0"] - off["T0"], on["p"], color="k", lw=0.8, ls="--")
    for a, x0 in ((ax[2], 0.0), (ax[3], 1.0)):
        a.axvline(x0, color="0.6", lw=0.6, ls="-", zorder=0)

    _pressure_axis(ax[0])
    ax[0].set_xlabel(xp.label("Temperature", "K", J))
    ax[0].set_title("Temperature", **TITLE)
    ax[1].set_xscale("log")
    ax[1].set_xlim(6e-3, 0.2)
    ax[1].xaxis.set_major_formatter(FuncFormatter(_plain))
    ax[1].set_xlabel("H$_2$O mole fraction")
    ax[1].set_title("Water vapour", **TITLE)
    ax[2].set_xlabel(xp.label(r"$\Delta T$ (on $-$ off)", "K", J))
    ax[2].set_title("Effect of inhibition", **TITLE)
    ax[3].set_xlim(0.5, 3.6)
    ax[3].set_xlabel(r"$q_{\rm H_2O}\,/\,q_{\rm cri}$")
    ax[3].set_title("Inhibition criterion", **TITLE)

    day = f"day {on['day']:,.0f}".replace(",", " ")
    ax[0].legend([Line2D([], [], color=C_ON, lw=1.8), Line2D([], [], color=C_OFF, lw=0.9),
                  Line2D([], [], color="0.3", lw=0.8, ls="--")],
                 ["inhibition on", "inhibition off", "initial"], loc="upper right",
                 bbox_to_anchor=(1.0, 0.9), **LEG)
    ax[1].legend([Line2D([], [], color="k", lw=0.8, ls=":")], ["saturation"],
                 loc="upper right", bbox_to_anchor=(1.0, 0.9), **LEG)
    ax[2].legend([Line2D([], [], color="k", lw=1.2), Line2D([], [], color="k", lw=0.8, ls="--")],
                 [day, "initial"], loc="center right", **LEG)
    for a, t in zip(ax, "abcd"):
        xp.panel_label(a, t, loc="upper right")
    fig.suptitle(r"G1: rcm1d column twins, $T_{\rm eq}$ = 265 K, 100$\times$ solar, " + day,
                 fontsize=8, y=1.0)
    return xp.finalize(fig, str(out / "g1_profiles"))


def fig_g1_spinup(runs: Path, out: Path):
    d = _g1(runs)
    fig, ax = plt.subplots(2, 1, figsize=xp.figsize(J, "single", 1.05), sharex=True,
                           gridspec_kw=dict(hspace=0.0))
    for r, c, lw in (("inh", C_ON, 1.8), ("noinh", C_OFF, 0.9)):
        ds = d[r]["ds"]
        t = ds["time"].values / 1e3
        ax[0].plot(t, ds["asr"].values + INTHEAT - ds["olr"].values, color=c, lw=lw)
        p = ds["p"].isel(time=-1).values
        for pb, ls in ((69.0, "-"), (1.0, "--")):
            k = int(np.argmin(abs(p / 1e5 - pb)))
            ax[1].plot(t, ds["T"].isel(lev=k).values, color=c, lw=lw, ls=ls)
    ax[0].axhline(0, color="0.6", lw=0.6, zorder=0)
    ax[0].set_ylabel(xp.label("Net flux at top", r"W m$^{-2}$", J))
    ax[0].set_title("G1 spin-up", **TITLE)
    ax[1].set_ylabel(xp.label("Temperature", "K", J))
    ax[1].set_xlabel(xp.label("Time", r"$10^3$ days", J))
    ax[1].set_ylim(290, 450)
    ax[1].set_yticks([300, 350, 400])
    ax[0].legend([Line2D([], [], color=C_ON, lw=1.8), Line2D([], [], color=C_OFF, lw=0.9)],
                 ["inhibition on", "inhibition off"], loc="center right", **LEG)
    p = d["inh"]["p"]
    names = [f"{p[int(np.argmin(abs(p - pb)))]:.2g} bar" for pb in (69.0, 1.0)]
    ax[1].legend([Line2D([], [], color="k", lw=1.0), Line2D([], [], color="k", lw=1.0, ls="--")],
                 names, loc="center right", **LEG)
    for a, t in zip(ax, "ab"):
        xp.panel_label(a, t, loc="upper right")
    return xp.finalize(fig, str(out / "g1_spinup"))


# ---- G2 / G3 ---------------------------------------------------------------------------------

def _gcm(runs: Path, tag: str):
    vm = VM if tag != "g2dry" else {"q_vap": "temperature"}  # dry: no vapour; never read as such
    return open_run(runs / f"T265_Z100_{tag}" / "diagfi.nc", G, Z, varmap=vm).isel(time=-1)


def _global_mean(ds, name):
    w = d3.area_weights(ds)
    return (ds[name].mean("lon") * w).sum("lat")


def _nice(v, step):
    return step * np.ceil(v / step)


def fig_g3(runs: Path, out: Path):
    lid, noi, dry = _gcm(runs, "g3lid"), _gcm(runs, "g3noinh"), _gcm(runs, "g2dry")
    day = float(lid["time"])
    fig, axs = plt.subplots(2, 2, figsize=xp.figsize(J, "double", 0.7),
                            gridspec_kw=dict(wspace=0.5, hspace=0.42))
    (a, b), (c, e) = axs
    lat = lid["lat"].values
    pz = lid["p"].mean("lon").mean("lat").values / 1e5

    # (a) global-mean T-P
    for ds, col, lw in ((lid, C_ON, 1.8), (noi, C_OFF, 0.9), (dry, C_DRY, 0.9)):
        a.plot(_global_mean(ds, "T"), _global_mean(ds, "p") / 1e5, color=col, lw=lw,
               ls="-" if ds is not dry else (0, (4, 1.5)))
    t0, _ = _initial(runs / "T265_Z100_g3lid", pz.size)
    a.plot(t0, pz, color="k", lw=0.7, ls=":")
    _pressure_axis(a)
    a.set_xlabel(xp.label("Temperature", "K", J))
    a.set_title("Global-mean temperature", **TITLE)
    fig.subplots_adjust(top=0.9)
    a.legend([Line2D([], [], color=C_ON, lw=1.8), Line2D([], [], color=C_OFF, lw=0.9),
              Line2D([], [], color=C_DRY, lw=0.9, ls=(0, (4, 1.5))), Line2D([], [], color="k", lw=0.7, ls=":")],
             ["G3, inhibition on", "G3, inhibition off", "G2, dry", "initial"], loc="center right", **LEG)

    def latp(ax, z, cmap, levels, norm=None, extend="neither"):
        m = ax.contourf(lat, pz, z, levels=levels, cmap=cmap, norm=norm, extend=extend)
        _pressure_axis(ax, label=ax in (a, c))  # right column repeats the left one's axis
        ax.set_xlim(-90, 90)
        ax.set_xticks([-90, -45, 0, 45, 90])
        ax.set_xlabel("Latitude (°)")
        return m

    # (b) zonal-mean zonal wind, inhibition on
    u = lid["u"].mean("lon").values
    um = _nice(np.abs(u).max(), 10)
    m = latp(b, u, xp.CMAPS["diverging"], np.linspace(-um, um, 21), TwoSlopeNorm(0, -um, um))
    _colorbar(fig, m, b, xp.label("Zonal wind", r"m s$^{-1}$", J), ticks=np.arange(-um, um + 1, 20))
    b.set_title("Zonal-mean zonal wind (G3, on)", **TITLE)

    # (c) zonal-mean T difference. Colour range from the levels above the bottom one,
    # which carries the 8 K difference of the two initial columns.
    dT = (lid["T"] - noi["T"]).mean("lon").values
    dm = _nice(np.abs(dT[1:]).max(), 0.5)
    m = latp(c, dT, xp.CMAPS["diverging"], np.linspace(-dm, dm, 21), TwoSlopeNorm(0, -dm, dm), extend="both")
    _colorbar(fig, m, c, xp.label(r"$\Delta T$ (on $-$ off)", "K", J), ticks=np.linspace(-dm, dm, 5))
    c.set_title("Effect of inhibition on temperature", **TITLE)

    # (d) zonal-mean water, inhibition on
    lx = np.log10(d3.water_mole_fraction(lid).mean("lon").values)
    lo, hi = np.floor(lx.min() * 10) / 10, np.ceil(lx.max() * 10) / 10
    m = latp(e, lx, "Blues", np.linspace(lo, hi, 19))
    _colorbar(fig, m, e, r"$\log_{10}$ H$_2$O mole fraction", ticks=np.arange(lo, hi + 1e-9, 0.2))
    e.set_title("Zonal-mean water vapour (G3, on)", **TITLE)

    for ax, t in zip((a, b, c, e), "abcd"):
        xp.panel_label(ax, t, loc="upper right" if ax is a else "upper left")
    fig.suptitle(rf"G2/G3: 64$\times$48$\times$40 grey GCM, $T_{{\rm eq}}$ = 265 K, 100$\times$ solar, day {day:g}",
                 fontsize=8, y=0.975)
    return xp.finalize(fig, str(out / f"g3_day{day:g}"))


def main(argv):
    if len(argv) != 3:
        raise SystemExit(__doc__)
    runs, out = Path(argv[1]), Path(argv[2])
    out.mkdir(parents=True, exist_ok=True)
    xp.use_style()
    # Dash lengths in points, not scaled by line width, so a thick "on" and a thin "off"
    # dashed line drawn over each other keep the same pattern.
    plt.rcParams["lines.scale_dashes"] = False
    for f in (fig_g1_profiles, fig_g1_spinup, fig_g3):
        print(*f(runs, out))


if __name__ == "__main__":
    main(sys.argv)
