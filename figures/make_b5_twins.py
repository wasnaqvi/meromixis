"""Stage B on/off twins at matched model time, all five pairs, AAS style.

    python figures/make_b5_twins.py <summary_dir> <out_dir>

<summary_dir> holds <run_id>.npz and <run_id>.manifest.json from
scripts/pcm/checks/stageB_check.py.  Each pair is cut to the shorter run, so on and
off are compared at the same day.  Writes PDF + PNG + SVG for

* b5_twins:    on - off temperature and on/off water against pressure at the matched
               end (mean of the last 1000 d), and on - off T at 10 bar against time;
* b5_t250_nh3: T_eq 250 K, lid and mixed start: tracer-budget K at 0.9 bar, the NH3
               photolysis front (eta 0.3) on the run's own K(p) over a sliding 5000-d
               window, and the end NH3 profiles.  The front, not NH3 at a fixed level:
               near the front a fixed level flips by 1e4 between outputs.  A front at
               ~0.3 bar means NH3 is gone above the layer; the grey band in (c) is the
               1-10 mbar range transmission probes.  Prints the numbers behind both figures.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "src"))
import exoplot as xp  # noqa: E402
from make_b1_figures import C_250, C_OFF, C_ON, J, LEG, at, budget_k, load, p_axis  # noqa: E402
from make_b4_nh3 import k_profile, nh3, params  # noqa: E402
from meromixis.column import solve_column  # noqa: E402

C_L160 = "#762a83"
YR = 365.25
TAIL = 1000.0  # days averaged at the matched end
# label, T_eq, start, on run, off run, colour, line style
PAIRS = [("265 K, lid", 265, "lid", "T265_Z100_b1on_L80", "T265_Z100_b1off_L80", C_ON, "-"),
         ("265 K, mixed", 265, "mix", "T265_Z100_b2mixon_L80", "T265_Z100_b2mixoff_L80", C_ON, "--"),
         ("265 K, lid, 160 levels", 265, "lid", "T265_Z100_b3on_L160", "T265_Z100_b3off_L160", C_L160, "-"),
         ("250 K, lid", 250, "lid", "T250_Z100_b1on_L80", "T250_Z100_b1off_L80", C_250, "-"),
         ("250 K, mixed", 250, "mix", "T250_Z100_b2mixon_L80", "T250_Z100_b2mixoff_L80", C_250, "--")]


def cut(z, tend):
    """The run up to day tend."""
    n = int(np.searchsorted(z["time"], tend + 1e-6))
    return {k: (v[:n] if isinstance(v, np.ndarray) and v.ndim and len(v) == len(z["time"]) else v)
            for k, v in z.items()}


def end_profile(z, name):
    return z[name][z["time"] >= z["time"][-1] - TAIL].mean(0)


def running(t, v, span=750.0):
    """Running mean over `span` days, for runs with different output cadence."""
    return np.array([np.nanmean(v[abs(t - x) <= span / 2]) for x in t])


def log_pressure_axis(ax, ticks, fmt=lambda v, _: f"{v:g}"):
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_major_formatter(FuncFormatter(fmt))
    ax.yaxis.set_minor_formatter(NullFormatter())


def load_pairs(src):
    out = []
    for lab, teq, start, on, off, c, ls in PAIRS:
        if not ((src / f"{on}.npz").exists() and (src / f"{off}.npz").exists()):
            continue
        zon, zoff = load(src, on), load(src, off)
        tend = min(zon["time"][-1], zoff["time"][-1])
        out.append((lab, teq, start, cut(zon, tend), cut(zoff, tend), c, ls, tend))
    return out


def fig_twins(pairs, out):
    fig, axs = plt.subplots(1, 3, figsize=xp.figsize(J, "double", 0.45), gridspec_kw=dict(wspace=0.32))
    print(f"\n{'pair':24s} {'day':>6s}  on-off T (K) at 10/2/1/0.5/0.1/0.01 bar   on/off q at 0.5/0.03 bar")
    for lab, teq, start, zon, zoff, c, ls, tend in pairs:
        p = zon["plev"] / 1e5
        dT = end_profile(zon, "T") - end_profile(zoff, "T")
        rq = end_profile(zon, "q") / end_profile(zoff, "q")
        axs[0].plot(dT, p, color=c, ls=ls, lw=1.3)
        axs[1].plot(rq, p, color=c, ls=ls, lw=1.3)
        t = zon["time"]
        deep = running(t, at(zon, "T", 1e6)) - np.interp(t, zoff["time"], running(zoff["time"], at(zoff, "T", 1e6)))
        axs[2].plot(t / YR, deep, color=c, ls=ls, lw=1.2)
        pick = lambda v, pb: v[np.argmin(abs(p - pb))]  # noqa: E731
        print(f"{lab:24s} {tend:6.0f}  " + " ".join(f"{pick(dT, pb):+6.1f}" for pb in (10, 2, 1, 0.5, 0.1, 0.01))
              + f"      {pick(rq, 0.5):.2f} {pick(rq, 0.03):.3f}")
    ax = axs[0]
    ax.axvline(0, color="0.5", lw=0.7, ls=":")
    ax.set_xlabel(xp.label(r"$T_{\rm on}-T_{\rm off}$", "K", J))
    p_axis(ax, lim=(30.0, 1e-3))
    ax = axs[1]
    ax.axvline(1, color="0.5", lw=0.7, ls=":")
    ax.set_xlim(0.55, 1.25)
    ax.set_xlabel(r"H$_2$O vapour, on / off")
    p_axis(ax, lim=(30.0, 1e-3), label=False)
    ax.tick_params(axis="y", labelleft=False)
    ax = axs[2]
    ax.axhline(0, color="0.5", lw=0.7, ls=":")
    ax.set_xlim(0, max(pr[7] for pr in pairs) / YR)
    ax.set_xlabel(xp.label("Time", "yr", J))
    ax.set_ylabel(xp.label(r"$T_{\rm on}-T_{\rm off}$ at 10 bar", "K", J))
    handles = [Line2D([], [], color=c, ls=ls, lw=1.3, label=lab) for lab, _, _, _, _, c, ls in PAIRS]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.88), ncol=5,
               **{**LEG, "fontsize": 9.0, "handlelength": 1.6, "columnspacing": 1.0})
    for ax, tag in zip(axs, "abc"):
        xp.panel_label(ax, tag, style="nature", loc="lower left" if tag != "c" else "upper left")
    return xp.finalize(fig, str(out / "b5_twins"))


def front_history(z, col, step=500.0, window=5000.0, eta=0.3):
    """Photolysis front (Pa) from the run's K(p) over the `window` days before each time."""
    tm, x = [], []
    for tend in np.arange(max(2 * step, 2000.0), z["time"][-1] + 1.0, step):
        zc = cut(z, tend)
        pa, kp = k_profile(zc, window=min(window, 0.5 * tend))
        tm.append(tend)
        x.append(nh3(col, pa, kp, eta).p_front)
    return np.array(tm), np.array(x)


def fig_t250_nh3(pairs, out):
    sel = [pr for pr in pairs if pr[1] == 250]
    if not sel:
        return ()
    p250 = params(250)
    cols = {"lid": solve_column(p250, inhibition=True), "mix": solve_column(p250, inhibition=False)}
    fig, axs = plt.subplots(1, 3, figsize=xp.figsize(J, "double", 0.45), gridspec_kw=dict(wspace=0.5))
    print(f"\n{'T250 run':24s} {'K(0.9 bar) end':>14s}  front (mbar, eta 0.3) every 2000 d")
    for lab, teq, start, zon, zoff, _, ls, tend in sel:
        col = cols[start]
        for z, c, name in ((zon, C_ON, "on"), (zoff, C_OFF, "off")):
            w = max(6, int(round(750 / np.median(np.diff(z["time"])))))
            tm, k = budget_k(z, 0.9e5, width=w)
            axs[0].plot(tm / YR, np.where(k > 0, k, np.nan), color=c, ls=ls, lw=1.2)
            th, xh = front_history(z, col)
            axs[1].plot(th / YR, xh / 1e5, color=c, ls=ls, lw=1.2, marker="o", ms=2.2)
            pa, kp = k_profile(z, window=min(5000.0, 0.5 * tend))
            s = nh3(col, pa, kp, 0.3)
            axs[2].plot(np.maximum(s.f, 1e-14), s.p / 1e5, color=c, ls=ls, lw=1.3)
            kend = np.nanmedian(k[tm >= tm[-1] - TAIL])
            print(f"{start + ' ' + name:24s} {kend:14.3f}  " + " ".join(f"{v / 100:5.1f}" for v in xh[::4]))
    ax = axs[0]
    ax.axhline(float(sel[0][3]["k_crit"]), color="0.3", lw=0.9, ls=":")
    ax.set_yscale("log")
    ax.set_ylim(0.01, 5)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylabel(xp.label(r"$K_{\rm layer}$ at 0.9 bar", r"m$^2$ s$^{-1}$", J))
    ax.set_xlabel(xp.label("Time", "yr", J))
    ax = axs[1]
    p_axis(ax, lim=(0.5, 1e-3), label=False)
    ax.set_ylabel(xp.label(r"NH$_3$ photolysis front", "bar", J))
    ax.set_xlabel(xp.label("Time", "yr", J))
    ax = axs[2]
    ax.set_xscale("log")
    ax.set_xlim(1e-12, 1e-2)
    ax.set_xlabel(r"NH$_3$ mole fraction")
    p_axis(ax, lim=(100.0, 1e-3), label=False)
    ax.set_ylabel(xp.label("Pressure", "bar", J))
    ax.yaxis.set_label_position("right")
    ax.tick_params(axis="y", labelleft=False, labelright=True)
    ax.axhspan(1e-3, 1e-2, color="0.92", zorder=0, lw=0)
    handles = [Line2D([], [], color=C_ON, lw=1.3, label="inhibition on"),
               Line2D([], [], color=C_OFF, lw=1.3, label="inhibition off"),
               Line2D([], [], color="k", lw=1.3, label="lid start"),
               Line2D([], [], color="k", ls="--", lw=1.3, label="mixed start"),
               Line2D([], [], color="0.3", ls=":", lw=0.9, label=r"$k_{\rm crit}$")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.88), ncol=5, **LEG)
    for ax, tag in zip(axs, "abc"):
        xp.panel_label(ax, tag, style="nature", loc="lower left" if tag == "c" else "upper left")
    return xp.finalize(fig, str(out / "b5_t250_nh3"))


if __name__ == "__main__":
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    xp.use_style(fontsize=10.5)
    pairs = load_pairs(src)
    for f in (fig_twins(pairs, out), fig_t250_nh3(pairs, out)):
        print(*f)
