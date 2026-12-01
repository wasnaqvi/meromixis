"""Stage B1 figures: 3-D grey PCM columns with moist-convection inhibition on vs off, AAS style.

    python figures/make_b1_figures.py <summary_dir> <out_dir>

<summary_dir> holds, per run, <run_id>.npz written by scripts/pcm/checks/stageB_check.py
(global means on pressure levels against time) and <run_id>.manifest.json.  Runs:
T265_Z100_b1on_L80, T265_Z100_b1off_L80 (control, same start column) and
T250_Z100_b1on_L80.  Writes PDF + PNG + SVG for

* b1_columns:     T, on - off, water and the passive tracer against pressure;
* b1_timeseries:  T at 1 and 0.5 bar, layer top, cold-trap water and the
                  tracer-budget K_layer against time.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import exoplot as xp  # noqa: E402

J = "aas"
R_GAS = 8.314462618
C_ON, C_OFF, C_250, C_START = "#b2182b", "#2166ac", "#e08214", "0.45"
RUNS = {"on": "T265_Z100_b1on_L80", "off": "T265_Z100_b1off_L80", "on250": "T250_Z100_b1on_L80"}
LEG = dict(fontsize=9.5, frameon=False, handlelength=1.8, borderaxespad=0.4)
P_TICKS = (1e-3, 1e-2, 1e-1, 1, 10)


def load(d: Path, run: str) -> dict:
    z = dict(np.load(d / f"{run}.npz"))
    t = z["time"].astype(float).copy()  # each segment's diagfi restarts its day count
    for i in range(1, len(t)):
        if t[i] <= t[i - 1]:
            t[i:] += t[i - 1] - t[i] + (t[1] - t[0])
    z["time"] = t
    z["man"] = json.loads((d / f"{run}.manifest.json").read_text())["derived"]
    return z


def at(z, name, p):
    """Time series of a global-mean profile at the level nearest p (Pa)."""
    return z[name][:, np.argmin(abs(z["plev"] - p))]


def budget_k(z, p, width=15):
    """Passive-tracer budget K at level p: upward flux / gradient, over sliding windows of `width` outputs."""
    g, mu = z["man"]["gravity"], z["man"]["mugaz_ref"] * 1e-3
    t, pa, qa, Ta = z["time"], z["plev"][::-1], z["tracer"][:, ::-1], z["T"][:, ::-1]
    j = np.argmin(abs(pa - p))
    above = np.trapezoid(qa[:, :j + 1], pa[:j + 1], axis=1) / g
    dq = np.gradient(qa, np.log(pa), axis=1)[:, j]
    tm, k = [], []
    for a in range(0, len(t) - width, width // 3):
        b = a + width
        flux = (above[b] - above[a]) / ((t[b] - t[a]) * 86400.0)
        gr, H = 0.5 * (dq[a] + dq[b]), R_GAS * 0.5 * (Ta[a, j] + Ta[b, j]) / (mu * g)
        tm.append(0.5 * (t[a] + t[b]))
        k.append(flux * g * H**2 / (pa[j] * gr) if gr > 1e-12 else np.nan)
    return np.array(tm), np.array(k)


def p_axis(ax, lim=(30.0, 1e-3), label=True):
    ax.set_yscale("log")
    ax.set_ylim(*lim)
    ax.yaxis.set_major_locator(FixedLocator(P_TICKS))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    if label:
        ax.set_ylabel(xp.label("Pressure", "bar", J))


def layer_band(ax, z, color, i=-1, n=8):
    """Shade the inhibited layer (union mask), median over the last n outputs."""
    base, top = np.nanmedian(z["p_base"][i - n + 1:][:n]) / 1e5, np.nanmedian(z["p_top"][i - n + 1:][:n]) / 1e5
    ax.axhspan(top, base, color=color, alpha=0.12, lw=0)


def fig_columns(z, out):
    on, off = z["on"], z["off"]
    p = on["plev"] / 1e5
    i_end = -1
    fig, axs = plt.subplots(1, 4, figsize=xp.figsize(J, "double", 0.52), sharey=True,
                            gridspec_kw=dict(wspace=0.08))
    # (a) temperature
    ax = axs[0]
    layer_band(ax, on, C_ON); layer_band(ax, off, C_OFF)
    ax.plot(on["T"][0], p, color=C_START, ls="--", lw=1.0)
    ax.plot(off["T"][i_end], p, color=C_OFF, lw=1.3)
    ax.plot(on["T"][i_end], p, color=C_ON, lw=1.3)
    ax.set_xlabel(xp.label("Temperature", "K", J))
    ax.set_xlim(200, 560)
    p_axis(ax)
    # (b) on - off, growing with time
    ax = axs[1]
    t = on["time"]
    end = int(round(t[-1] / 750.0)) * 750
    days = tuple(int(d) for d in np.linspace(end / 4, end, 4))
    shades = plt.cm.Reds(np.linspace(0.35, 1.0, len(days)))
    for dday, c in zip(days, shades):
        k = np.argmin(abs(t - dday))
        sl = slice(max(k - 2, 0), k + 1)  # three outputs (75 d) against weather
        ax.plot(on["T"][sl].mean(0) - off["T"][sl].mean(0), p, color=c, lw=1.2, label=f"{dday} d")
    ax.axvline(0, color="0.5", lw=0.7, ls=":")
    layer_band(ax, on, C_ON)
    ax.set_xlabel(xp.label(r"$T_{\rm on}-T_{\rm off}$", "K", J))
    ax.set_xlim(-4, 20)
    ax.legend(loc="upper right", **{**LEG, "handlelength": 1.0, "handletextpad": 0.4})
    # (c) water vapour
    ax = axs[2]
    layer_band(ax, on, C_ON); layer_band(ax, off, C_OFF)
    ax.plot(on["q"][0], p, color=C_START, ls="--", lw=1.0)
    ax.plot(off["q"][i_end], p, color=C_OFF, lw=1.3)
    ax.plot(on["q"][i_end], p, color=C_ON, lw=1.3)
    ax.set_xscale("log")
    ax.set_xlim(5e-3, 0.7)
    ax.set_xlabel(xp.label(r"H$_2$O vapour", "kg kg$^{-1}$", J))
    # (d) passive tracer, 1 below the layer base at the start
    ax = axs[3]
    layer_band(ax, on, C_ON); layer_band(ax, off, C_OFF)
    ax.plot(np.clip(on["tracer"][0], 1e-12, None), p, color=C_START, ls="--", lw=1.0)
    ax.plot(off["tracer"][i_end], p, color=C_OFF, lw=1.3)
    ax.plot(on["tracer"][i_end], p, color=C_ON, lw=1.3)
    ax.set_xscale("log")
    ax.set_xlim(3e-7, 3)
    ax.xaxis.set_major_locator(FixedLocator((1e-6, 1e-4, 1e-2, 1)))
    ax.set_xlabel("Passive tracer")
    handles = [Line2D([], [], color=C_START, ls="--", lw=1.0, label=f"day {t[0]:.0f}"),
               Line2D([], [], color=C_ON, lw=1.3, label=f"inhibition on, day {end}"),
               Line2D([], [], color=C_OFF, lw=1.3, label=f"inhibition off, day {end}")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.875), ncol=3, **LEG)
    for ax, tag in zip(axs, "abcd"):
        xp.panel_label(ax, tag, style="nature", loc="lower left")
    return xp.finalize(fig, str(out / "b1_columns"))


def fig_timeseries(z, out):
    fig, axs = plt.subplots(2, 2, figsize=xp.figsize(J, "double", 0.62), sharex=True,
                            gridspec_kw=dict(hspace=0.06, wspace=0.28))
    yr = 365.25
    runs = (("on", C_ON, r"$T_{\rm eq}$ 265 K, on"), ("off", C_OFF, r"$T_{\rm eq}$ 265 K, off"),
            ("on250", C_250, r"$T_{\rm eq}$ 250 K, on"))
    # (a) T at 1 bar, relative to day 25
    ax = axs[0, 0]
    for key, c, lab in runs:
        r = z[key]
        T = at(r, "T", 1e5)
        ax.plot(r["time"] / yr, T - T[0], color=c, lw=1.2, label=lab)
    ax.axhline(0, color="0.5", lw=0.7, ls=":")
    ax.set_ylim(-1.5, 9)
    ax.set_ylabel(xp.label(r"$\Delta T$ at 1 bar", "K", J))
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(0.5, 0.875), ncol=3, **LEG)
    # (b) layer base and top
    ax = axs[0, 1]
    for key, c, _ in runs:
        r = z[key]
        k = 5
        sm = lambda v: np.exp(np.convolve(np.log(v), np.ones(k) / k, mode="same"))  # noqa: E731
        tt = r["time"][k // 2:-(k // 2)] / yr
        ax.plot(tt, sm(r["p_top"] / 1e5)[k // 2:-(k // 2)], color=c, lw=1.2)
        ax.plot(tt, sm(r["p_base"] / 1e5)[k // 2:-(k // 2)], color=c, lw=1.2, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(2.5, 0.12)
    ax.yaxis.set_major_locator(FixedLocator((0.2, 0.3, 0.5, 1, 2)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel(xp.label("Inhibited layer", "bar", J))
    ax.legend(handles=[Line2D([], [], color="k", lw=1.2, label="top"),
                       Line2D([], [], color="k", ls="--", lw=1.2, label="base")], loc="upper right", ncol=2, **LEG)
    # (c) cold-trap water at 0.03 bar
    ax = axs[1, 0]
    for key, c, _ in runs:
        r = z[key]
        ax.plot(r["time"] / yr, at(r, "q", 3e3), color=c, lw=1.2)
    ax.set_yscale("log")
    ax.set_ylim(1e-2, 2e-1)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylabel(xp.label(r"H$_2$O at 0.03 bar", "kg kg$^{-1}$", J))
    ax.set_xlabel(xp.label("Time", "yr", J))
    # (d) budget K in the layer against k_crit
    ax = axs[1, 1]
    for key, c, _ in runs:
        r = z[key]
        pk = 0.9e5 if key != "on250" else 1.3e5
        tm, k = budget_k(r, pk)
        ax.plot(tm / yr, k, color=c, lw=1.2)
        if key != "off":
            ax.axhline(float(r["k_crit"]), color=c if key == "on250" else "0.3", lw=0.9, ls=":")
    ax.set_yscale("log")
    ax.set_ylim(0.05, 8)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylabel(xp.label(r"$K_{\rm layer}$", r"m$^2$ s$^{-1}$", J))
    ax.set_xlabel(xp.label("Time", "yr", J))
    ax.legend(handles=[Line2D([], [], color="k", lw=1.2, label="tracer budget"),
                       Line2D([], [], color="k", ls=":", lw=0.9, label=r"$k_{\rm crit}$")],
              loc="lower left", ncol=2, **LEG)
    for ax, tag, loc in zip(axs.flat, "abcd", ("upper left", "upper left", "upper left", "upper left")):
        xp.panel_label(ax, tag, style="nature", loc=loc)
    ax.set_xlim(0, z["on"]["time"][-1] / yr)
    return xp.finalize(fig, str(out / "b1_timeseries"))


if __name__ == "__main__":
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    xp.use_style(fontsize=10.5)
    z = {k: load(src, v) for k, v in RUNS.items()}
    for f in (fig_columns(z, out), fig_timeseries(z, out)):
        print(*f)
