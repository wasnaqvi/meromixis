"""Stage B2/B3 figures: lid start vs mixed (convective) start, and vertical resolution, AAS style.

    python figures/make_b2_figures.py <summary_dir> <out_dir>

<summary_dir> holds <run_id>.npz from scripts/pcm/checks/stageB_check.py and
<run_id>.manifest.json for the B1 (lid start), B2 (mixed start) and B3 (L160) runs.
Writes PDF + PNG + SVG for

* b2_columns:    end-state T, the on - off and lid - mixed differences, and water;
* b2_timeseries: T at 1 bar, layer top, water at 0.03 bar and the tracer-budget K_layer
                 for both starts, inhibition on and off;
* b3_resolution: L80 against L160 (T265, inhibition on, lid start).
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

sys.path.insert(0, str(Path(__file__).resolve().parent))
import exoplot as xp  # noqa: E402
from make_b1_figures import C_250, C_OFF, C_ON, J, LEG, at, budget_k, load, p_axis  # noqa: E402

RUNS = {"lid_on": "T265_Z100_b1on_L80", "lid_off": "T265_Z100_b1off_L80",
        "mix_on": "T265_Z100_b2mixon_L80", "mix_off": "T265_Z100_b2mixoff_L80",
        "lid_on250": "T250_Z100_b1on_L80", "mix_on250": "T250_Z100_b2mixon_L80",
        "lid_on_L160": "T265_Z100_b3on_L160"}
# colour = inhibition and T_eq, line style = start column
STYLE = {"lid_on": (C_ON, "-"), "lid_off": (C_OFF, "-"), "mix_on": (C_ON, "--"), "mix_off": (C_OFF, "--"),
         "lid_on250": (C_250, "-"), "mix_on250": (C_250, "--")}
YR = 365.25


def tail(z, name, n=8):
    """Mean profile over the last n outputs, against weather."""
    return z[name][-n:].mean(0)


def smooth(v, k=5):
    """Running median over k outputs that tolerates NaN (no layer)."""
    v = np.asarray(v, float)
    pad = np.pad(v, k // 2, mode="edge")
    return np.array([np.nanmedian(pad[i:i + k]) if np.isfinite(pad[i:i + k]).any() else np.nan for i in range(len(v))])


def style_handles():
    return [Line2D([], [], color=C_ON, lw=1.3, label=r"$T_{\rm eq}$ 265 K, on"),
            Line2D([], [], color=C_OFF, lw=1.3, label=r"$T_{\rm eq}$ 265 K, off"),
            Line2D([], [], color=C_250, lw=1.3, label=r"$T_{\rm eq}$ 250 K, on"),
            Line2D([], [], color="k", lw=1.3, label="lid start"),
            Line2D([], [], color="k", lw=1.3, ls="--", label="mixed start")]


def fig_columns(z, out):
    p = z["lid_on"]["plev"] / 1e5
    fig, axs = plt.subplots(1, 3, figsize=xp.figsize(J, "double", 0.52), sharey=True, gridspec_kw=dict(wspace=0.08))
    ax = axs[0]
    for key in ("lid_on", "lid_off", "mix_on", "mix_off"):
        c, ls = STYLE[key]
        ax.plot(tail(z[key], "T"), p, color=c, ls=ls, lw=1.3)
    ax.set_xlabel(xp.label("Temperature", "K", J))
    ax.set_xlim(200, 560)
    p_axis(ax)
    ax = axs[1]
    pairs = ((("lid_on", "lid_off"), C_ON, "-", "on $-$ off, lid start"),
             (("mix_on", "mix_off"), C_ON, "--", "on $-$ off, mixed start"),
             (("lid_off", "mix_off"), "0.35", "-", "lid $-$ mixed, off"),
             (("lid_on", "mix_on"), "0.35", "--", "lid $-$ mixed, on"))
    for (a, b), c, ls, lab in pairs:
        ax.plot(tail(z[a], "T") - tail(z[b], "T"), p, color=c, ls=ls, lw=1.2, label=lab)
    ax.axvline(0, color="0.5", lw=0.7, ls=":")
    ax.set_xlabel(xp.label(r"$\Delta T$", "K", J))
    ax.legend(loc="upper right", **{**LEG, "fontsize": 9.0, "handlelength": 1.6})
    ax = axs[2]
    for key in ("lid_on", "lid_off", "mix_on", "mix_off"):
        c, ls = STYLE[key]
        ax.plot(tail(z[key], "q"), p, color=c, ls=ls, lw=1.3)
    ax.set_xscale("log")
    ax.set_xlim(0.04, 0.6)
    ax.xaxis.set_major_locator(FixedLocator((0.05, 0.1, 0.2, 0.5)))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(xp.label(r"H$_2$O vapour", "kg kg$^{-1}$", J))
    fig.legend(handles=style_handles()[:2] + style_handles()[3:], loc="lower center", bbox_to_anchor=(0.5, 0.875),
               ncol=4, **LEG)
    for ax, tag in zip(axs, "abc"):
        xp.panel_label(ax, tag, style="nature", loc="lower left")
    return xp.finalize(fig, str(out / "b2_columns"))


def fig_timeseries(z, out):
    fig, axs = plt.subplots(2, 2, figsize=xp.figsize(J, "double", 0.62), sharex=True,
                            gridspec_kw=dict(hspace=0.06, wspace=0.28))
    keys = [k for k in STYLE if k in z]
    ax = axs[0, 0]
    for key in keys:
        c, ls = STYLE[key]
        ax.plot(z[key]["time"] / YR, smooth(at(z[key], "T", 1e5)), color=c, ls=ls, lw=1.2)
    ax.set_ylabel(xp.label("T at 1 bar", "K", J))
    ax = axs[0, 1]
    for key in keys:
        c, ls = STYLE[key]
        ax.plot(z[key]["time"] / YR, smooth(z[key]["p_top"] / 1e5), color=c, ls=ls, lw=1.2)
    ax.set_yscale("log")
    ax.set_ylim(3, 0.15)
    ax.yaxis.set_major_locator(FixedLocator((0.2, 0.3, 0.5, 1, 2)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel(xp.label("Layer top", "bar", J))
    ax = axs[1, 0]
    for key in keys:
        c, ls = STYLE[key]
        ax.plot(z[key]["time"] / YR, smooth(at(z[key], "q", 3e3)), color=c, ls=ls, lw=1.2)
    ax.set_yscale("log")
    ax.set_ylim(1.2e-2, 1.3e-1)
    ax.yaxis.set_major_locator(FixedLocator((0.02, 0.05, 0.1)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel(xp.label(r"H$_2$O at 0.03 bar", "kg kg$^{-1}$", J))
    ax.set_xlabel(xp.label("Time", "yr", J))
    ax = axs[1, 1]
    for key in keys:
        c, ls = STYLE[key]
        tm, k = budget_k(z[key], 1.3e5 if "250" in key else 0.9e5, width=30)
        ax.plot(tm / YR, np.where(k > 0, k, np.nan), color=c, ls=ls, lw=1.2)
    for key, c in (("lid_on", "0.3"), ("lid_on250", C_250)):
        ax.axhline(float(z[key]["k_crit"]), color=c, lw=0.9, ls=":")
    ax.set_yscale("log")
    ax.set_ylim(0.05, 10)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylabel(xp.label(r"$K_{\rm layer}$", r"m$^2$ s$^{-1}$", J))
    ax.set_xlabel(xp.label("Time", "yr", J))
    fig.legend(handles=style_handles(), loc="lower center", bbox_to_anchor=(0.5, 0.875), ncol=5, **LEG)
    for ax, tag in zip(axs.flat, "abcd"):
        xp.panel_label(ax, tag, style="nature", loc="upper left")
    ax.set_xlim(0, max(z[k]["time"][-1] for k in keys) / YR)
    return xp.finalize(fig, str(out / "b2_timeseries"))


def fig_resolution(z, out):
    lo, hi = z["lid_on"], z["lid_on_L160"]
    tend = hi["time"][-1]
    n_lo = np.argmin(abs(lo["time"] - tend)) + 1
    lo_cut = {k: (v[:n_lo] if isinstance(v, np.ndarray) and v.ndim and len(v) == len(lo["time"]) else v)
              for k, v in lo.items()}
    fig, axs = plt.subplots(1, 3, figsize=xp.figsize(J, "double", 0.42), gridspec_kw=dict(wspace=0.38))
    c_hi = "#762a83"
    ax = axs[0]
    for r, c, ls in ((lo_cut, C_ON, "-"), (hi, c_hi, "-")):
        ax.plot(r["T"][-4:].mean(0), r["plev"] / 1e5, color=c, ls=ls, lw=1.3)
    ax.set_xlabel(xp.label("Temperature", "K", J))
    ax.set_xlim(200, 560)
    p_axis(ax)
    ax = axs[1]
    for r, c in ((lo_cut, C_ON), (hi, c_hi)):
        ax.plot(r["time"] / YR, smooth(r["p_top"] / 1e5), color=c, lw=1.2)
        ax.plot(r["time"] / YR, smooth(r["p_base"] / 1e5), color=c, lw=1.2, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(2.5, 0.2)
    ax.yaxis.set_major_locator(FixedLocator((0.3, 0.5, 1, 2)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel(xp.label("Inhibited layer", "bar", J))
    ax.set_xlabel(xp.label("Time", "yr", J))
    ax = axs[2]
    for r, c in ((lo_cut, C_ON), (hi, c_hi)):
        w = max(6, int(round(750 / np.median(np.diff(r["time"])))))
        tm, k = budget_k(r, 0.9e5, width=w)
        ax.plot(tm / YR, k, color=c, lw=1.2)
    ax.axhline(float(lo["k_crit"]), color="0.3", lw=0.9, ls=":")
    ax.set_yscale("log")
    ax.set_ylim(0.05, 8)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylabel(xp.label(r"$K_{\rm layer}$ at 0.9 bar", r"m$^2$ s$^{-1}$", J))
    ax.set_xlabel(xp.label("Time", "yr", J))
    fig.legend(handles=[Line2D([], [], color=C_ON, lw=1.3, label="80 levels"),
                        Line2D([], [], color=c_hi, lw=1.3, label="160 levels"),
                        Line2D([], [], color="0.3", ls=":", lw=0.9, label=r"$k_{\rm crit}$")],
               loc="lower center", bbox_to_anchor=(0.5, 0.86), ncol=3, **LEG)
    for ax, tag in zip(axs, "abc"):
        xp.panel_label(ax, tag, style="nature", loc="lower left" if tag == "a" else "upper left")
    return xp.finalize(fig, str(out / "b3_resolution"))


if __name__ == "__main__":
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    xp.use_style(fontsize=10.5)
    z = {k: load(src, v) for k, v in RUNS.items() if (src / f"{v}.npz").exists()}
    for f in (fig_columns(z, out), fig_timeseries(z, out), fig_resolution(z, out)):
        print(*f)
