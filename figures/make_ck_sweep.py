"""The 1-D cold trap under correlated-k and gray radiation, across T_eq, AAS style.

    python figures/make_ck_sweep.py <ck_sweep.npz> <out_dir>

<ck_sweep.npz> comes from scripts/pcm/checks/ck_sweep_check.py: means over the last 10 yr
of each 100-yr rcm1d run.  Writes PDF + PNG + SVG of ck_sweep:
(a) the water the cold trap lets through, x_lim, against T_eq (20 Pa lid);
(b) the cold-trap temperature against T_eq (20 Pa lid);
(c) the temperature profiles at T_eq = 265 K with inhibition on, for the 20 Pa lid of the
    sweep and the 2 Pa lid of the lid test, each with its trap marked.
Gray is black, correlated-k blue (dark: far IR filled from 200-250 cm-1; light: CIA only
below 200 cm-1); inhibition on is solid with filled markers, off dashed with open ones.
Prints the numbers behind the figure.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import exoplot as xp  # noqa: E402

J = "aas"
RADS = ("grey", "fill", "none")
COL = {"grey": "k", "fill": xp.MOLECULE_COLORS["H2O"], "none": "#8fb8de"}
NAME = {"grey": "Gray", "fill": "Correlated-k, far IR filled", "none": "Correlated-k, far IR CIA only"}
X_K218 = 8e-4  # K2-18 b: upper limit on the water above the trap (plan.md)
TEQ_PROFILE = 265.0
LID = 20.0  # Pa, the sweep's lid


def series_style(rad: str, sw: str) -> dict:
    return dict(color=COL[rad], ls="-" if sw == "on" else "--", marker="o", ms=4.5, mew=1.0, lw=1.3,
                mfc=COL[rad] if sw == "on" else "white", mec=COL[rad])


def main(npz: str, out: str) -> None:
    z = np.load(npz)
    teq, sw, rad, lid = z["teq"], z["sw"], z["rad"], z["lid"]
    xp.use_style(fontsize=10.5)
    w = xp.figsize(J, "double")[0]
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(w, 0.47 * w), gridspec_kw=dict(wspace=0.45))
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.17, top=0.80)

    print(f"{'rad':>4s} {'sw':>3s} " + " ".join(f"{t:>12.0f}" for t in np.unique(teq)))
    for r in RADS:
        for s in ("on", "off"):
            k = (rad == r) & (sw == s) & (lid == LID)
            if not k.any():
                continue
            o = np.argsort(teq[k])
            st = series_style(r, s)
            a.plot(teq[k][o], 10 ** z["logx_lim"][k][o], **st)
            b.plot(teq[k][o], z["T_trap"][k][o], **st)
            print(f"{r:>4s} {s:>3s} " + " ".join(
                f"{10 ** x:7.1e}/{t:4.0f}" for x, t in zip(z["logx_lim"][k][o], z["T_trap"][k][o])))

    a.axhline(float(z["x_deep"][0]), color=xp.MODEL_GREY, ls=":", lw=1.0)
    a.axhline(X_K218, color="0.55", ls="-.", lw=1.0)
    a.set_yscale("log")
    a.set_ylim(1e-5, 0.3)
    a.set_ylabel(r"Cold-trap H$_2$O limit, $x_{\rm lim}$")
    b.set_ylabel(xp.label("Cold-trap temperature", "K"))
    for ax in (a, b):
        ax.set_xlabel(xp.label(r"$T_{\rm eq}$", "K"))
        ax.set_xlim(215, 320)
    a.legend([Line2D([], [], color=xp.MODEL_GREY, ls=":"), Line2D([], [], color="0.55", ls="-.")],
             ["Deep water", "K2-18 b limit"], loc="lower right", fontsize=9.5, handlelength=1.8)

    for r in RADS:
        for lv, ls in ((LID, "-"), (2.0, ":")):
            k = np.flatnonzero((rad == r) & (sw == "on") & (lid == lv) & (teq == TEQ_PROFILE))
            if not k.size:
                continue
            i = k[0]
            c.plot(z["T_mean"][i], z["p_mean"][i] / 1e5, color=COL[r], ls=ls, lw=1.3)
            c.plot(z["T_trap"][i], z["p_trap"][i] / 1e5, "o", ms=5, mfc="white", mec=COL[r], mew=1.0)
    c.set_yscale("log")
    c.set_ylim(30, 1e-5)
    c.set_xlim(150, 800)
    c.set_xlabel(xp.label("Temperature", "K"))
    c.set_ylabel(xp.label("Pressure", "bar"))
    c.legend([Line2D([], [], color="k", ls="-"), Line2D([], [], color="k", ls=":"),
              Line2D([], [], ls="", marker="o", mfc="white", mec="k")],
             ["20 Pa lid", "2 Pa lid", "Cold trap"], loc="upper right", fontsize=9.5, handlelength=1.8)

    handles = [Line2D([], [], color=COL[r], lw=1.6) for r in RADS]
    handles += [Line2D([], [], **series_style("grey", s)) for s in ("on", "off")]
    labels = [NAME[r] for r in RADS] + ["Inhibition on", "Inhibition off"]
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, fontsize=9.5,
               bbox_to_anchor=(0.5, 1.0), columnspacing=1.4, handlelength=2.2)
    for ax, tag in zip((a, b, c), "abc"):
        xp.panel_label(ax, tag, loc="upper left")

    paths = xp.finalize(fig, Path(out) / "ck_sweep")
    print("wrote", ", ".join(str(p) for p in paths))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
