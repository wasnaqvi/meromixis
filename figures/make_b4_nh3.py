"""NH3 with the 3-D PCM's own vertical mixing: inhibition on vs off, lid vs mixed start, AAS style.

    python figures/make_b4_nh3.py <summary_dir> <out_dir>

K(p) comes from the passive-tracer budget in each Stage B run (stageB_check.py summaries):
the tracer column above p gained over the last 5000 d, over the mean gradient.  Levels
where the tracer is uniform (gradient < 5% per e-fold of p) are well mixed and get
1e3 m2/s (the result does not move between 1e2 and 1e4).  Below the PCM bottom (~70 bar)
the emulator's mixing-length K carries NH3 up from its 150-1000 bar quench level.  The
steady NH3 profile is the sharp-front photolysis solution of meromixis.barrier.

* b4_nh3: (a) K(p) from the PCM against the emulator's assumed profiles;
          (b) steady NH3 at eta 0.3; (c) the photolysis front (NH3 gone above it) against eta.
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
sys.path.insert(0, str(HERE.parent / "src"))
import exoplot as xp  # noqa: E402
import meromixis.barrier as B  # noqa: E402
from make_b1_figures import C_250, C_OFF, C_ON, J, LEG, R_GAS, load, p_axis  # noqa: E402
from meromixis.chemistry import kzz_mixing_length, quench  # noqa: E402
from meromixis.column import ColumnParams, solve_column  # noqa: E402
from meromixis.pcm.deffiles import Planet, pcm_saturation  # noqa: E402

RUNS = [("T265_Z100_b1on_L80", 265, "lid", C_ON, "-"), ("T265_Z100_b1off_L80", 265, "lid", C_OFF, "-"),
        ("T265_Z100_b2mixon_L80", 265, "mix", C_ON, "--"), ("T265_Z100_b2mixoff_L80", 265, "mix", C_OFF, "--"),
        ("T250_Z100_b1on_L80", 250, "lid", C_250, "-"), ("T250_Z100_b2mixon_L80", 250, "mix", C_250, "--")]
ETAS = (0.1, 0.2, 0.3, 0.5, 1.0)
K_MIXED = 1.0e3


def params(teq):
    return ColumnParams(teq=teq, metallicity=100.0, tint=90.0, gravity=Planet().gravity, kappa_th=1.0e-2,
                        gamma_v=0.4, kappa_pexp=1.0, saturation=pcm_saturation("liquid"), p_bot=1.0e8)


def k_profile(z, window=5000.0, rel=0.05):
    """Tracer-budget K(p) over the last `window` days; p ascending (Pa), K in m2/s."""
    g, mu = z["man"]["gravity"], z["man"]["mugaz_ref"] * 1e-3
    t = z["time"]
    a, b = np.argmin(abs(t - (t[-1] - window))), len(t) - 1
    pa, qa, Ta = z["plev"][::-1], z["tracer"][:, ::-1], z["T"][:, ::-1]
    cum = np.concatenate([np.zeros((len(t), 1)), np.cumsum(0.5 * (qa[:, 1:] + qa[:, :-1]) * np.diff(pa), axis=1)],
                         axis=1) / g
    flux = (cum[b] - cum[a]) / ((t[b] - t[a]) * 86400.0)
    qm = qa[a:b + 1].mean(0)
    dq = np.gradient(qm, np.log(pa))
    H = R_GAS * Ta[a:b + 1].mean(0) / (mu * g)
    with np.errstate(divide="ignore", invalid="ignore"):
        k = flux * g * H**2 / (pa * dq)
    ok = np.isfinite(k) & (k > 0) & (np.abs(dq) > rel * np.maximum(qm, 1e-30))
    return pa, np.where(ok, np.minimum(k, K_MIXED), K_MIXED)


def nh3(col, pa, kp, eta):
    """Steady NH3 with K = kp inside the PCM domain and the mixing-length K below it."""
    k_ml = kzz_mixing_length(col)
    orig = B.kzz_profile

    def kzz(c, mix=None):
        k = np.exp(np.interp(np.log(c.p), np.log(pa), np.log(kp), left=np.log(kp[0]), right=np.nan))
        return np.where(~np.isfinite(k) | (c.p > pa[-1]), k_ml, k)

    B.kzz_profile = kzz
    try:
        q = quench(col, "NH3")
        return B.steady_state(col, q.x, q.p, B.Mixing(), B.Photolysis(eta=eta))
    finally:
        B.kzz_profile = orig


def figure(src, out):
    cols = {}
    for teq in (250, 265):
        p = params(teq)
        cols[teq] = {"lid": solve_column(p, inhibition=True), "mix": solve_column(p, inhibition=False), "p": p}
    fig, axs = plt.subplots(1, 3, figsize=xp.figsize(J, "double", 0.5), gridspec_kw=dict(wspace=0.22))
    rows = []
    for run, teq, start, c, ls in RUNS:
        z = load(src, run)
        pa, kp = k_profile(z)
        col = cols[teq][start]
        sol = nh3(col, pa, kp, 0.3)
        band = [nh3(col, pa, kp, e).p_front / 1e5 for e in ETAS]
        rows.append((run, band))
        axs[0].plot(kp, pa / 1e5, color=c, ls=ls, lw=1.2)
        axs[1].plot(np.maximum(sol.f, 1e-14), sol.p / 1e5, color=c, ls=ls, lw=1.2)
        axs[2].plot(ETAS, band, color=c, ls=ls, lw=1.2)
    # the 1-D emulator's assumption, T265: lid planet (k_layer 1, k_rad 100) and mixed planet
    c65 = cols[265]
    for key, ls in (("lid", "-"), ("mix", "--")):
        col = c65[key]
        axs[0].plot(B.kzz_profile(col, B.Mixing()), col.p / 1e5, color="0.6", ls=ls, lw=1.0, zorder=0)
        q = quench(col, "NH3")
        sol = B.steady_state(col, q.x, q.p, B.Mixing(), B.Photolysis(eta=0.3))
        axs[1].plot(np.maximum(sol.f, 1e-14), sol.p / 1e5, color="0.6", ls=ls, lw=1.0, zorder=0)
        band = [B.steady_state(col, q.x, q.p, B.Mixing(), B.Photolysis(eta=e)).p_front / 1e5 for e in ETAS]
        axs[2].plot(ETAS, band, color="0.6", ls=ls, lw=1.0, zorder=0)
    ax = axs[0]
    ax.set_xscale("log")
    ax.set_xlim(1e-2, 3e5)
    ax.set_xlabel(xp.label(r"$K_{zz}$", r"m$^2$ s$^{-1}$", J))
    p_axis(ax, lim=(100.0, 1e-3))
    ax = axs[1]
    ax.set_xscale("log")
    ax.set_xlim(1e-12, 1e-2)
    ax.set_xlabel(r"NH$_3$ mole fraction")
    p_axis(ax, lim=(100.0, 1e-3), label=False)
    ax.tick_params(axis="y", labelleft=False)
    ax = axs[2]
    ax.set_xscale("log")
    p_axis(ax, lim=(1.0, 3e-5), label=False)
    ax.set_ylabel(xp.label("Photolysis front", "bar", J))
    ax.yaxis.set_label_position("right")
    ax.tick_params(axis="y", labelleft=False, labelright=True)
    ax.set_xticks(ETAS[::2] + (0.3,))
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel(r"Photolysis $\eta$")
    handles = [Line2D([], [], color=C_ON, lw=1.3, label=r"265 K, on"), Line2D([], [], color=C_OFF, lw=1.3, label=r"265 K, off"),
               Line2D([], [], color=C_250, lw=1.3, label=r"250 K, on"), Line2D([], [], color="k", lw=1.3, label="lid start"),
               Line2D([], [], color="k", ls="--", lw=1.3, label="mixed start"),
               Line2D([], [], color="0.6", lw=1.0, label="1-D assumed K")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.88), ncol=6,
               **{**LEG, "fontsize": 9.0, "handlelength": 1.5, "columnspacing": 1.0})
    for ax, tag in zip(axs, "abc"):
        xp.panel_label(ax, tag, style="nature", loc="lower left" if tag != "c" else "upper left")
    for run, band in rows:
        print(f"{run:24s} " + " ".join(f"{v:9.2e}" for v in band))
    return xp.finalize(fig, str(out / "b4_nh3"))


if __name__ == "__main__":
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    xp.use_style(fontsize=10.5)
    print(*figure(src, out))
