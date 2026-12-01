"""Formation-with-layer (lid) vs formation-mixed planets: what reaches the photosphere.

    python scripts/observables_lid_vs_mixed.py

Emulator columns (kappa ~ p, tint 90, Z100, PCM saturation): the PCM sweep keeps the
deep column of its start, and the quench levels (150-1000 bar) lie below the PCM's
80 bar bottom, so the chemistry has to use the emulator's deep adiabat either way.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from meromixis.barrier import Mixing, Photolysis, ammonia_budget  # noqa: E402
from meromixis.column import ColumnParams, solve_column  # noqa: E402
from meromixis.constants import R_GAS  # noqa: E402
from meromixis.pcm.deffiles import Planet, pcm_saturation  # noqa: E402

PL = Planet()
R_SUN, R_STAR = 6.957e8, 0.4445  # K2-18 (Benneke et al. 2019), in R_sun
TEQS = (225, 250, 265, 275, 285, 295, 310)


def params(teq):
    return ColumnParams(teq=teq, metallicity=100.0, tint=90.0, gravity=PL.gravity, kappa_th=1.0e-2,
                        gamma_v=0.4, kappa_pexp=1.0, saturation=pcm_saturation(), p_bot=1.0e8)


def ppm_per_h(col, p=1.0e3):
    """Transit-depth change per scale height at ~10 mbar: 2 Rp H / Rs^2, ppm."""
    T, mu = col.at(p), np.interp(np.log(p), np.log(col.p[::-1]), col.mu[::-1])
    h = R_GAS * T / (mu * PL.gravity)
    return 2 * PL.radius * h / (R_STAR * R_SUN) ** 2 * 1e6, h / 1e3


print(f"gravity {PL.gravity:.2f} m s-2, Rp {PL.radius/1e3:.0f} km, Rs {R_STAR} Rsun\n")
print(f"{'Teq':>4} | {'CO lid':>8} {'CO mix':>8} {'ratio':>6} {'d/ppm':>6} | {'CH4 lid':>8} {'CH4 mix':>8} |"
      f" {'NH3q lid':>8} {'NH3q mix':>8} {'therm':>5} | {'NH3 obs lid':>11} {'NH3 obs mix':>11} {'d/ppm':>6} | verdict")
rows = {}
for teq in TEQS:
    p = params(teq)
    lid, mix = solve_column(p, inhibition=True), solve_column(p, inhibition=False)
    b = ammonia_budget(p, col_inh=lid, col_ref=mix)
    x_c = lid.comp.x_deep["CH4"]
    ch4_l, ch4_m = x_c - b.co_inh.x, x_c - b.co_ref.x
    dh, h_km = ppm_per_h(lid)
    nl, nm = b.sol_inh.mean(), b.sol_ref.mean()
    rows[teq] = b
    print(f"{teq:4d} | {b.co_inh.x:8.2e} {b.co_ref.x:8.2e} {b.co_enhancement:6.1f} {dh*np.log(b.co_enhancement):6.0f} |"
          f" {ch4_l:8.2e} {ch4_m:8.2e} | {b.quench_inh.x:8.2e} {b.quench_ref.x:8.2e} {b.thermal_factor:5.2f} |"
          f" {nl:11.2e} {nm:11.2e} {dh*np.log(nl/nm):+6.0f} | {b.verdict()}")
print(f"\n(one scale height at 10 mbar is ~{dh:.0f} ppm, H ~ {h_km:.0f} km; 'd/ppm' = that x ln(ratio), an upper"
      " bound for an optically thick band)")
print("NH3 quench in domain:", {t: (b.quench_inh.in_domain, b.quench_ref.in_domain) for t, b in rows.items()})

print("\nNH3 at 1-100 mbar, lid planet, vs layer K_zz and irreversible photolysis fraction eta (T_eq 250)")
p = params(250)
lid, mix = solve_column(p, inhibition=True), solve_column(p, inhibition=False)
print(f"{'K_layer':>8} " + " ".join(f"{'eta '+str(e):>10}" for e in (0.1, 0.3, 1.0)) + "   (mixed planet, eta 0.3:"
      f" {ammonia_budget(p, col_inh=lid, col_ref=mix).sol_ref.mean():.2e})")
for kl in (0.1, 1.0, 10.0):
    vals = [ammonia_budget(p, Mixing(k_layer=kl), Photolysis(eta=e), col_inh=lid, col_ref=mix).sol_inh.mean()
            for e in (0.1, 0.3, 1.0)]
    print(f"{kl:8.1f} " + " ".join(f"{v:10.2e}" for v in vals))
