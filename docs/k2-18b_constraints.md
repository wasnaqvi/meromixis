# K2-18 b: the emulator against the measured limits

    python scripts/k218b_constraints.py --metallicity 100      # ~10 s; --csv saves every case

**Result.** At K2-18 b's own flux, no case we tried lets the stable layer hide NH3 while
CO and H2O also stay below their measured limits.

## Setup

* Starlight 1368 W m⁻² (Benneke et al. 2019), with a stated Bond albedo removed. Zero
  albedo is a 278.7 K label; 0.3 is 254.9 K.
* UV: MUSCLES spectrum of GJ 176, 160-230 nm, shielded by the water above. K2-18's own
  near-UV is unmeasured, so it is scaled by 0.3, 1, 3 and 10.
* The 1-D model has one visible band, so the rest of the stellar spectrum does not enter it.
  The PCM reads the whole GJ 176 spectrum.
* Water saturates over ice below 273 K.
* 2σ upper limits from Hu et al. (2025, arXiv:2507.12622, first retrieval), log10:
  H2O −3.93, NH3 −5.59, CO −5.01.

## 1. Water sets the albedo

T_int 50 K, 100× solar.

| Bond albedo | T_eq (K) | Cold trap (K) | H2O above | Over the limit |
|---|---|---|---|---|
| 0.0 | 279 | 258 | 3.3×10⁻² | 280× |
| 0.3 | 255 | 236 | 3.5×10⁻³ | 30× |
| 0.5 | 234 | 217 | 3.6×10⁻⁴ | 3× |
| 0.6 | 222 | 204 | 7.1×10⁻⁵ | below |

The limit is met at an albedo of 0.57 (trap 208 K), at every metallicity from 15× to 200×.

## 2. CO sets the interior temperature

Highest T_int (K) that keeps quenched CO below its limit:

| Metallicity | Layer, albedo 0 / 0.3 / 0.6 | Mixed, albedo 0 / 0.3 / 0.6 |
|---|---|---|
| 15× | 72 / 76 / 83 | 72 / 76 / 84 |
| 30× | 59 / 62 / 68 | 59 / 63 / 76 |
| 100× | 41 / 43 / 47 | 56 / 65 / 84 |
| 200× | 32 / 34 / 38 | 78 / >90 / >90 |

The layer keeps the deep atmosphere warm, which makes CO. At 100× and T_int
90 K, the settings of the existing PCM runs, the emulator's layered planet has 80-100 times
the CO limit.

## 3. NH3, everything varied

10752 cases per metallicity: albedo 0-0.7, T_int 30-90 K, K in the layer 0.1-10 m² s⁻¹,
K above it 1-1000, irreversible fraction η 0.1-1, UV 0.3-10 × GJ 176. "Hides" means NH3 is
below its limit with the layer and above it when mixed. In brackets: UV within 3× of GJ 176.

| Metallicity | Layer hides NH3 | ... and CO allowed | ... and H2O allowed |
|---|---|---|---|
| 15× | 7 [2] | 3 [1] | 0 |
| 30× | 46 [4] | 14 [0] | 0 |
| 100× | 31 [0] | 0 | 0 |
| 200× | 3 [0] | 0 | 0 |

The counts depend on the grid and are not probabilities. The reason behind them: the layer
hides NH3 only below K_crit, ~0.009 m² s⁻¹ at 15× and 7×10⁻⁴ at 100× (η = 1, default
column), while Leconte et al. (2024) find 0.1-10. A colder, more reflective planet passes
the water test but has a deeper layer and a still lower K_crit.

## What could change this

* Grey opacities are uncalibrated. They set the trap temperature and the quench levels.
* A K below 0.1 m² s⁻¹ in the layer was not sampled.
* UV more than 10 times GJ 176, or a sink of NH3 other than photolysis (cloud droplets, for
  example), is not covered.
* CO has no photochemistry here, and CO2 is not tested.
* The PCM has not been run at these fluxes. Commands: `experiment_design.md`, section 1.

## Corrections to earlier numbers

* The first UV flux, 10¹³ photons cm⁻² s⁻¹, was ~100 times too high. A blackbody is not a
  lower bound either: it is 3-5 times brighter than the measured stars.
* At T_eq of 265 K and above, the 1-D stable layer used to run to the model top instead of
  stopping at the cold trap. That gave K_crit ~3.7 m² s⁻¹ at 265 K, the number the Stage B
  runs were sized with. With the layer bounded and the same old UV it is 0.76.
