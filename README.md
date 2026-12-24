# meromixis

**Cold traps and chemoclines on temperate sub-Neptunes**

On the night of 21 August 1986, Lake Nyos in Cameroon released a cloud of carbon
dioxide that had been building in its deep water for years. The gas was heavier than
air. It flowed down the valleys below the lake and killed about 1,700 people as they
slept.

![Lake Nyos after the 1986 eruption, its water stained reddish-brown by iron brought up from the deep.](docs/figures/lake_nyos_1986.jpg)

*Lake Nyos in 1986, after the eruption. Photograph by Jack Lockwood, U.S. Geological
Survey (public domain).*

Nyos could hold that much gas because it is meromictic: its water does not mix from top
to bottom. A light surface layer rests on a dense deep one, and the thin boundary
between them lets almost nothing through. Whatever enters the deep layer stays there,
unseen from above, until something disturbs it.

We suspect that a water-rich hydrogen atmosphere can arrange itself the same way beneath
its clouds, and hide some of its gases from our telescopes. This repository holds the
code we use to find out, and what it has told us so far.

## Quick start

```bash
git clone https://github.com/wasnaqvi/meromixis.git && cd meromixis
pip install -e ".[dev]"
pytest

meromixis column --teq 255 --metallicity 100       # one atmospheric column
meromixis transition --metallicity 3 30 100        # where water slips past the cold trap
meromixis killtest --metallicity 30 --eta 1        # can the layer hide ammonia?
python scripts/make_scoping_figures.py             # redraw docs/figures/

meromixis pcm-init experiments/gate_grey.yaml runs/        # set up PCM runs
meromixis synth --teq 270 --out diagfi_synthetic.nc        # fake PCM output ...
meromixis diag diagfi_synthetic.nc --gravity 12.43 --metallicity 100   # ... through the real analysis
```

On real output, `meromixis diag segments/diagfi*.nc --gravity ... --metallicity ... --last-n 40`
prints the cold trap region by region, and how much of the planet the stable layer
covers and how fast material leaks through it.

## Layout

```
src/meromixis/
  composition.py   metallicity -> abundances, mean molecular weight, heat capacity
  thermo.py        water saturation and adiabats
  inhibition.py    when convection switches off, and where the stable layer sits
  coldtrap.py      how much water survives the cold trap
  column.py        the single-column model
  regimes.py       which planets are trapped, layered or steamy
  chemistry.py     ammonia and carbon monoxide
  barrier.py       how fast ammonia leaks through the layer
  diagnostics3d.py the same questions asked of three-dimensional output
  synthetic.py     fake PCM output for testing
  pcm/             PCM input files, run sweeps, job chains, output reading
experiments/       run definitions and target planets
figures/           scripts for the paper figures
scripts/           cluster helpers, run checks, table generation
docs/              science case, experiment design, cluster notes
tests/             unit and end-to-end tests
```

## Two questions

On Earth, water vapor is lighter than the air around it, so moist air rises and clouds
help convection along. A hydrogen envelope turns this around. A water molecule is about
eight times heavier than the hydrogen–helium gas that carries it, so the wet air below
the clouds is denser than the drier air above and resists being lifted. Guillot (1995)
saw that this could switch off convection in the giant planets. Leconte et al. (2017)
found where the switch sits: once water makes up more than a few percent of the gas by
mass, no amount of heating from below can lift a saturated parcel. What remains is a
quiet, stable layer resting on the cloud base. Simulations that resolve the convection
itself find that the layer survives turbulence once it forms (Leconte et al. 2024; Habib
& Pierrehumbert 2025).

That layer, and the cold air above it, decide what a telescope sees. We ask two things
of them.

1. **Where does water slip past the cold trap?** The cold trap is the coldest air above
   the clouds, where water freezes out before it can reach the altitudes that
   transmission spectra probe. Warm the planet enough and water gets through. We want to
   know at what temperature, how abruptly, and whether winds move that line.
2. **Can the stable layer hide ammonia?** If the layer is tight enough, starlight
   destroys ammonia above it faster than the deep envelope can resupply it. A deep
   hydrogen envelope would then look like a planet with a shallow surface. Carbon
   monoxide breaks the tie: a hot interior makes more of it, and nothing above the layer
   destroys it.

![Top: a cross-section of a sub-Neptune atmosphere from cool to warm. A white cloud deck marks the cold trap; it rains below it where the planet is cool, and the deck thins and lets water into the upper atmosphere as the planet warms, from K2-18 b (no water seen) to TOI-270 d (water seen). Bottom: two columns of the same planet. Mixed to the top, ammonia rises into the ultraviolet light; with a stable layer beneath the clouds, ammonia stays below while carbon monoxide is still seen above.](docs/figures/two_questions.svg)

## What the models have told us so far

We run the Generic Planetary Climate Model (PCM) on a planet like K2-18 b, at 100 times
the Sun's metallicity, beside a single-column model built from the same physics. The
three-dimensional runs span 25–41 years of model time. For now they treat radiation in
the simplest way, with one band for starlight and one for heat.

### Water

* **The cold trap is stubborn, and even.** Above the trap, water is 0.3% of the gas at
  an equilibrium temperature of 250 K and 1.5% at 265 K. The trap sits at 40–50 mbar and
  varies by less than 1 K across the planet. The morning and evening limbs therefore
  carry the same water, to within 0.6%.
* **Winds barely move it.** The three-dimensional trap and the single column agree to
  within 3 K, with no consistent sign. In other words, so far the answer to the first
  question is set by radiation, not by circulation.
* **K2-18 b is drier than our planet.** Lit by its measured starlight with 30% of it
  reflected, our single column holds about 30 times more water above the trap than its
  spectrum allows. Matching it means reflecting nearly 60%, with a trap near 208 K.
* **These runs were a little too wet.** The three-dimensional runs so far treated the cold
  trap as liquid water, not ice, which lets through about 1.6 times too much at 250 K and
  1.3 times at 265 K. New runs use a curve fitted to ice.
* **Real gases may make this harder.** In a first, short test with wavelength-resolved
  opacities, methane and water absorb the star's near-infrared light and warm the air
  above 10 mbar. The trap warms by 6–7 K and lets more water through. If that holds,
  K2-18 b needs clouds, a brighter albedo, or less methane to stay dry.
* **There may be a second trap, lower down.** A cloud deck near 1 bar removes 10–60% of
  the water on its way up. It does nothing while the upper trap holds, but once that trap
  gives way, it may cap how much water can follow. At 265 K the stable layer warms the
  deck away.

### Ammonia

* **The layer warms the air beneath the clouds and leaves the cold trap alone.** At
  0.5–1 bar it adds 12–16 K at 265 K and 3–6 K at 250 K. The cold trap moves by less than
  0.6 K. The deep interior barely changes on these timescales; it remembers how the
  planet formed.
* **The layer probably does not hide K2-18 b's ammonia.** We first assumed about 100 times
  more ultraviolet than stars like K2-18 emit. With measured spectra of two similar stars,
  and water vapour shading the ammonia, the layer would have to mix over ten times more
  slowly than detailed simulations find. The ultraviolet windows quoted here before used
  the old value and are withdrawn until the three-dimensional runs are analysed again.
* **Carbon monoxide remembers.** With a warm interior (90 K), a planet that formed layered
  carries about 10 times more of it than one that formed well mixed at 250 K, and 3 times
  more at 265 K. Above 285 K the difference is gone.
* **But K2-18 b shows little carbon monoxide.** At 100 times solar metallicity a layered
  planet stays under the measured limit only if its interior is cooler than about 43 K.
  Details: [`docs/k2-18b_constraints.md`](docs/k2-18b_constraints.md).

## Where things stand

The single-column model, the analysis of three-dimensional output, and the machinery
that builds and chains the PCM runs are written and tested. What is missing is honest
radiation. An opacity table in which the water abundance can vary is built and running
its first tests. The next step is a set of three-dimensional runs across the
temperatures where water breaks through. That is where the answer to the first question
will come from.

## Documents

* [`docs/science_case.md`](docs/science_case.md): the literature, the gaps, the hypotheses
* [`docs/k2-18b_constraints.md`](docs/k2-18b_constraints.md): the emulator against K2-18 b's measured limits
* [`docs/experiment_design.md`](docs/experiment_design.md): the run plan and when a run counts as finished
* [`docs/pcm_on_fir.md`](docs/pcm_on_fir.md): building and running the PCM on the Fir cluster
* [`docs/VERIFY.md`](docs/VERIFY.md): what was written from memory and still needs checking

These were written before the first runs. Where they disagree with this page, this page
is newer.

## Citing

See `CITATION.cff`. The Generic PCM is developed at the Laboratoire de Météorologie
Dynamique and its collaborators, and is not distributed here. This project leans on
Guillot (1995), Leconte et al. (2017, 2024), Charnay et al. (2021), Innes & Pierrehumbert
(2022) and Habib & Pierrehumbert (2025); please cite them alongside this code.

## License

MIT. See `LICENSE`.
