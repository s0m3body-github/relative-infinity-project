# Can the same white dwarf set its spin and its radiation delay?

**Using one stellar interior repairs the J0651 eclipse comparison and loses a previous J0348 pass.** The earlier calculation gave a white dwarf the ringing period of a uniform sphere and the spin inertia of a centrally concentrated star. We used one density profile to calculate both quantities. The change fits inside the J0651 stellar errors without adjusting the strength of radiation. The decisive assumption at J0348 is how long the star can hold the returning stress. [Choices fixed before calculating the revised rates](protocol.md) · [Derivation and bound](method.md)

| Clock and unit | Measured period change | Hajduch, central | Prompt GR, central | Prediction minus measured, Hajduch / GR |
| --- | ---: | ---: | ---: | ---: |
| J0651, $10^{-12}$ s/s | −8.987 ± 0.103 | −7.422 | −7.703 | +1.564 / +1.284 |
| J0348, fs/s | −218.24 ± 7.00 | −254.24 | −259.30 | −36.00 / −41.06 |
| J2222, fs/s | −14.3 ± 7.6 | −7.976 | −7.976 | +6.324 / +6.324 |

Both laws use the same masses, radii, orbital energy and allowed spin work. The central double-white-dwarf row assumes zero spin feedback. The first error is the survey resampling scatter. The actual J0651 scoring band, −9.5225 to −8.4557, also carries timing and survey controls. The J0348 band includes the published timing uncertainty and the existing motion, tide and mass-loss allowances. One fs/s is $10^{-15}$ seconds per second. [Signed scores and all inputs](results/orbits.json) · [Eclipse data and reduction](../observations.md) · [J0348 timing](https://arxiv.org/abs/2412.02850) · [J2222 timing and astrometry](https://arxiv.org/abs/2107.09474)

![Orbital period change from the four stellar models. The green bands are the measured clock intervals.](results/binary-clocks.png)

At left the bright J0651 star has 0.262 solar masses and its measured central velocity. At right both masses take their most favourable original optical values and the J0348 white dwarf has its largest admitted radius. Each point compares the two radiation laws at the same calibration. [Values behind the figure](results/orbits.json)

## What changed at J0651

The measured primary velocity of 616.9 km/s, an inclination of 84.4° and the two eclipse radius ratios give a companion of 0.5045 solar masses for the 0.262-solar-mass primary. Both masses and radii lie within one quoted marginal error. With synchronous spin feedback, the older model gives **−8.288**, the common stellar profile gives **−8.559**, and prompt GR with that same profile gives **−8.841**. Changing the spin inertia alone gives −8.300. Changing the ringing period alone gives −8.546. Nearly all of the improvement comes from reducing the primary return time from 156.88 to 93.87 s. The independently tabulated fluid frequency gives −8.547. The marginal ranges and spin assumption carry no joint confidence level. [Eclipse observations](https://arxiv.org/abs/1208.5051) · [Optical mass calibration](https://arxiv.org/abs/1604.04269) · [Published stellar calculation for J0651](https://arxiv.org/abs/1109.2744)

The old 0.255-solar-mass cut also depends on the stellar model. At that primary mass, a primary velocity of 626.9 km/s and an inclination of 79.8° give an attainable −8.531 in the two-error box. On the central eclipse shape the new candidate requires a faint-star velocity of **318.57–346.52 km/s** and prompt GR **313.40–342.54 km/s**. The two ranges overlap. The archived joint Gemini and Sloan fits contain admissible examples costing at most 0.174 and 0.045 in optical $\chi^2$, respectively. These are explicit examples. A measured pair of velocities still needs its covariance and the eclipse-shape uncertainty. The fixed-quarter failure and the eleven adverse older eclipse times remain in the measurement suite. [Joint optical fits](../../../../../j0651/secondary/scale/results/joint-pressure.json) · [Earlier counterexamples](../impedance.md)

## What fails at J0348

The original two-error optical calibration admits a white-dwarf mass of 0.166–0.178 solar masses, a pulsar-to-dwarf mass ratio of 11.44–11.96 and a dwarf radius of 0.055–0.075 solar radii. Its widened radio interval begins at **−232.80777 fs/s**. The closest possible affine-model reading is **−233.26353 fs/s**. Prompt GR reaches **−240.62269 fs/s**. The old mixed prescription has an attainable −229.14 fs/s. A uniform sphere can reach both clocks, but it requires a white dwarf with about twice the spin inertia of the degenerate stellar model. These systems motivated the revision and the comparison is retrospective. [Original optical measurements](https://arxiv.org/abs/1304.6875) · [Radio measurement](https://arxiv.org/abs/2412.02850) · [Original load study](../impedance.md)

We also let each star send the delayed wave back in **any number of positive pieces**, at any times up to its fundamental period. Even the slower edge of the published fluid frequency then gives at best **−232.86933 fs/s**. The residual gap at the edge is only **0.06156 fs/s**, less than one hundredth of the quoted 7 fs/s timing error. The proof covers every allowed mass, radius and return schedule in this model. Adding faster internal oscillations cannot supply the missing delay. With the original stellar calibration, the delayed channel would need support out to **at least 348.04 s**. The longest allowed fluid period is **346.64 s**. This 1.40 s difference is a requirement on the proposed material mechanism, conditional on its original inputs. [Projection proof and independent fluid calculation](method.md) · [Published mode table](https://adsabs.harvard.edu/pdf/2001MNRAS.321..398M#page=5)

The radio timing alone cannot select the interior. Using an existing joint optical-spectrum example gives **−220.28 fs/s** for the revised law and **−231.42 fs/s** for GR, both inside the same radio interval. At the most favourable original masses, increasing the white-dwarf radius from 0.07500 to **0.07521 solar radii** would suffice for the tabulated mode. An independent radius or internal mode determination therefore has more power here than adding adjustable radiation strength. The real star has a hydrogen envelope. The polynomial pressure law and one-period return are separate physical assumptions. [Alternative optical analysis](../../spectra/README.md) · [Evolutionary models and pulsations of low-mass helium white dwarfs](https://arxiv.org/abs/1408.6708)

## Can a real stellar interior supply a longer return?

As a follow-up we extracted the quadrupole periods from two independent helium-star evolution models at 9,500 K. At the two grid masses inside the original J0348 optical range, their fundamental periods are **86 s and 72 s**. At the same respective masses, even taking the favourable mass ratio of 11.44, the radio clock needs **539 s and 702 s**. The first longer buoyancy modes in the figure have periods of 544 s and 735 s. If the delayed white-dwarf amplitude is split between the fundamental and that first sufficiently slow mode, reaching the edge would require **97.5% and 90.5%** in the slow mode. Even a component with freely chosen phase needs at least **11.57% and 19.55%** of the delayed white-dwarf amplitude, respectively. These are requirements for a coupling calculation. The archive gives mode periods, while the actual star has a spectroscopic temperature near 10,120 K and its radiation coupling is unknown. [Original stellar models, Fig. 18](https://arxiv.org/pdf/1408.6708#page=13) · [Digitized modes and signed clock predictions](results/helium-models.json) · [Extraction and assumptions](method.md#stratified-helium-star-comparison)

## A separate observed clock

For PSR J2222−0137 we used the masses from the Shapiro delay alone, 1.81 ± 0.03 and 1.312 ± 0.009 solar masses. This shares the GR conversion from light delay to mass and leaves orbital decay available for scoring. Subtracting the apparent transverse-motion contribution and the signed Galactic acceleration gives $250.9-279.4+14.2=-14.3$ fs/s. Both forecasts are −7.976 fs/s. Even allowing any white-dwarf radius up to 0.03 solar radii, any compact-star radius up to 30 km, and the slower uniform-fluid period, delayed radiation changes the rate by less than **0.00000064 fs/s**. A fully synchronized uniform-star spin correction is below 0.00014 fs/s. The observed precision makes this a check on the common orbital calculation. At J1012, both models still pass with VLBI astrometry and miss with the EPTA timing-parallax correction. [J2222 inputs and source sections](j2222.json) · [Guo et al., Tables 4 and 7](https://arxiv.org/abs/2107.09474) · [J1012 corrections](../j1012-orbits.csv)

The [quadrupole stress calculation](overlap/README.md) now uses a mass-matched thermal interior and 500 published buoyancy-mode overlaps to test that missing coupling. Its complete-spectrum RMS bound excludes the original J0348 calibration. On eight J0651 eclipse arrivals, either changing the earlier stress share or changing the stellar response is sufficient.

## Replay

~~~sh
python3 -S -m unittest simulator.test_binary_structure simulator.test_binary_impedance simulator.test_j0651_secondary
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.study --out build/binary-structure
python3 -S -m simulator check --case j0348-structured-radiation --json
~~~

The J0348 measurement command exits 1 for the scored discrepancy. The other new cases are j0651-structured-radiation and j2222-structured-radiation. The independent fluid calculation uses NumPy and SciPy. The figure also uses Matplotlib. [Replay of both preparations](results/replay.json)

~~~sh
python3 -m gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.modes --out build/binary-structure
python3 -m gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.plot --out build/binary-structure
~~~
