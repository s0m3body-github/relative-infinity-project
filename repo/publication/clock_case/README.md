# Hajduch’s universe — The clock and the shadow

*Can the same rule describe a planet’s motion, the colour of starlight and the dark centre of a black hole image?*

A clock has a supply of work and a cost for each tick. Move some of the supply into the cost and it ticks more slowly. Now put the clock near a mass. If we specify how much work is transferred at every radius, have we also specified how light travels?

**No. Holding the clock fixed, the predicted critical diameter can grow by 6.72% from the Schwarzschild value.** The missing ingredient is a rule for how local distances relate to the coordinates. We call it the ruler. Interpreting this diameter as a capture shadow assumes a transparent exterior and an absorbing interior inside the critical orbit. A luminous or reflecting surface needs its own energy and signal model.

[![Shadow predictions for two rulers against two published reductions of the same image](shadow.svg)](math.md)

[Equations and proof](math.md) · [Retrospective protocol](protocol.md) · [All signed stellar residuals](results/grid.json) · [Station results](results/tracking.json) · [Reproduce the comparison](#reproduction)

## What changes and what stays fixed?

Each region has a supply of opportunities to do work. If transferring a fraction of that supply also increases the work per completion, one stage gives a clock fraction $g(u)=(1-u/2)/(1+u/2)$ at $u=GM/(rc^2)$. Here $r$ is isotropic radius and a distant clock sets the time convention. We also try splitting the same load over several stages whose rate factors multiply. Infinitely fine equal stages give $e^{-u}$. A separate control requires two independent checks to succeed.

For each clock $f$ we test a reciprocal ruler $h=1/f$ and a harmonic choice $h=(1+u/2)^2$. **One transfer with the harmonic ruler is Schwarzschild by construction.** The source load, composition, ruler, metric motion and light propagation are assumptions. We have no derivation of all five from a finite local capacity.

Each row below keeps one clock and one ruler across the three tests. The Sun and Galactic Centre have their own masses and initial conditions. We do not fit a ruler to the shadow. The Mercury column compares a **published orbital parameter** with two quoted errors. The S2 column gives the spectral RMS error on later data in km/s. The last columns compare a **fractional change of critical diameter** with two nominal 68% intervals. They provide no combined likelihood or ranking.

| Clock | Ruler | Mercury | S2 RMS | Shadow change | VLTI | Keck | Inside out of 24 reductions |
| --- | --- | --- | ---: | ---: | --- | --- | ---: |
| One transfer | Harmonic | In | 88.95 | 0% | In | In | 15 |
| Two equal | Harmonic | In | 88.95 | −1.07% | In | In | 18 |
| Four equal | Harmonic | In | 88.95 | −1.34% | In | In | 18 |
| Three to one | Harmonic | In | 88.95 | −0.79% | In | In | 15 |
| Exponential limit | Harmonic | In | 88.95 | −1.43% | In | In | 18 |
| One transfer | Reciprocal | In | 88.95 | +6.72% | Out | Out | 5 |
| Two equal | Reciprocal | In | 88.95 | +5.17% | Out | Out | 5 |
| Four equal | Reciprocal | In | 88.95 | +4.76% | Out | In | 7 |
| Three to one | Reciprocal | In | 88.95 | +5.57% | Out | Out | 5 |
| Exponential limit | Reciprocal | In | 88.95 | +4.63% | Out | In | 7 |
| Two checks | Harmonic | Out | 86.41 | +6.72% | Out | Out | 5 |
| Two checks | Reciprocal | Out | 86.40 | +17.46% | Out | Out | 0 |

All measurements were public when we designed this test. The [protocol](protocol.md) fixed the comparisons before the new runs. The analytic interpretation and the additional decimal rounding check are follow-ups. The 12 versions are competing hypotheses. The dated 261-case register stays unchanged.

## Why the shadow helps, and where it stops helping

**Follow-up · [Can three radial stations distinguish the exterior?](../../../gravity/orbits/radial/README.md)** Yes, conditionally, even well outside the critical orbit. At equal clock-weighted distances the middle circumference equals the average of its neighbours in the Schwarzschild control. Every reciprocal transfer gives a smaller middle circumference. Finite errors can conceal the difference. Light bending also separates the rulers at second order. The [derivation](../../../gravity/orbits/radial/derivation.md) relates the leading agreement to transfer symmetry and explains why a minimum area or a distant delay cannot decide whether a horizon forms. These are mathematical checks. The measured scores below retain the original protocol.

The [Event Horizon Telescope, Paper VI, Table 2](https://arxiv.org/pdf/2311.09484#page=12) reports an inferred deviation from a Schwarzschild shadow. The fiducial image analysis with a GRMHD emission calibration gives **−17% to +1% with the VLTI prior** and **−14% to +5% with Keck**. These are reductions of the same Sgr A* image with different stellar estimates of the angular mass scale. They are correlated with stellar work. The image is not a direct measurement of a critical ray. [Two nominal intervals](data/sgra.csv) · [22 other reductions](data/shadow_variants.csv)

The [bound](math.md) covers every fixed nonnegative division of the source load into stages, beyond the five examples. For a static spherical exterior with an absorbing interior, the reciprocal family lies between **+4.6267% and +6.7152%** and the harmonic family between **−1.4280% and 0%**, to the precision shown. The reciprocal family misses the nominal VLTI interval even in the limit of arbitrarily many transfers. Both rulers can give results inside the Keck interval. Missing a 68% interval under a particular calibration is a discrepancy under that rule. It cannot establish a decisive rejection of a physical theory.

Rounding matters near an endpoint. The table prints the central value and each uncertainty to 0.01. Allowing half a last digit on each moves a derived endpoint by up to one percentage point. That cannot close the VLTI gap for the reciprocal family. **Four Keck labels are rounding-sensitive** for the reciprocal ruler. They are the two-stage, four-stage, unequal and limiting clocks. This [sensitivity check](independent.py) concerns printed precision alone. [All 12 direct minima and classifications](results/direct.json). The 24 counts describe sensitivity to the analysis choices. Even the Schwarzschild control falls outside nine of the 24 intervals.

There is also an exact degeneracy. **One transfer with the reciprocal ruler and two checks with the harmonic ruler have the same optical index** $h/f=(1+u/2)^2/(1-u/2)^2$ at every radius. In this static model even perfect measurements of spatial light paths at fixed mass cannot distinguish that pair. The two clocks predict different material orbits. Mercury separates them.

## The same orbit reaches a camera and a spectrograph

For each version we fit eight orbit and source parameters and six frame and instrument corrections using [Do et al.](https://authors.library.caltech.edu/records/sgk8r-c8d85) before 2018. The 40 position pairs and 96 velocities determine one physical history per fit. Photon travel, apparent direction and spectral shift give two observations of that history. Five later position pairs and 19 velocities are held out of the primary fit. We repeat with correlated positions, then also restore the [flagged position on 3 September 2018](https://arxiv.org/pdf/1907.10731#page=39).

| Common GR prediction-error scale | Primary | Correlated | Also restore flagged position |
| --- | ---: | ---: | ---: |
| Ten transfer and limiting versions | 0.5754 | 0.5517 | 0.0259 |
| Two independent-check versions | 0.5905 | 0.5614 | 0.0259 |

These are upper-tail fractions using **one frozen GR error ensemble per panel**. They measure sensitivity on a common scale. They are not separately calibrated probabilities for each candidate. At the 0.05 diagnostic threshold all 12 miss together when the flagged observation returns. The [original study](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20.1/gravity/orbits/s2_redshift/README.md) includes model-specific simulations and a control removing gravitational and motion clock effects from the spectrum. That control gives 193.75 km/s RMS and a primary joint tail of 0.0107.

The two-check versions have slightly smaller spectral errors here. Mercury independently disfavours their quadratic coefficient. Among the ten others, the largest primary distance from the stored GR prediction is under 0.000072 in the GR covariance norm. Tightening integration and differentiation changed individual primary predictions by at most 0.000038 milliarcseconds and 0.0101 km/s. This exceeds some differences between laws. We attach no physical significance to their tiny ordering. These are observed refinement changes, not rigorous total error bounds.

[The grid](results/grid.json) stores signed prediction minus observation in the order of the first sky coordinate, the second, then velocities. Add the common observed vectors in [the S2 records](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20.1/gravity/orbits/s2_redshift/data/) to recover the predictions. The predicted angular diameters in microarcseconds use each early fit’s own mass and distance. We keep them separate from the published dimensionless image comparison to avoid counting the stellar calibration twice.

## Can station calibration rescue the old Mercury failure?

[Park et al.](https://doi.org/10.3847/1538-3881/aa5be2) obtained $\beta-1=(-2.7\pm3.9)\times10^{-5}$ with a Cassini constraint. Transfer clocks give zero, the two-check control gives −0.25, and the original linear-clock propagation gives +0.5. All use $\gamma=1$. The last is a separate historical failure.

We checked all **813** [JPL reduced round-trip times](data/messenger.txt) against the [archived model forecasts](data/ranges.csv). Earlier work used 593 passes before 2014 to determine six state components and one range bias per force law, leaving 220 later ranges. We rescore those forecasts. We do not regenerate the spacecraft orbit or assign each new clock its own ranging solution.

| Archived propagation | Later signed mean | Later RMS |
| --- | ---: | ---: |
| Original linear clock | −595.75 m | 8,515.97 m |
| Smooth successor and GR | −0.16 m | 1.99 m |
| Unadjusted DE430 | −9.31 m | 40.79 m |

Even letting each station pair remove **any constant and linear drift** leaves at least one error over 206 m in every one of the 13 groups for the original law. Let each fit **any quadratic drift** instead. All 12 groups with four or more visits still have at least one error over 546 m. The strongest of these lower bounds is 9,477 m. The two checks use different visits. [Proof and date selection](math.md) · [Every signed contrast](results/tracking.json)

The tracking calculation used barycentric TDB, the same DE430 background forces, solar quadrupole and spin, and the same conventional radio propagation. Changing the original clock changed the orbital coefficient. The smooth successor shares the GR coefficient and produces identical stored forecasts. The [JPL input](https://ssd.jpl.nasa.gov/dat/planets/messenger.txt) already incorporates spacecraft, media and station reductions. The historical light-time solution adjusted the reception epoch for specified Goldstone records by 77 microseconds. The duration is unchanged. The contrast uses nominal UTC labels. This check covers polynomial station errors on the frozen forecasts. It cannot exclude a different spacecraft reduction, discontinuous delays or a different force model.

## Reproduction

Use Python 3.12 with NumPy and SciPy installed from the public repository root. The first three commands test the limits, independently minimize the critical rays and recompute the tracking and stellar scores. The last refits a complete example from observations. Replace the final two arguments with any clock and ruler in the printed grid, or replace `--refit one harmonic` with `--all` for all 48 fits.

~~~sh
python3 -m unittest gravity.orbits.clock_case.test_case
python3 -S -m gravity.orbits.clock_case.independent
python3 -m gravity.orbits.clock_case.replay
python3 -m gravity.orbits.clock_case.replay --refit one harmonic
~~~

[Next test and decision rules](../diligence/reader-checks/prediction.md) · [Original register and successor cases](../diligence/reader-checks/README.md) · [Who checked the work](../diligence/reader-checks/contributions.md)
