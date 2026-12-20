# One orbit, two ways to see a star

**S2 near Sagittarius A\* · 16 December 2026**

[20 December follow-up](../clock_case/README.md) · Twelve clocks and rulers reproduce the sensitivity to the flagged epoch. Comparing them with Mercury and the shadow shows what the stellar scores alone cannot decide.

Where will S2 appear in the sky, and how far will the lines in its spectrum shift? The star came close to the black hole at the centre of our galaxy in 2018. We used the earlier observations to predict both readings through the encounter.

![Schematic of the two measurements made on one orbit](../../../repo/publication/figures/orbit.svg)

The positions alone let us get away with a mistake. When we removed the effects of gravity and motion on the clock rate in the spectrum and refitted the orbit, the position test still passed. **The spectral error more than doubled**, from 88.95 to 193.75 km/s root mean square. This control removes the two effects together.

## Refit the orbit

Use Python 3.12 with NumPy and SciPy installed. From the repository root, run

~~~sh
python3 -m gravity.orbits.s2_redshift.replay
~~~

This fits the three complete models and the clock omission to the early observations. It predicts the later readings and scores them using saved errors from simulated observations. Add `--all` to include both sensitivity tests or `--json` to inspect each signed residual. [Code](replay.py) · [Example predictions and scores](data/exp-primary.json) · [All inputs](data/)

## What went into the prediction?

| Step | Sky position | Spectrum |
| --- | --- | --- |
| Fit before 2018 | 40 pairs of angles | 96 velocities |
| Predict from 2018 onward | 5 pairs of angles | 19 velocities |
| Correct for the instrument and frame | Two offsets and two drifts | Common velocity offset and a NIRC2 correction |

[Do et al., Data S1 and S2](https://authors.library.caltech.edu/records/sgk8r-c8d85) supply the reduced measurements and their errors. The [reader](observations.py) checks both files against the archived originals. Credit the authors when reusing their data. This retrospective test uses their already published observations.

**Physical history.** For each model the [fit](fit.py) determines eight parameters describing the central mass, distance and initial orbit, together with the six corrections above. [The dynamics](dynamics.py) evolve the star in a static, spherically symmetric field. The model uses isotropic spatial coordinates and a time coordinate normalized at infinity. Dates are in Julian years from MJD 51544.5. Positive line-of-sight velocity means recession.

Let $u=GM/(rc^2)$, with $r$ the isotropic radius. The rate of a moving clock relative to coordinate time is $d\tau/dt=\sqrt{f^2-h^2 v^2/c^2}$ for coordinate speed $v$. The material action assumes this same factor along the orbit.

| Model | Stationary clock factor $f$ | Spatial scale $h$ |
| --- | --- | --- |
| Exponential | $e^{-u}$ | $e^u$ |
| Harmonic spatial scale | $e^{-u}$ | $(1+u/2)^2$ |
| Schwarzschild reference | $(1-u/2)/(1+u/2)$ | $(1+u/2)^2$ |

**Observation.** For a distant observer we infer when each received signal left the star, allowing for travel time and weak gravitational delay. We project the apparent direction with light bending. We combine the changing path length and the stellar clock rate to predict the spectral shift expressed as a velocity. Both channels use the same trajectory. The omission control keeps the exponential dynamics and the changing path length, then sets the spectral clock factor to one and refits the early data.

## Which versions survive?

The joint tail measures how often simulated prediction errors are at least as large as the observed error. A tail below 0.05 fails this test. Each of the first three rows gives the result shared by all three complete models at the displayed precision.

| Comparison | Simulations per model | Joint tail | 95% simulation interval | Decision |
| --- | ---: | ---: | ---: | --- |
| Primary | 4,096 | 0.5754 | 0.5534–0.5967 | Pass |
| Allow correlated positions | 1,024 | 0.5517 | 0.5065–0.5944 | Pass |
| Also restore 3 September 2018 | 8,192 | 0.0259 | 0.0210–0.0309 | Miss |
| Omit spectral clock effects in the primary fit | 8,192 | 0.0107 | 0.0076–0.0141 | Miss |

[Do et al., supplement §1.2.5](https://arxiv.org/pdf/1907.10731#page=39) reported unusual brightness and possible source confusion on 3 September. We follow their decision in the primary test and keep the observation in a separate six-position comparison. **All three complete models miss when it is restored with correlated errors.** The data alone cannot identify the cause or select one of the three histories.

<details>
<summary>How to audit the uncertainty calculation</summary>

The signed errors are prediction minus observation, ordered by the first sky coordinate, the second coordinate (both in milliarcseconds), then velocity in km/s. For the correlated comparison the off-diagonal correlation for positions separated by $d$ milliarcseconds is $0.55\exp(-d/28)$ within each coordinate.

Each synthetic data set has Gaussian measurement errors and its own early fit. The first half of each ensemble estimates the prediction covariance $C$. The second half supplies the comparison values of $r^T C^{-1} r$ for error vector $r$. Add one to the number reaching the observed value and to the comparison count before dividing. The binomial intervals condition on the estimated covariance. They quantify simulation uncertainty, not the probability that a model is true.

The saved blocks in `data/*.jsonl.gz` let readers repeat the score without thousands of fits. The optional `--rebuild` path refits every simulated orbit and can take substantial computing time. The release checks use the saved blocks.

</details>

[Back to the project](../../../README.md) · [How measurements are scored](../../../repo/publication/how-we-test.md) · [One pulsar, three clock estimates](../../../relativity/README.md)
