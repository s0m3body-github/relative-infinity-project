# Particle Love · Methods and sources

[Article](README.md) · [PDF](Hajduch-Particle-Love.pdf) · [Model](model.py) · [Reproduction](#reproduction)

## What do two detectors share?

Hajduch’s proposal separates physical events from the readings an observer can collect. Here we specify hypothetical events in software. Each pair carries two independent uniform unit vectors in three dimensions. Both detectors have the same list. Their axes are **a** and **b**, separated by θ. A record is the sign of the selected vector’s projection on that detector’s axis. We label outcomes so parallel axes have positive correlation. Reversing the second sign gives the singlet convention.

With probability 1 − q both detectors use the first candidate. The signs disagree on a fraction θ/π of the sphere. The mean product is 1 − 2θ/π. With probability q one detector chooses the larger absolute projection and both detectors use its index. The decision to use this branch is independent of the settings and candidates. Even the q = 0 branch shares the initial directions.

The selection algorithm comes from [Degorre, Laplante and Roland, Theorems 6 and 10](https://arxiv.org/pdf/quant-ph/0507120#page=5). For a single isotropic direction **u**, the absolute projection on **a** is uniform on [0, 1]. Taking the larger of two replaces its density by 2x. Weighting the sign product by this density gives

$$
2\,\mathbb E[(a\cdot u)\,\mathrm{sgn}(b\cdot u)]
= 2a\cdot(b/2) = \cos\theta .
$$

Rotational symmetry about **b** gives the middle step. Exchanging **a** and **b** leaves this expectation unchanged. The shared index needs only one bit in the simulation. The calculation offers no physical mechanism that gives both ends access to it under spacelike separation. The [Delft protocol](https://arxiv.org/pdf/1508.05949#page=3) rules out an ordinary signal sent after the local choice in time to control the remote record. The sequential NIST ion measurements below address angular response.

## From the ion data to the dial

[Tan et al., Figure 3](https://arxiv.org/pdf/1612.01618#page=4) · [Journal paper at NIST](https://tf.nist.gov/general/pdf/2796.pdf) · [Transcribed readings](tan-figure3.csv)

The [CSV](tan-figure3.csv) contains 14 black Be–Be plus points, 12 blue Be–Be minus points and 7 orange Be–Mg points. We used the midpoint and half-length of each vertical error bar in the vector drawing, mapping the seven vertical ticks linearly to 0.1 through 0.7. The horizontal axis assigns N settings per detector. The red bound is a separate quantity. Digits in the CSV preserve the extraction, with precision limited by the published figure. The arXiv PDF used for the extraction has SHA-256 `64e608bc4613495d2c5bf0f47797f1e5b8d3ff1e066892c36b7d885dc8d7e116`.

The measured chain statistic sums 2N probabilities of an undesired outcome, reversing the convention for the last pair. With equal angular steps π/(2N) and one contrast V per series, our predicted sum is

$$
I_N=N-V h_N,\qquad
h_N=(1-q)(N-1)+qN\cos\!\left(\frac{\pi}{2N}\right).
$$

At q = 0 even perfect contrast gives a sum of one. At q = 1 the prediction equals the usual quantum result under the same apparatus model. It is an identity built into this choice of directions. A successful fit cannot distinguish the two explanations.

## What the dial means

We scanned 401 equally spaced q values from 0 to 1. We used one q across the three series. Within each series let y be N minus the observed statistic, and W the inverse covariance. For each q we fitted V = (hᵀWy)/(hᵀWh) limited to [0, 1]. We minimized the sum of the three quadratic residual costs. Plotted errors σ enter the covariance as σᵢσⱼρ^|Nᵢ−Nⱼ| with unit diagonal correlation. Different series are treated as independent. The three ρ values are sensitivity assumptions. The figure supplies no pointwise covariance matrix.

| Calibration | ρ | Best q | Grid within Δχ² ≤ 3.841459 | Minimum χ² |
| --- | ---: | ---: | ---: | ---: |
| All 33 | 0 | 1 | 0.9875–1 | 41.50 |
| All 33 | 0.5 | 1 | 0.9825–1 | 60.93 |
| All 33 | 0.9 | 1 | 0.9775–1 | 310.67 |
| 12 short chains | 0 | 1 | 0.9625–1 | 7.37 |
| 12 short chains | 0.5 | 1 | 0.9550–1 | 10.98 |
| 12 short chains | 0.9 | 0.9875 | 0.9325–1 | 46.74 |

The intervals describe a cost difference on a bounded grid. They have no assigned confidence coverage. At ρ = 0.9 the high minimum cost warns against interpreting proximity to the best fit as good agreement. Other candidate lists, dimensions or fallback rules change what q means. The scan cannot measure a universal fraction of shared behaviour.

### Prediction and the conflicting calibrations

The shorter fit uses only N = 2 through 5 in each series. This is a retrospective split of published data. For ρ = 0, q = 1, the root mean square residuals on the 21 longer chains are 0.02582 for Be–Be plus, 0.01692 for Be–Be minus and 0.01876 for Be–Mg. The quantum reference with the same calibration gives the same values. The [saved results](results.json) retain each prediction minus measurement in reading order as `signed`, and that residual divided by the plotted error as `z`. These ratios omit calibration uncertainty.

For a separate diagnostic at q = 1, we require each prediction to lie within two plotted errors. This means V must be between (y − 2σ)/h and (y + 2σ)/h. Be–Be plus at N = 14 needs V ≥ 0.980548, whereas N = 11 needs V ≤ 0.979833. We retain both. They concern different settings. The conflict challenges the common-contrast assumption under this criterion and does not identify a faulty measurement.

## The paired replay

At 45° we used the same two directions in each of two alternative histories. Only the identity of the selector changes. These are counterfactual model records. They cannot both be observed for one physical pair.

| Quantity | Mean | Simulation standard error |
| --- | ---: | ---: |
| Both use the first candidate | 0.500775 | 0.000618 |
| Each picks its own maximum | 0.500252 | 0.000323 |
| A selects for both | 0.707828 | 0.000557 |
| B selects for both | 0.707730 | 0.000552 |
| Paired difference, A minus B | +0.000097 | 0.000344 |
| Index changes | 0.433851 | 0.000300 |
| At least one sign changes | 0.285587 | 0.000115 |

We used eight independent blocks of 262,144 pairs. The standard error is the sample standard deviation of block means divided by √8. The paired difference is computed before averaging. A change of index can preserve both signs. The independent-selection control checks the absolute CHSH value of two on every deterministic four-setting table. The `local` fit in the results refers to the first-candidate rule.

## Reproduction

From the repository root with Python 3.12 and NumPy, run

```sh
python3 -m pip install numpy
python3 -m unittest quantum.particle_love.test_model
python3 -m quantum.particle_love.replay
```

The [tests](test_model.py) check the illustrated pair, a change of index alone, the local bound, the incompatible contrasts, the limiting responses and the calibration split. The [replay](replay.py) checks all six fits, the signed residuals and the simulated records against [results.json](results.json). The archived calculation used numerical angular integration. The replay uses the exact cosine. Absolute tolerances are 0.000001 for costs and 0.00000001 for other floating-point values. It writes `build/particle-love/replay.json`.

Each block uses NumPy’s default generator seeded with [20261220, 211, 3, 2, k] for k from 0 through 7 in batches of 8192 pairs. See [model.py](model.py) for the sampling order. The [PDF source](note.typ) uses Typst 0.14.2 with Noto Serif and Noto Sans. The cover is an AI-generated illustration. The [two replays](replay.svg) and [fit chart](fits.svg) use the saved results.
