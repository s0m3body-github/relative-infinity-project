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

There is a second exact control. Let each detector choose **its own** largest absolute projection. For two projections $x_1,x_2$ with unequal magnitudes, the winning sign is $\mathrm{sgn}(x_1+x_2)$. Both local answers therefore have the signs of projections of the same isotropic sum of two directions. Ties and a vanishing sum have probability zero under continuous sampling. The expected product is again $1-2\theta/\pi$, exactly $1/2$ at 45°. This argument uses two candidates and unbinned projections.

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

### How much of the behaviour could be local?

In the [Elitzur–Popescu–Rohrlich construction (1992)](https://doi.org/10.1016/0375-9601(92)90952-I), consider decompositions of the observed conditional probabilities across the settings,

$$
P=p_L P_{\rm local}+(1-p_L)P_{\rm rest}.
$$

The local content is the largest possible setting-independent local weight. Our ideal sign model supplies one such decomposition with weight $1-q$ on its first-candidate rule. Other local strategies could account for more. Thus the fitted dial alone cannot identify the local content.

A deterministic local table must break at least one link in the chain, since satisfying the first $2N-1$ would violate the final reversed requirement. Mixtures of these tables have $I_N\ge1$. Every other distribution has $I_N\ge0$. Linearity therefore gives $p_L\le I_N$ for **every** such decomposition, without the two-direction assumption. For the ideal model this brackets the maximum local weight between $1-q$ and $\min(1,I_N)$.

[Tan et al., Eqs. (1)–(3)](https://arxiv.org/pdf/1612.01618#page=2) explain this bound and its experimental assumptions. Applying it to data needs a statistical upper limit, appropriate setting choices and control of detector and communication loopholes. The ion measurements allow communication in principle. Their [randomized six-setting analysis](https://arxiv.org/pdf/1612.01618#page=8) is separate from our fit to 33 plotted points. Our grid ranges have no such confidence interpretation.

### Prediction and the conflicting calibrations

The shorter fit uses only N = 2 through 5 in each series. This is a retrospective split of published data. For ρ = 0, q = 1, the root mean square residuals on the 21 longer chains are 0.02582 for Be–Be plus, 0.01692 for Be–Be minus and 0.01876 for Be–Mg. The quantum reference with the same calibration gives the same values. The [saved results](results.json) retain each prediction minus measurement in reading order as `signed`, and that residual divided by the plotted error as `z`. These ratios omit calibration uncertainty.

For a separate diagnostic at q = 1, we require each prediction to lie within two plotted errors. This means V must be between (y − 2σ)/h and (y + 2σ)/h. Be–Be plus at N = 14 needs V ≥ 0.980548, whereas N = 11 needs V ≤ 0.979833. We retain both. They concern different settings. The conflict challenges the common-contrast assumption under this criterion and does not identify a faulty measurement.

### One fixed law on the longer chains

The [retrospective protocol](review-protocol.md) fixes $q=1$ before the new scoring run. All 33 readings had already been studied. We estimate only one contrast per series from lengths 2–5 and score the other 21 observations together. The identical quantum reference gives precisely the same score. The comparison tests transfer of the contrast, so it cannot identify the selector.

Let $t$ denote the four calibration rows, $l$ the longer chains and $C$ the assumed covariance of the full series. With $y=N-I_{\rm obs}$ and the cosine response $h$ above, define

$$
a=\frac{C_{tt}^{-1}h_t}{h_t^\top C_{tt}^{-1}h_t},\qquad
\widehat V=a^\top y_t,\qquad
B=[-h_l a^\top\quad \mathrm{Id}].
$$

The prediction minus observation is $r=By$. Its covariance $BCB^\top$ includes the shared calibration error and both calibration–test cross terms. Even at $\rho=0$, the predicted residuals share uncertainty. Every fitted contrast lies in $[0,1]$ without clipping. Summing $r^\top(BCB^\top)^{-1}r$ over the three series gives the following costs.

| Within-series ρ | Be–Be plus (10) | Be–Be minus (8) | Be–Mg (3) | Total (21) |
| --- | ---: | ---: | ---: | ---: |
| 0, primary | 25.77 | 7.37 | 0.99 | **34.13** |
| 0.5 | 40.66 | 8.75 | 1.43 | 50.85 |
| 0.9 | 216.22 | 36.26 | 14.33 | 266.82 |

Be–Be plus dominates at every assumed correlation. The [predictions, signed residuals and covariance matrices](transfer.json) show how much depends on an unmeasured covariance. Treat these as sensitivity checks. A calibrated probability would require a justified error model. A prospective test would additionally require genuinely unseen data and a frozen prediction protocol.

### Can two receivers use the same choice?

A [three-detector check](../../../../foundations/local_dynamics/entanglement/connectivity/choice/coalition/README.md) fixes the same outcome at A and asks both AB and AC to retain the coordinated 45° correlations. Every individual sign can remain balanced. When B and C compare signs, however, changing A's setting must change a joint event probability by at least 41.42 percentage points for some settings. The copying rule reaches the minimum. The result limits that extension of the model. The two-detector observations and fits above are unchanged.

## The paired replay

At 45° we used the same two directions in each of two alternative histories. Only the identity of the selector changes. These are counterfactual model records. They cannot both be observed for one physical pair.

| Quantity | Original mean | Pair SE | Archived block SE | Fresh 40 million | Supplied 40 million |
| --- | ---: | ---: | ---: | ---: | ---: |
| Both use the first candidate | 0.500775 | 0.000598 | 0.000618 | 0.500173 | 0.500080 |
| Each picks its own maximum | 0.500252 | 0.000598 | 0.000323 | 0.499881 | 0.499967 |
| A selects for both | 0.707828 | 0.000488 | 0.000557 | 0.707164 | 0.707070 |
| B selects for both | 0.707730 | 0.000488 | 0.000552 | 0.707101 | 0.707209 |
| Paired difference, A minus B | +0.000097 | 0.000510 | 0.000344 | +0.000063 | — |
| Index changes | 0.433851 | 0.000342 | 0.000300 | 0.434040 | 0.433859 |
| At least one sign changes | 0.285587 | **0.000312** | 0.000115 | 0.285431 | 0.285329 |

Both SE columns refer to the original 2,097,152 independent simulated pairs. Each pair contributes **one** observation per row, even when replayed. The old estimate divided the sample scatter of eight block means by $\sqrt8$. It has only seven degrees of freedom. We retain it in [the archive](results.json) and use the following plug-in standard errors in the [updated results](pair-errors.json).

* For an indicator of a change, use $\sqrt{\hat p(1-\hat p)/n}$. A change of index can preserve both signs.
* A sign product is ±1, so its mean has SE $\sqrt{(1-\bar X^2)/n}$. The local CHSH control takes values ±2 on every simulated table, giving second moment 4.
* The paired difference $D=X_A-X_B$ is ±2 when exactly one sign flips and zero otherwise. Its SE is $\sqrt{(4\hat p_{\rm xor}-\bar D^2)/n}$. We recover $\hat p_{\rm xor}=2\hat p_{\rm either}-\hat p_A-\hat p_B$ from the original tallies. The new simulation counts product flips directly as a cross-check.

The sign-change estimates below give **one Monte Carlo standard error in percentage points**. The ion measurement errors play no role here.

| Sample | Sign changes | SE (percentage points) | Difference from original in combined SE |
| --- | ---: | ---: | ---: |
| Original, 2,097,152 pairs | 28.5587% | 0.03119 | — |
| Archived Gaussian replay, 4,194,304 pairs | 28.5243% | 0.02205 | −0.90 |
| Reviewer's supplied, rounded, 40 million | 28.5329% | 0.00714 | −0.81 |
| Fresh uniform-height replay, 40 million | 28.5431% | 0.00714 | −0.49 |

The review supplied six rounded means without trial records. Its SE is inferred from the stated size and proportion. Differences assume independent runs and divide by the square root of the sum of their variances. We keep the runs separate. In our [new replay](pair_check.py), 11,417,258 of 40,000,000 pairs changed at least one sign. All four correlations were within 1.27 Monte Carlo standard errors of their exact targets. The `local` fit in the results refers to the first-candidate rule.

A [separate integration](../../diligence/papers/reader.md) over candidate directions at 45° gives 28.539% for a change in at least one sign and 13.679% for a change of the sign product. The integration uses a fixed grid. Its discretization error has yet to be bounded.

## Reproduction

From the repository root with Python 3.12 and NumPy, run

```sh
python3 -m pip install numpy
python3 -m unittest quantum.particle_love.test_model quantum.particle_love.test_review
python3 -m quantum.particle_love.replay
python3 -m quantum.particle_love.transfer
python3 -m quantum.particle_love.pair_check
```

The [tests](test_model.py) check the illustrated pair, a change of index alone, the local bound, the incompatible contrasts, the limiting responses and the calibration split. The [replay](replay.py) checks all six fits, the signed residuals and the simulated records against [results.json](results.json). The archived calculation used numerical angular integration. The replay uses the exact cosine. Absolute tolerances are 0.000001 for costs and 0.00000001 for other floating-point values. It writes `build/particle-love/replay.json`.

The [uncertainty and calibration tests](test_review.py) include a double sign change that leaves the product fixed and changes to assessment data that must leave the forecast fixed. The replay compares the original block diagnostics against the archive and writes the pair SE beside each mean, with block estimates under `block_se`. The [transfer calculation](transfer.py) reproduces `transfer.json`. The additional 40-million-pair run reproduces the `check` object in `pair-errors.json` using [20 fixed streams](review-protocol.md).

Each original block uses NumPy’s default generator seeded with [20261220, 211, 3, 2, k] for k from 0 through 7 in batches of 8192 pairs. See [model.py](model.py) for the sampling order. The [PDF source](note.typ) uses Typst 0.14.2 with Noto Serif and Noto Sans. The cover is an AI-generated illustration. The [two replays](replay.svg) and [fit chart](fits.svg) use the saved results.
