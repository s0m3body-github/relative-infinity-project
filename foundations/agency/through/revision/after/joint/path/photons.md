# Could unequal collection explain the photon discrepancy?

[Earlier common-source check](../photons.md) · [Data](../foletto.csv) · [Gain analysis](imbalance.json) · [Local transmission analysis](transmission.json)

Foletto et al. [measured separate combinations of settings and outcomes in successive exposures](https://arxiv.org/pdf/1906.07412v2#page=4). [Table IV](https://arxiv.org/pdf/1906.07412v2#page=7) contains nine CHSH scores and sixteen entanglement witnesses across 21 histories. Keep the two-error rectangles plus 0.005 central rounding, the 99% and 98% source visibility controls, the accumulated distant rotations and all earlier signed discrepancies. The earlier conclusion held for ideal filters and a common input. Here we relax uniform collection. The apparatus did not implement the private switch.

## A necessary ratio for every common state

Suppose a single signed correlation has ideal mean $u$ and the largest of the four sign-pair collection efficiencies is at most $G$ times the smallest. All efficiencies are positive. Allow different ratios between settings and histories. The extremal observed means are $T_{1/G}(u)$ and $T_G(u)$, where

$$
T_G(u)=\frac{G(1+u)-(1-u)}{G(1+u)+(1-u)}.
$$

Put maximum efficiency on either product sign and minimum on its opposite. Absolute efficiency cancels. For CHSH include the minus sign of the fourth correlation before averaging. A witness $W$ instead constrains $1-W$, a sum of two correlations. Since $T_G$ is concave for $G\ge1$ and the reciprocal version convex, an observed sum in $[l,h]$ requires the unweighted ideal sum to lie in

$$
[nT_{1/G}(l/n),\ nT_G(h/n)]
$$

for $n=4$ or $2$ respectively. This is a necessary relaxation. Multiplying by the path probability gives the [earlier linear constraints](../photons.md#eliminating-every-common-input-under-the-stated-filters) for the unknown input.

With the two calibration bands retained, [a nonnegative sum](imbalance.json) still excludes every stationary two-qubit input at $G=1.2024154663$ rounded down. The proof uses the X+Z− and X−Z− witnesses, both source lower bounds and positivity of one X pair probability. With both calibrations omitted, a different sum still excludes $G=1.0116958618$. Larger ratios need not suffice. The optimizer searches for an exclusion. Failure to find one gives no source reconstruction.

## What can be fitted

On the specific calibrated Pauli source from the [previous study](../optics.py), giving the two product signs different weights can fit all bands with maximum ratio **1.510922**. The allowed gains were chosen after reading the observations. The limiting history X−Z− has $W=-0.68\pm0.02$. Its allowed $1-W$ range is 1.635 to 1.725. The calibrated prediction is 1.810887. A positive-to-negative product gain of 0.661848 brings it to the upper endpoint. The [full record](imbalance.json) keeps the direction and size of each adjustment.

A preference for a coincidence can require information from both stations. As a stricter control, let the relative gains for local positive outcomes be $a,b$ with local negative gains set to one. Each lies between $1/G$ and $G$. On the modeled sign table $p$, the new correlation becomes

$$
\frac{p_{--}-b p_{-+}-a p_{+-}+ab p_{++}}
{p_{--}+b p_{-+}+a p_{+-}+ab p_{++}} .
$$

At each fixed value of one gain this is fractional linear in the other, so the four corners bound the result. The analysis allows independent settings for each combination of measurement choices and histories, including changing gains on the two stations between exposures. It does not imply a common stationary detector model. The [direct sign propagation](transmission.py) sums the appropriate extrema and bisects the inverse ratio. Intermediate sums are attainable by continuity.

| Freedom on the calibrated example | Result across all 25 readings |
|---|---|
| Gains only on the first station | Insufficient even with unlimited contrast |
| Gains only on the distant station | Insufficient even with unlimited contrast |
| Independently factored gains on both arms | A common limit of 2.483439 per arm suffices |
| Direct preference for a sign product | A common limit of 1.510922 per pair suffices |

At X−Z− the two model products are 0.980000 and 0.830887. Even conditioning on just one sign on the first arm cannot lower their sum. The lowest value by changing only the second arm is 1.764800. This explains the two single-arm exclusions on this source.

The four rounded angles for the positive and negative final X outcomes were independently moved by −0.005, 0 or +0.005 radians. All 81 combinations gave the same limiting results. Those settings do not enter X−Z−. These discrete changes hold the other settings fixed and are separate from the [continuous shared-angle test](../photons.md#checking-all-intermediate-settings). They do not model general drift.

The useful acquisition would interleave swapped detector assignments and known calibration states in both sign orders. Retain all time-stamped coincidences, singles, exposure durations and heralds. The ratios above are conditional requirements, with no measured assignment to the actual apparatus. They say nothing about the origin of indeterminacy.
