# Can we apply the repeat estimate to a sleeping brain?

[Registered check](screen.md) · [Results](loopturns.json) · [Follow-up question](spectrum.md) · [Fitted control](loopspectrum.json) · [Overview](README.md)

**The observation model fails on the tested voltage signs.** At a spacing of two signs, the fraction of triples that went up, down, up or down, up, down was 30.94%. The model permits at most 25% in expectation. All 37 retained identifiers exceeded 25% at this spacing. The spacing was selected for description after scoring all registered gaps. This is a reason to withhold an entropy interpretation. It says nothing about whether an individual experienced a dream.

## What was challenged

In the [repeat model](reset.md), a hidden configuration fixes the probability of one. Returns are independent given that configuration until a reset replaces it by a new independent draw from the same population. The reset process is independent of the readings. It may make measurements less repeatable.

Pick a triple of times in advance. Condition on the earlier history, the current configuration and on which gaps contain at least one reset. With no reset the chance of either alternating triple is $p(1-p)$. With a reset only in the second gap, the first two have probability $p(1-p)$ of the required ordered pair whichever value the third takes. With a reset only in the first gap, apply the same reasoning to the last two given their new configuration. With resets in both gaps the last two are independent with the same marginal $m$, giving $m(1-m)$ whichever symbol came first. Every case is bounded by $1/4$. The proof allows an arbitrary distribution for the first configuration of each triple. History-dependent resetting, different laws for successive fresh states or correlated emissions could break it.

This supplies a check even before the investigator knows the response probabilities. It cannot certify the model. In particular a fresh fair coin and a fully renewed stored bit pass the same check.

## Measurement and error control

We reused [Siclari, Baird, Perogamvros, Boly, LaRocque and Tononi, Tononi Serial Awakenings v4](https://doi.org/10.26180/23306054.v4), via [NEMAR nm001100](https://www.nemar.org/dataset/nm001100) at the [previously fixed revision](https://github.com/nemarDatasets/nm001100/tree/5ddef986eb3d52b5351daa9237e95ca2605ecb1c), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original providers have no responsibility for these additional analyses. These are exploratory tests on a previously examined dataset. The report field was unused. The [earlier report comparison](../pulses/observations.md) failed its directional test and is unchanged.

* Read both 20 s windows starting at seconds 35 and 95. At 500 Hz form the two lead differences 36 minus 224 and 87 minus 153, using each recording's physical calibration. Within each 10 s half, compare consecutive means of 10 or 20 samples. A strictly positive increase gives one. Retain ties and flat recordings. No continuity is assumed between halves.
* Of 287 N2 records, the primary analysis retains 275 after excluding both identifiers affected by the [earlier file overlap](../pulses/integrity.md). Each identifier has equal weight and each recording has equal weight within identifier. No subject labels or individual traces are published here.
* At gap $k$, use triples $(i,i+k,i+2k)$ at stride $2k+1$ for any one starting residue. If $a$ of $n$ triples alternate, the product for a fixed alternative $b>1/4$ is
  $$(4b)^a[4(1-b)/3]^{n-a}.$$
  Each successive factor has conditional expectation at most one under the null because the triples in this product are disjoint in time. Thus the product also has expectation at most one.
* Average these products over the six [specified alternatives](screen.md), then over residues, halves, the two lead pairs, widths, windows and gaps in each family, with the recording weights above. Arithmetic averaging preserves the expectation bound even with dependence. Apply the same averaging to the observed proportions. The statistic tests the entire model, including its timing assumptions. It is not the likelihood of an individual or a posterior probability.
* Require 40 for either of two families. Markov's inequality and a union bound give at most 0.05 probability of any rejection under the joint null, conditional on sampling, fixed weights and the model holding in the included windows. This mathematical guarantee does not correct for exploratory reuse of the archive.

| Spacing in signs | Mean alternation rate | Mean test product | Including both excluded IDs |
|---|---:|---:|---:|
| Gaps 2 through 12 | 25.899% | 544,090,419 | 516,188,371 |
| Gap 1, shared block | 22.686% | 7,591,633 | 7,202,318 |

The second row illustrates why averaging the product differs from testing the overall average rate. Some windows have sustained excesses despite a low overall rate. Even independent continuous block levels give an alternation rate of $10/24$ for three successive differences, since ten of the 24 orders of four distinct levels alternate. With disjoint pairs, independence gives $1/4$. The [tests](test_turns.py) enumerate both controls.

## Is this just one unusual record?

In the spaced family the largest identifier contributed 83.36% of the mean product. Removing it still leaves 93,030,561. Across identifiers 28 of 37 individually exceeded 40. These are sensitivity checks, with no individual significance claim. The median identifier's rate at the selected gap of two was 31.12%.

One deterministic sequence already suffices to violate the null. Repeat two positive and two negative steps forever. Every triple at gap two alternates. The pattern needs no fresh choices.

As a second control, use the actual unthresholded block differences in a half-window. Center them, apply circular shifts and use the normalized dot products $r_2,r_4$ as correlations. This is an admissible covariance because the shifted vectors form a Gram matrix. A centered Gaussian with those correlations predicts

$$
P(\mathrm{alternate})=\frac{\arccos r_2-\tfrac12\arccos r_4}{\pi}.
$$

For two projections of a rotationally symmetric Gaussian the sign mismatch probability is the angle divided by $\pi$. For a triple, the two consecutive mismatch indicators sum to the endpoint mismatch plus twice the alternation indicator. For constant differences we assign zero. No Gaussian draws or nonlinear fitting are needed.

| Block length | Actual | Fitted Gaussian | Actual minus fit | Mean absolute difference from 25% | Mean absolute fit error |
|---|---:|---:|---:|---:|---:|
| 20 ms | 34.19% | 36.37% | −2.18 pp | 9.45 pp | 3.41 pp |
| 40 ms | 27.69% | 26.95% | +0.75 pp | 4.75 pp | 2.84 pp |

Absolute differences are taken in individual halves before averaging. A quarter is a ceiling for the renewal model, not its point forecast. Closing the sign series changes the mean absolute rate by 0.19 and 0.35 percentage points respectively. Zero differences account for 1.27% and 0.46%. Counting triples equally instead of by starting residue changes the reported means by less than $2\times10^{-17}$.

The Gaussian comparison uses correlations fitted on the very same signals. It illustrates how a substantial effect can follow from ordinary time dependence. It offers no independent prediction of subjective reports. A new measurement needs an identified physical input, a traceable route, controls for filtering and recovery, and a fresh sample for any report comparison.
