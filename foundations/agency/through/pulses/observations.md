# Does the return score follow reports within N2 sleep?

[Overview](README.md) · [Registered comparison](protocol.md) · [Overlap check](integrity.md) · [Aggregate results](pulsesleep.json) · [Spectral control](pulseband.json)

**The forecast failed its directional test.** After removing both participant identifiers implicated in a file overlap, the score was higher with recalled experience in 17 paired comparisons and lower in 20. The data are compatible with differences in either direction. A change in the score is also possible in a system with no feedback. This is adverse evidence for using the score as a stand-alone indicator of experience.

**Retrospective sensitivity.** With 37 independent untied people the two-sided 5% sign test requires 25 in one direction. For 80% power the underlying directional probability must reach about **72.35%**. The posterior scalp comparison reached 24. It uses a different measurement from the published source reconstruction. See [all participant counts and the derivation](../../validation/README.md). Reusing this cohort or naming the protocol before execution cannot establish blindness.

## What was measured

We applied the [existing sign forecast](../screen.py) unchanged to a different cohort with an explicit report category attached to each recording. The older [propofol comparison](../observations.md) had only two usable within-sedation contrasts under a tentative report linkage. A waking versus sedation difference can reflect many changes besides experience. Here both kinds of report occur following the same nominal sleep stage. No claim is made about awareness of a particular event while asleep.

The input is [Siclari, Baird, Perogamvros, Boly, LaRocque and Tononi, Tononi Serial Awakenings v4](https://doi.org/10.26180/23306054.v4), study 13 of [DREAM](https://www.nature.com/articles/s41467-025-61945-1), via [NEMAR nm001100](https://www.nemar.org/dataset/nm001100) at a [fixed source revision](https://github.com/nemarDatasets/nm001100/tree/5ddef986eb3d52b5351daa9237e95ca2605ecb1c), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We extracted two windows of four scalp channels, preserved their original calibration and computed new aggregate summaries. The data providers have no responsibility for these interpretations.

* All 287 N2 entries under 39 identifiers were read. 124 indicated recalled experience, 56 experience without recall, and 107 no experience. One main and one earlier window failed the signal variability screen. No missing report was converted to a negative. The published proportions, first example label and dataset description were available before scoring.
* At 500 Hz form the left-minus-right frontal and parietal signals from leads 36/224 and 87/153. These approximate F3/F4 and P3/P4 in the [manufacturer's adult HydroCel table](https://www.egi.com/images/HydroCelGSN_10-10.pdf). Use seconds 95–115 of the two-minute files. Split into two halves. Code an increase between consecutive 20 ms block averages as one, everything else as zero.
* Within each half use the preceding two target signs and optionally the other channel's preceding sign. Train counts with half a count per binary outcome on one half and score log loss on the other, then reverse folds. For each direction subtract the gain obtained when the other channel is rotated forward by a quarter of its trace, rounded down, from the gain with aligned data. Take the smaller adjusted gain, in bits per forecast. Negative values are possible. An independent calculation of the block signs in physical units agreed exactly. Scoring each held-out observation separately changed the gains by less than $5\times10^{-16}$ bits.
* Compare category means within the same person, then take the median across persons. Sign tails assume independent balanced signs among non-ties. The median interval inverts binomial tails for independent draws from a continuous distribution with common median. Pooled concordance compares scores of all opposite-label pairs with half ties, including between people. It weights people with more observations more heavily and is descriptive.

## Why the first coverage check failed

The [input index](windows.json) has 287 paths but **282 distinct EDF hashes**. Five file pairs occur under two identifiers. We confirmed the same equivalence classes for the extracted counts and scales in each time window independently. One pair has conflicting experience categories. This identifies an ambiguity in this release. We do not infer which entry is correct, why it is there, or whether the original study had the same issue.

The [original reduction](sleepfirst.json) preserved all rows. Its coverage check caught the overlap. A unit test also used the wrong binomial tail when checking the next narrower interval. We [retained the first version](https://github.com/s0m3body-github/relative-infinity-project/commit/7757016c) and corrected that assertion. The second reduction reproduced all 32 original aggregate contrasts and added the following sensitivities. The exclusions were chosen after the first result.

| Recalled experience minus none | Paired identifiers | Higher | Lower | Median bits | Two-sided sign p |
|---|---:|---:|---:|---:|---:|
| Original, dependence unresolved | 39 | 17 | 22 | −0.000669 | 0.522 |
| Omit either affected identifier, each separately | 38 | 17 | 21 | −0.000599 | 0.627 |
| Omit all ten entries sharing a file | 38 | 17 | 21 | −0.000599 | 0.627 |
| Omit both affected identifiers | 37 | 17 | 20 | −0.000530 | 0.743 |

In the last row there are 115 recalled and 103 no-experience windows. The 95.30% median interval is [−0.003545, +0.003443] bits per forecast. The range of medians after deleting any one additional person is [−0.000600, −0.000494]. Pooled concordance is 0.508. Small or heterogeneous effects remain possible.

## Checks with the same exclusions

| Comparison | Positive / negative / tied | Median difference | Two-sided sign p |
|---|---:|---:|---:|
| Either kind of experience versus none | 18 / 19 / 0 | −0.001920 | 1.000 |
| Experience without recall versus none | 11 / 14 / 0 | −0.002075 | 0.690 |
| Recall versus experience without recall | 13 / 12 / 0 | +0.000140 | 1.000 |
| Original contrast, 40 ms | 17 / 20 / 0 | −0.002299 | 0.743 |
| Earlier window, seconds 35–55 | 23 / 14 / 0 | +0.003227 | 0.188 |
| Reverse the main recordings | 12 / 25 / 0 | −0.001999 | 0.047 |
| Mean sign entropy | 14 / 23 / 0 | −0.000208 | 0.188 |
| Run number alone | 24 / 11 / 2 | +0.667 runs | 0.041 |

These are unadjusted diagnostics in a family of comparisons. The earlier reading changes direction. Even run number has higher pooled concordance (0.568) than the primary score. Time reversal changes the forecasting problem. Neither of the small incidental p values establishes a mechanism. A [deterministic common driver](../screen.py) feeding two disconnected outputs achieves +0.13605 bits on this very score. The mere observation of two-way predictive gain does not establish a causal loop.

## An ordinary EEG comparison on the same recordings

We then [specified a sensitivity check](comparison.md) using the lower posterior slow-wave power reported for dreaming by [Siclari et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5462120/). The original work includes source reconstruction. Here the reading is a scalp difference between two approximate electrode positions. The study populations are related. This comparison explores whether the chosen records contain another signal on the same endpoint.

On each of the same 20 s windows subtract the mean, apply a periodic Hann taper and integrate one-sided power from 1 to 4 Hz, including both endpoints. Direct sums over 61 frequencies agreed with the FFT within $7.3\times10^{-15}$ relative error. Give lower power a higher score by taking the negative base-two log of power in squared microvolts. For the order sensitivity, subtract the least-squares line against run number for each participant and score separately, without labels in the regression. Restrict it to valid trials in the two contrasted categories.

| Main window, recall versus none | Higher / lower / tied | Median difference | Pooled concordance | Sign p |
|---|---:|---:|---:|---:|
| Original forecast | 17 / 20 / 0 | −0.000530 | 0.508 | 0.743 |
| Same forecast after linear adjustment | 21 / 15 / 1 | +0.001070 | 0.521 | 0.405 |
| Frontal slow power score | 19 / 18 / 0 | +0.0407 | 0.531 | 1.000 |
| Posterior slow power score | 24 / 13 / 0 | +0.4693 | 0.580 | 0.099 |
| Posterior score after linear adjustment | 23 / 13 / 1 | +0.1436 | 0.545 | 0.132 |

The [full spectral comparison](pulseband.json) includes a favorable earlier-window adjusted forecast (25 higher, 11 lower, one tie, unadjusted p = 0.029). Its timing and adjustment differ from the primary analysis. Selecting that cell after examining the family would overstate support. Order adjustment can eliminate the entire contrast for a person with just two readings. Run indices need not be evenly spaced in physical time. We cannot separate reporting, recall, temporal drift, common inputs, sleep dynamics and artifacts with this design. We do not interpret a negative report as direct proof of absent experience.

## What about electronic versus biological matter?

A first transduction measurement is possible in either substrate. At 532 nm, [Phan et al.](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.112.213601) report a retinal rod quantum efficiency of 29% ± 4.7 percentage points in isolated Xenopus rods. The [methods](https://arxiv.org/pdf/1308.0670) give a 0.45 pA criterion, loss corrections and the standard error across ten cells. A [silicon avalanche detector study](https://arxiv.org/pdf/2310.09882) reports approximately 3.5% and 6.3% photon detection efficiency at that wavelength at two bias settings. It uses weak optical pulses, dark counts and a different optical path. The quoted operating points do not supply a matched uncertainty budget.

Both examples stop at a detector. Neither measures passage into a later computation. The different sources, coupling losses, thresholds, species and readout definitions preclude a tissue versus processor ranking. A CPU can consume a photon-derived bit or deliberately reject it. A neuron can receive an uncertain signal that dies out before the next computation.

A sharper comparison would record the **same calibrated optical input** at the detector, the first internal gate, a later returning signal and the operation it changes. Predeclare a stable output task, a downstream time window, a private remote intervention and a disconnected replay with matched ordinary frequencies. Match dark and missed events, estimate drift on separate records, and count distinct source events across reused copies. Then report bounds at each boundary, allowing the result that neither loop retains measurable input influence. Replacing the optical input by a matched stored tape tests dependence on the physical source model. Identical ordinary records would leave genuine openness undecided.
