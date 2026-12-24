# What the seven Stanford studies tell us

23 December 2026 · [Studies, revisions and collection](runs.md) · [Retrospective checks](review.md) · [Original protocol](../protocol.md) · [Earlier balance study](../balance/README.md)

**Follow-up** · [Launch timing inferred from the height labels, magnetic tests and coherent imaging](flight.md) · [Queue and checks](flight-runs.md)

**Find the separation of the two atomic clouds at the first splitter.** A larger separation can bring the disputed phase inside its original error band. The other five heights did not independently select that explanation. A laser setting that changes when the tungsten is removed can also move the result across the threshold. Neither change is established by the archived runs.

## What was measured

In the [Stanford tungsten experiment](https://par.nsf.gov/servlets/purl/10340035N) atoms accumulate phase on two paths. The local calculation integrates the potential of the finite sector along each path. The laser and camera determine which atoms contribute to the fringe. The instrument compares two clouds with the sector installed and removed. These three steps can be tested separately.

The [archive](https://doi.org/10.7910/DVN/O9IS7Y) gives nine triples at six heights. Keep the two narrow readings already multiplied by 13. Subtract the mean of the narrow readings from the wide one **within each run**, then pool by height. The 24 comparisons include derived quantities. They are correlated. The signed errors below are prediction minus observation divided by the original combined statistical and placement error for each calculation.

* The calibrated reference passes 22 of 24. The corrected local calculation passes 21. Both miss the +4.31 cm upper and subtracted readings. Both keep all six wide readings. The [zero-width controls](limit_results.json) reproduce the four earlier phase calculations to within 6.2 × 10⁻¹² archive rad.
* The extra miss is the upper narrow channel at +8.95 cm. The observation is +0.244850 ± 0.038608 statistical archive rad. The reference gives +0.290894 with placement error 0.018535 (+1.075 combined errors). The local calculation gives +0.355177 with placement error 0.027018 (+2.341). Keep the original errors fixed in all comparisons below.

## Which change moved the phase?

[Timing study](steer.md) · [Full responses](steer_results.json) · [Held-out height](review_steer.json) · [Paired checks](isolate_results.json) · [Calculation](isolate.py)

On the surveyed axis, with no added trigger or launch velocity shift, 81 of 148 timing and trajectory choices retained the reference successes at the five lower heights. Only one also retained all 22 reference successes. None passed all 24. This excludes 37 controls built from simulated phase traces. For the 37 choices with 24 cm specified at the splitter the smallest worst error was 2.224.

To check transfer, omit **both** +8.95 cm runs and every quantity computed from them. Minimize the largest absolute error on the reference successes at the remaining heights. Both tied choices predict +0.355177, again +2.341 errors. Omitting the derived differences gives the same answer. The choices tied using wide readings alone predict +0.339347 to +0.438843, above the original upper endpoint +0.339096. This was a retrospective check on a grid built with the discrepancy known.

The one successful timing choice interpreted 24 cm as the separation **before** braking. During 27 opposing transfers with 2.5 ms spacing the clouds continue to separate. The model then starts the interferometer with 26.2244 cm between them. The narrow midpoint follows the wide arm. To separate the causes, vary the starting separation and the subsequent kick spacing independently, keeping the wide maximum fixed. The zero-spacing limit is a mathematical control. A finer time integration with direct radial integration reproduced the three original settings within 0.000002 error units.

| Splitter separation | Later spacing | Upper phase at +8.95 cm, archive rad | Signed errors | Worst absolute error among 22 |
|---|---:|---:|---:|---:|
| 24 cm | 0 ms | +0.355177 | +2.341 | 2.341 |
| 24 cm | 2.5 ms | +0.353725 | +2.310 | 2.310 |
| 26.2244 cm | 0 ms | +0.320154 | +1.598 | 1.946 |
| 26.2244 cm | 2.5 ms | +0.318569 | +1.564 | 1.961 |

The separation alone accounts for most of the shift. The third row is an additional diagnostic outside the original linked timing grid. In the last row the restrictive reading moves to the upper channel at −11.14 cm (−1.961). Both +4.31 cm discrepancies remain.

A separate test lets the source occupy **one** common position within the surveyed 5 mm ball. At a selected position use statistical errors alone to avoid spending the placement allowance twice. Across the tested positions the smallest worst error among the 22 was 2.217 without a trigger or velocity shift, 2.083 with the wider shared search and 2.130 when shifting just the second +8.95 cm run. These are grid minima.

## Why the two repeats matter

| +8.95 cm upper run | Observed archive rad | Interval at two statistical errors |
|---|---:|---:|
| 1 | +0.401289 ± 0.060001 | [0.281287, 0.521290] |
| 2 | +0.134307 ± 0.050437 | [0.033432, 0.235181] |

The intervals are separated by 0.046107 archive rad. **Any single prediction at that height misses at least one of these two statistical intervals**, including the reference. The fitted 26.2244 cm trajectory still misses the second run by +3.653 statistical errors. Inferring a gain and offset from wide and lower alone leaves +2.125 errors under the independent noise assumption. This diagnostic can reflect scatter or a change between runs. Keep both runs and the original pooled criterion.

## Which alternatives survived?

* [Moving clouds](cloud.md) gave +0.355178 in the ordinary launch model. No [stable on-axis case](review_cloud.json) among 138 retained all 22. Of 1,344 cases across geometries, 33 exceeded the 0.001 archive rad difference allowed between scrambles or resolutions. Seven of those looked successful before that check. The [original flags](cloud_results.json) are retained.
* [Coupled laser and gravity](coupled.md) gave [two on-axis examples in 2,056](review_coupled.json) retaining the 22, and none retaining all 24. With unchanged detuning between source states the result was 0 of 1,286, including 0 of 315 at resonance. Selecting on the other five heights gave +0.347971 (+2.188). Across 10,234 usable settings including displaced sources, the best common-position score with statistical errors alone was 2.300. Of the [original optical trials](coupled_results.json), ten lacked a resolved fringe and 12,168 of 28,790 resolved trials exceeded the numerical difference threshold. The 0.01 minimum coherent amplitude is a sensitivity assumption.
* Both optical examples used one second of expansion, 1 ms kicks, a centred 20 mm beam, an open camera and either one or two selection pulses. In the [paired example](isolate_results.json), changing both source states to −2 mm/s detuning moved the upper prediction from +0.356489 to +0.341368 (+2.048). Resetting **only the near cloud with the source removed** to resonance gave +0.333932 (+1.890). That final change adds the same −0.572 mrad in physical phase to **both** narrow readings at every height. This offers an independent check using source-state logs. The subtracted +4.31 cm reading still fails.
* [Six smooth changes to the static force](shapes.md) gave [no joint solution](shapes_results.json) on the tested grids. Each candidate had to keep the 22 Stanford successes, Florence and both Tu torsion calibrations with one strength allowed by Maryland and Hanford. This limits those particular radial responses.

## An independent check of the detector model

The [earlier single fountain](../../selection/count.md) used 1.04 s half-flights, compared with 0.82 s for the tungsten experiment. It can challenge a proposed detection mechanism. Its fitted parameters cannot calibrate the later experiment directly.

In the [illumination study](fountain.md) none of [15,120 settings](review_fountain.json) retained the six count and delay readings explained by the printed curves. At the measured central loss length of 75 recoils and within the nominal curvature range, 90 choices retained the four counts, 18 retained the two widths and none retained both sets. The best worst error in this subset is +4.043 at 90 recoils. The model predicts 8.872 µs against 5.876 ± 0.741 µs. A calculated envelope crossing and a fitted Gaussian width can differ. The [full study](fountain_results.json) retains all 13 comparisons.

Allowing [missed transfers to rejoin the detected momenta](reentry.md) makes the count problem worse. At 90 recoils and loss length 75, the [216 comparisons](review_reentry.json) give these lower limits on the grid. The minima need not occur at the same setting.

| Observable | Measured | Smallest prediction with all coherent returns |
|---|---:|---:|
| Count relative to two recoils | 0.06632 ± 0.00998 | 0.15351 |
| Fringe visibility | 0.2850 ± 0.0400 | 0.95316 |

Even the stronger loss at 55 recoils leaves at least 0.10019. In a matched example at 75, accepting the returns changes count from 0.15044 to 0.15520 and visibility from 0.999997 to 0.96727. The [corrected calculation](reentry_results.json) accepts final momenta anywhere. The actual spatial mask and phase history could change the result.

## Next discriminating check

Recover cloud positions at the first pulse, the braking and interferometer time sequences, source switching, reversal order and detuning for each repeat if available. Fix those inputs independently of the disputed phase. Use the same spatial acceptance and pulse history to predict counts, visibility and delay within each experiment, then test the signed phases. The nine triples alone do not identify those inputs. The [registered regression](../balance/regression.json) remains the previous one with 980 tests and 52 open entries in each preparation. No registered law or parity credit changed.
