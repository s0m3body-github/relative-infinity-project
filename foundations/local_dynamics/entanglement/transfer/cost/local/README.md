# Which physical change does a detector see?

22 December 2026 · [Scheduler record](runs.md) · [Earlier discrepancy](../results.md) · [Signed receiver pilot](panel-pilot.json) · [Combined evidence](comparison.json)

**A receiver discrepancy can disappear without changing how a connection stores phase.** In the Delft data, the first useful change was to allow the two gates to favor different error directions. To reproduce the two input links too, we had to revisit the model for photon timing and rejection. A single illustrative setting meets the two-width screen for 28 link readings and 42 receiver readings. Its ability to predict withheld measurements depends on how the detectors are calibrated. The storage problem remains open.

These are retrospective reconstructions of the [Hermans et al. experiment](https://arxiv.org/pdf/2110.11373#page=2) using the [released data and notebooks](https://doi.org/10.4121/16645969.v1). The circuit, measurement probabilities and most of the optics are conventional inputs. Hajduch’s proposed local dynamics enter through a possible history of physical changes at Bob. Agreement of the combined predictions alone cannot identify that history or establish an additional spatial connection.

## What moved the predictions

A width is the signed prediction minus the observation, divided by its reported uncertainty. Apply the absolute two-width screen to individual readings. The axes, signs, means and nested windows share trials. Observation errors omit uncertainty in the model and in several calibrations. There is no joint significance or independent count of experiments here.

| Unconditional X | Observed | Original equal errors, residual | Upper bound with perfect visibility | Restored model, residual |
|---|---:|---:|---:|---:|
| 10 ns | 0.74880 ± 0.01331 | −2.98 | 0.71588 | −0.71 |
| 7.5 ns | 0.75759 ± 0.01594 | −2.84 | 0.71613 | −1.02 |

[Original residuals](baseline.json) · [Bounds](limits.json) · [Restored residuals](restored.json) · [Receiver error budget](https://arxiv.org/pdf/2110.11373#page=23)

The [bound](ceiling.py) holds for the specified phase noise, double excitation, timing, detector selection, error totals and equal Pauli directions. Before selection, success and trial masses are bilinear in two real coherence factors in [0,1]. Each interior point is a positive mixture of four corners. Bound the sums of ratios with the [existing positive-denominator enclosure](../joint.py) and apply it also to failures. Perfect visibility alone still misses X. Allowing different directions lifts the exclusion. A looser bound by itself provides no example that works.

The [direction scan](angular.py) keeps the error budgets at 0.12 and 0.14 in the [existing channel convention](../device.py). It varies the probabilities assigned to X, Y and Z at each gate. It always mixes the unnormalized branches before selection. The fit minimizes the largest absolute residual in the 18 long-window readings. On the 48 grid the directions are (15, 0, 33)/48 and (31, 0, 17)/48. With the original count-based timing law and the extra contrast loss assigned to characterization alone, the largest error at 15 ns is 1.285 widths. The 24 shorter-window predictions reach 0.757 widths.

Of 1,500,625 direction pairs, 565,642 meet the long-window screen and 211,343 also transfer. All 5,963 within 0.05 widths of the optimum transfer under these inputs. The optimum constrained to the same distribution at both gates misses a shorter window at 2.15 widths, yet 776 other common distributions pass all windows. Grid counts depend on parameterization. They measure neither probability nor uniqueness. The 15 ns setting uses measured receiver data and has no independent process tomography.

## The photons excluded by the instrument

[Optical inputs](link.py) · [Click reconstruction](sideband.py) · [Adverse click samples](alternatives.json) · [Acquisition dates](../data/observation-dates.csv)

The original 160 settings produced no survivor across the full filtered and unfiltered link table. The primary model overpredicts filtered Alice–Bob fidelity at 7.5 ns by 3.09 widths and underpredicts unfiltered Bob–Charlie fidelity at 15 ns by 2.59 widths. We preserved both discrepancies.

For each link, take the normalized single-click density matrix from the archive optics. Scale both efficiencies by the observed fraction of counts retained at that window. In the main timing model, average exp(−q t²) over the nested count increments, using bin midpoints. Fix q to give squared amplitude 0.90 at 15 ns. A flat amplitude, a linear exponent and the archive interpolation test sensitivity. The archive's 0.95 short-window setting was estimated from the link data. The original two-link scan also compares fixed efficiency. The extra contrast factor g comes from filtered 15 ns fidelity or from the three aligned axes or just the transverse pair. Assign g raised to a common fraction to preparation and the remaining power to link characterization. Only the preparation factor enters the teleportation circuit.

The later example uses an equal mixture of the flat and quadratic-exponent amplitudes, g entirely in characterization and the frozen directions from the 48 grid. This split and the timing mixture are candidate assumptions explored after seeing the original residuals. The same fractions apply on both links and at every detection window. In the [sideband data](sideband/), align each XX and YY sign to its herald, reverse ZZ, average herald signs equally and form (1 + XX + YY − ZZ)/4 with the original ZZ sign. Use the site and pulse histograms as relative weights. With filtered count n and total N, the unfiltered expectation is

    F_all = (n F_filtered + (N − n) F_rejected) / N.

| Link at 15 ns | Histogram clicks | Trials removed | Estimated rejected fidelity | Restored all | Measured all |
|---|---:|---:|---:|---:|---:|
| Alice–Bob | 834 | 785 | 0.2412 | 0.81033 | 0.81002 ± 0.00202 |
| Bob–Charlie | 788 | 1,374 | 0.1627 | 0.80804 | 0.80783 ± 0.00189 |

**The histogram totals and the removed trial counts differ.** The histograms supply relative proportions only. The rejected correlations and pulse composition are assumed transferable across windows. Recombining fidelities also presumes matching basis and herald weights. The exact rejected trial list and joint covariance are unavailable in these inputs. The signed reconstruction retains the triangle sum of component uncertainties separately. Equal component weights, during-only and after-only give worst link errors of 0.83, 1.64 and 1.81 widths. The nominal result is 0.73. These tests transfer the same measured inputs and cover alternative mixtures without identifying their true weights.

## Does one part of the detector predict the rest?

The [completed verification](verified.json) tested 900 settings. Requiring all four photon weight controls and both fine grids left **6** settings after calibrating on the six states, **1** after the Bell outcomes, **51** after the unconditional axes and **63** after the full long-window panel. **None transferred under all four calibration procedures.** Each procedure refits the same apparatus. The result shows sensitivity to how we estimate its response. It leaves open whether a single fixed response could meet all intervals. The illustrative joint fit and the protected spin failure remain useful controls.

The [panel test](validation.py) refits the two directional distributions at 15 ns from a single group, with the half timing mixture and the same link settings. All other receiver values stay outside the fit. The 72 grid gives the following [pilot](panel-pilot.json).

| Calibration panel | Largest calibration error | Largest reserved error |
|---|---:|---:|
| Six selected states | 1.152 | 2.268 |
| Four Bell outcomes | 1.112 | 3.992 |
| Three unconditional axes | 0.118 | 1.610 |
| All 18 long-window readings | 1.284 | 1.016 |

The unconditional fit leaves 39 readings, including outcome 01 at −1.40 widths. It uses four free direction weights for three axes. Its optimum is underdetermined and one distribution is at a vertex. The six-state fit misses unconditional X at 10 and 7.5 ns. A single failing optimum cannot rule out every distribution. The full comparison keeps those counterexamples, checks all grids and counts admissible solutions. Results for different calibration panels use distinct fits. Never assemble a single success by picking a different fit per target.

## The stored spin still tests local dynamics

[Phase model](exchange.py) · [Amplitude calibration](amplitude.py) · [Storage results](storage.json) · [Memory experiment](https://arxiv.org/pdf/2110.11373#page=19)

A local store has a two-component Gaussian state. One step rotates and attenuates the old state by a complex factor z and adds independent noise of scale √(1 − |z|²). A nonnegative mixture includes stationary, independent and damped rotating components. For n slots, B = Σ zʲ from j = 0 to n−1. The sum variance is n + 2 Re[z(n − B)/(1 − z)], with n² at z = 1. Adjacent spans have covariance Re[z₂ B₁ B₂]. A protective pulse reverses the second phase contribution. Compare the single unprotected span to a two-span alternative. The Gaussian contrast is exp(−variance/2). Gamma mixtures of trial variance test two heavier tails.

Fit both idle preparations, then use the protected active readings at 1, 250, 500 and 750 attempts for one response parameter. Keep later protected and all unprotected readings for prediction. Reverse and interleaved fits retain 1,000, 3,500 and 5,000. The original weighted log fit fails idle calibration. Direct nonnegative amplitude fitting reduces the primary maximum idle error from 11.86 to 1.81 widths. It assumes isotropic Gaussian component noise in the displayed length. Raw lengths, alternative width interpretations and shared-error assumptions remain live. The 192 perturbations estimate calibration sensitivity conditional on these choices.

* An independent phase kick meets all unprotected central cuts, yet predicts 0.189 against 0.407 ± 0.039 at 5,000 protected attempts. Its 95% calibration range is 0.126–0.282. This remains a miss.
* Faster decorrelation on both spans reaches a mean absolute protected error of 1.02 widths while the unprotected mean rises to 11.85. It misses 14 unprotected centres. A common slowing has its optimum at zero in the primary fit.
* No tested setting jointly covers idle and both active transverse sets at their central predictions. Some calibration envelopes overlap all transverse bands. A phase-only law also leaves Z unchanged, giving a 2.85-width discrepancy at 2,000 protected attempts under the primary errors. Different preparation or readout could change this comparison.

The next discriminating measurement is a signed population and phase trajectory on the same protected and unprotected spins. First check whether the archived state-resolved populations support a common correction for preparation and readout. A detector repair alone cannot explain a protected spin returning more strongly after a long active sequence.

## What repeated use would reveal

The [loop calculation](loop.py) is a hypothetical consistency check. A new remote choice x changes the mean first spin to V x h, where h is a fair orientation. The next two settings are fixed. Fresh orientations give zero pair and triple signals. Retaining the first gives signed pair contrast V²ρ. Closing the third orientation with the product of the first two gives zero pair contrast but triple contrast V³ρ. A local ring of n probes with firing probability p + α times the adjacent orientation product gives a first-spin and all-probe contrast V(2α)ⁿ. Removing one probe cancels this term. Reuse can still reveal the choice through the spins alone.

The primary triple contrast is +0.08458 analytically and +0.08407 in 2,097,152 trials. All 480 worker outputs passed the signed simulation checks after pairing seeds. The visibility scale comes from the earlier optical calculation. This is a counterexample to checking only individual or paired local records. The coupling and reuse rules are hypothetical. There is no observation of an early message or direct hidden connection here.
