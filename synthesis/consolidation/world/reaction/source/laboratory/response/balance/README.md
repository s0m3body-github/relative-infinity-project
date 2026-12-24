# Can the same gravity explain an atom phase and a swinging balance?

23 December 2026 · [Original discrepancy](../README.md) · [Data, jobs and replay](runs.md) · [Individual parity](../../../../../../../relativity/individual/README.md) · [Follow-up on separation, repeats and detection](../crossing/README.md)

**A common positive spread of the gravitational response cannot repair Stanford's upper phase at +8.95 cm while retaining either Tu balance calibration.** This result allows arbitrary overall strength. It covers spherical spreads through 1.024 m, the two finite apparatus calculations, the corrected arm trajectories and the original two-error comparison. The balance reconstruction improved. The registered phase still fails.

## Why measure torque?

In the [local proposal](../../../../../../../../foundations/five_dimensional_model/five_dimensional_process_model.md) each region holds a finite amount of matter and exchanges influences with its neighbours. We test one possible static limit. Each piece of a surveyed solid distributes its gravitational response over spherical shells with common nonnegative weights. An atom accumulates a phase from potential work on its two paths. The torsion pendulum records how the restoring torque changes when the source balls move. The detectors sample different derivatives of the same potential. A single strength must apply to steel, glass, tungsten and rubidium.

The [previous atom fit](../README.md#what-changes-if-we-allow-a-fit) assigned weights 0.887404 and 0.147086 at radii 53.672 and 113.487 mm. It kept the 22 Stanford reference successes and the transferred Florence reading. Carrying these weights unchanged to the two [Tu et al. experiments](https://doi.org/10.1103/PhysRevD.82.022001) gives only **0.284016 and 0.285942** of the ordinary spring per inertia, against measurements close to unity. Collapsing the steel balls to their centres would give 0.248134 and 0.249977 in the corresponding bare-prism control. The finite extent of a ball matters when a shell intersects it. See [derivation and inputs](tu.md) and [initial results](tu_results.json).

## Eliminate the free strength

Let S be the predicted Stanford phase in archive radians and T the ratio of modified to ordinary torsional stiffness for the same pendulum. For each single spread at unit strength we tested S ≥ 0.350 T. Every nonnegative sum or integral of those responses inherits the inequality, including mixtures whose weights do not sum to one. This argument uses neither Florence nor a distant force calibration.

The [Stanford archive](https://doi.org/10.7910/DVN/O9IS7Y) gives +0.244850 ± 0.038608 statistical for this pooled narrow phase, with the factor of 13 already applied. The corrected calculation gives +0.355177 with placement error 0.027018, or +2.341 combined errors. The published band midpoint is +0.290894 with its own placement error 0.018535, or +1.075. Keep the original local upper endpoint **0.3390962**. The first and second balance calibrations require T at least 0.99994755 and 0.99993256, respectively, in the calculation normalized at zero spread. Either requires S above 0.349976. The gap exceeds **0.01088 archive rad** in that calculation.

| Spread radius in mm | Stanford lower bound | Balance I upper bound | Balance II upper bound |
|---|---:|---:|---:|
| 0–68 | 0.35517670 | 1.00003928 | 1.00003880 |
| 68–80 | 0.33939750 | 0.04750161 | 0.04905479 |
| 80–160 | 0.12235365 | 0.00001424 | 0.00001425 |
| 160–1024 | 0.00056272 | 0 | 0 |

The table uses the finer **mounted** calculation with outward rounding. [The interval argument](bound.md) controls interpolation between knots using the signed angular curvature of the distributed source and convexity in inverse radius for the phase. [The initial surface calculation](bound_results.json) retains both meshes, the bare and level controls and a 3 mrad swing. The coast and fixed-height histories also exclude the mixture at the weaker slope 0.340. The incorrect incoming drift evades the test. The slope and breakpoints were chosen after seeing the discrepancy. These are conditional inequalities for fixed quadratures. Mesh convergence and floating-point allowances do not certify every apparatus or integration error.

## Fix the pendulum calculation

The first calculation used the printed inertia with only the prism, coating and chips contributing torque. Its unsmoothed coefficients exceeded Table IV by +41.61 and +42.00 ppm. We [calculated both quantities from one assembly](assembly.md), including the clamp, ferrule, mirror and glue. We used the horizontal mass centre for the rotation axis and retained the measured height of the prism. The absolute coefficient was never normalized to the reported result.

| Campaign | Table IV | Reconstructed | Relative discrepancy | Predicted minus observed frequency contrast in 10⁻⁶ s⁻² |
|---|---:|---:|---:|---:|
| I | 25202.85 | 25202.90615 | +2.228 ppm | −0.00000479 |
| II | 25066.58 | 25066.62327 | +1.726 ppm | +0.00000862 |

The predicted ratio is 1.00543683 against 1.00544487 ± 0.00002988 assuming independent statistical errors. It cancels the shared strength and common correction. The computed inertias themselves exceed the separately printed value by 39.06 and 39.93 ppm. Mounting conventions, coating and density remain sources of uncertainty. Agreement of the coefficients does not identify a unique assembly.

[Order four to eight](assembly_results.json) moved the main coefficients by 0.0291 and 0.0286 ppm, above the 0.001 ppm target. [Orders twelve and sixteen](mounted_results.json) repeat the volume integral with 64,000 and 128,000 radius cells to 160 mm. All fourteen configurations reached order twelve. The main, level and alternative mass conventions reached sixteen. The largest subsequent change in the unsmoothed coefficient was 0.000134 ppm and in the two-shell ratio it was below 0.00000035. Using the full absolute mechanical coefficients still leaves gaps above 0.01087 rad for both published calibrations and above 0.01067 rad with the period reductions below. Even the least restrictive tested control leaves over 0.01018 rad.

## A discrepancy before any force calculation

[Tables VI–VIII and Figs. 42–43](https://mctoon.net/wp-content/uploads/2019/12/new-determination-of-the-gravitational-constant-g-with-time-of-swing-method.pdf#page=29) · [54 periods](periods.csv) · [Independent check](tables.md) · [Results](tables_results.json)

Two implementations of the time interpolation in Eqs. 51–52 and the empty-table subtraction give these results in 10⁻⁶ s⁻². The enclosures allow for printed precision and ten seconds of timestamp uncertainty. They cover neither statistical uncertainty nor undocumented processing.

| Campaign | Table VIII | Reconstructed | Printing and time enclosure |
|---|---:|---:|---:|
| I | 1.682245(31) | 1.682290534 | 1.68228008–1.68230098 |
| II | 1.673135(39) | 1.672155715 | 1.67214525–1.67216618 |

The eight empty-table settings in I have opposite labels in Fig. 42. Swapping them gives 1.68226125. The other 46 labels agree. All plotted periods agree with the corresponding tabulated values within 77 µs. In II the 20 October 2008 point is 9.531 ms above its same-setting trend. Both the figure and the table support that period. Omitting it gives 1.67329987 for the loaded sequence. Keeping only the final four pairs gives 1.67340543, close to the printed loaded 1.673407. Those choices were made after seeing the answer. We retained every row.

The published contrasts with the stated corrections give G of 6.673524 and 6.673467 against 6.67352(19) and 6.67346(21), in units of 10⁻¹¹ m³ kg⁻¹ s⁻². The unresolved step is the reduction from the processed periods to the contrasts. The discrepancy does not establish an error in the original experiment. Neither the period reconstruction nor the derived G is an independent additional measurement.

## Withhold one channel in each Stanford run

[Experiment](https://par.nsf.gov/servlets/purl/10340035N#page=2) · [Calibration model](switch.md) · [Nine triples and forecasts](switch_results.json)

If a run shares a gain and a source-switch phase offset, its wide and lower measurements fix both without looking at the upper channel. With nominal trajectories held fixed, propagate both control errors and the upper error assuming independent noise. Eight of nine upper forecasts are then within two errors for the corrected calculation and nine for the reference midpoint. These are conditional forecasts. The pooled measurements had already informed the investigation.

| +8.95 cm run | Measured upper | Corrected forecast | Signed errors | Reference forecast | Signed errors |
|---|---:|---:|---:|---:|---:|
| First | +0.401289 ± 0.060001 | +0.342398 | −0.558 | +0.243170 | −1.557 |
| Second | +0.134307 ± 0.050437 | +0.346372 | +2.289 | +0.262969 | +1.468 |

The second corrected residual is +0.212066 with propagated control error 0.077693 and combined statistical error 0.092629. The configurations use separate shots. Their covariance is unavailable. Fitting all 27 individual readings to independent statistical rectangles gives a smallest worst residual of 2.712 errors with one gain and offset, 2.206 with varying gains, 2.496 with varying offsets and 1.333 with both varying. The reference gives 2.695, 2.051, 2.497 and 0.947. Allowing both to vary can accommodate the readings. Neither experiment independently supplies these fitted parameters. The original six wide passes, both shared +4.31 cm failures and the +8.95 cm upper failure remain in force.

## Other explanations and next test

* [Distant controls](exterior.md) give an independent scale check. The [Maryland gradient](https://physics.umd.edu/studinfo/courses/Phys798g/Paik07/Paik_PRL93.pdf#page=4) permits at most 1.032118 in the full model against the previous atom requirement of at least 1.034481. The authors' alternative permits 1.06312. For spreads up to 0.843536 m the [Hanford rotor](https://arxiv.org/pdf/2107.00141) gives upper limits of 1.028704 from force and 1.009216 from optical transfer. The largest joint limit over 27 survey variants is 1.019559. [Readings and controls](exterior_results.json)
* A force that weakens and strengthens in different distance bands can remain attractive. A fitted example with maximum change 4.767% retains the reference successes, transferred Florence and both balance intervals on the original inversion grid. It still misses the two shared +4.31 cm readings. No independent calibration picked that profile. The exclusion applies only to the common nonnegative shell model over the stated range.
* Next investigate the second +8.95 cm upper configuration. Use source state and fringe reversal, effective pulse times and launch heights to test a change between runs before pooling. The published triples lack the individual shots and reversal weights. Keep the first repeat, all other heights, population controls and independent reference bands fixed. Avoid inferring a new gravity parameter from an unmeasured detector change.
