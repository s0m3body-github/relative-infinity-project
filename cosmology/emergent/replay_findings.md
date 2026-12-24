# Can redshift survive when two clocks agree more closely?

**Completed follow-up.** The [whole-ring comparison](signed_full.json) now reaches 32×. The [128× apparatus and signed residuals](common_findings.md) use a separate finite detector region. Retain the following earlier results and resolution checks as the original comparison.

24 December 2026 · [Frozen predictions](moment_forecast.md) · [Spatial moment](moment_response.md) · [Pulse and replay schedules](runs.md#pulse-and-replay-diagnostics)

**Yes, in a prescribed replay with a proportionally longer signal path.** At 16× the line redshift is +0.2924% and the early radar distance grows by +2.1178%. The two clocks differ by an estimated 0.454 parts per million RMS on the same emission intervals, down from 505 ppm. They still differ more on shorter intervals. This is a controlled scale comparison in a one-dimensional model. A law that generates the smoother history autonomously remains open.

## What was held fixed

The [replay](joint_history.md) takes the log mass from the earlier evolving system. Its source had scalar speed 0.5 and load 0.5. We stretch the time coordinate by s and the spatial pattern by \(\ell\), leaving the bare clock angles 0.60 and 0.85 and their intrinsic scale fixed. The clocks evolve in the supplied mass without sourcing it again. The signal moves one network site per step between equivalent stations. For the matched protocol the one-way path length is \(48s\) in coordinate units. We report signals only where that path ends at an equivalent station. This experiment neither predicts the expansion schedule nor combines the mechanical speed \(1/\sqrt2\) with the evolving clocks.

The original complete emission intervals provide common stages. On each interval the reading is the ratio of accumulated B phase to accumulated A phase, divided by that same ratio on the first interval, minus one. The RMS uses the complete series including the first calibration interval. We also retained every run's own signed maximum over its complete cycles, shorter quarter-unit source intervals, and the original cycle-14 window. These observables answer different questions.

## The common emission intervals

The following estimates extrapolate each signed interval from the 48- and 96-cell meshes assuming second-order convergence, then take the RMS. The local prediction is the derivative formula integrated on the same intervals without fitting. Signal readings use the 96-cell mesh. Radar growth compares echoes sent at stages 0 and 4.

| Equal spatial and temporal stretch | Estimated RMS, ppm | Estimated cycle 14, ppm | Local cycle 14, ppm | RMS error of local law, ppm | Line redshift | Arrival stretch | Radar growth |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 504.570 | +1056.173 | +107.997 | 490.199 | +0.19874% | +0.22451% | +2.11969% |
| 2 | 135.300 | +20.905 | +26.943 | 116.668 | +0.26176% | +0.28745% | +2.11855% |
| 4 | 8.001 | +7.740 | +6.732 | 6.457 | +0.29275% | +0.30884% | +2.11807% |
| 8 | 1.689 | +1.673 | +1.683 | 0.265 | +0.29182% | +0.31039% | +2.11782% |
| 16 | 0.454 | +0.410 | +0.421 | 0.030 | +0.29239% | +0.31090% | +2.11776% |

[Signed readings, all axes and numerical changes](history_limits_first.json) · [Improvement factors and calibration checks](history_validation_interim.json)

* **Both scales matter.** At 16× in time alone the extrapolated RMS is 110.64 ppm. At 16× in space alone it is 172.91 ppm. Together they give 0.454 ppm. Changing just one scale leaves the clocks sensitive to variation along the other.
* **A local approximation emerges.** From 8× to 16×, the cycle-14 discrepancy falls by a factor of 4.08, and the full RMS by 3.72. This is consistent with the leading inverse-square prediction in that range. The sequence at smaller stretches rules out using the original peak as a universal normalization. At 1× even the local prediction of the sign and location of individual extrema can fail.
* **The signal persists on a matched path.** The line and arrival readings compare a midpoint rate and a finite interval. The radar observable integrates over a round trip. Their distinct values do not count as independent determinations of a common Hubble parameter. At 16× the last mesh changes the line by 0.000046 percentage points and radar growth by 0.000018 percentage points. The measured early curvature is positive. Long-term acceleration is untested by these early echoes.

### What the digits support

On equal stretches from 1 to 16, the ratio of successive RMS mesh changes on the common intervals lies between 3.98 and 4.03. At 16×, the finest raw RMS is 0.528 ppm. The extrapolated RMS is 0.454 ppm, about 1,112 times smaller than the extrapolated original. The RMS separation between the two successive extrapolated histories is 0.0115 ppm. The maximum absolute movement from changing sampling cadence on the common windows is 0.00093 ppm. The residual between the estimated history and the curvature prediction is still detectable. These checks indicate numerical sensitivity and carry no statistical confidence level.

A different apparatus gets a different result. At 16× the extrapolated RMS on quarter-unit source windows is 2.39 ppm, with 0.30 ppm RMS separation between extrapolations. The original maximum over the test clock's own cycles changes from +10.12 ppm on the 48 mesh at cycle 2 to +4.84 ppm on the 96 mesh at cycle 11. The change exceeds the finest reading. The apparent sub-ppm agreement on the common intervals cannot be extended to every instantaneous rate or every clock cycle.

At 32× the two available meshes give own-cycle peaks of +29.59 and +7.93 ppm. On common intervals the 48 mesh gives 0.531 ppm RMS and the change from the 24 mesh is 1.444 ppm RMS. This last result is unresolved. The original 96 mesh job moved from Brain to D1 after a worker lease expired. The [interim review](history_limits.md) requires exactly the other 65 trajectories. The full comparison and its two checks are already scheduled.

### The failed constant-clock control

The original constant-ratio test subtracts consecutive rounded values of \(0.8t\) at quarter intervals, then expresses the difference in ppm. Its tolerance of \(10^{-10}\) ppm failed at \(8.53\times10^{-8}\) ppm. For each interval, half the sum of the adjacent floating-point spacings divided by the reference phase increment bounds the input rounding. The revised check includes four machine epsilons for the ratio operations and converts this bound to ppm. The largest error uses 79.1% or less of its local budget. The maximum budget is \(1.43\times10^{-7}\) ppm. A second, exactly representable constant ratio of 0.75 gives zero. All eight [verification checks](history_validation_interim.json) pass with the original numerical records. No physical score changed. The original pinned comparisons retain the failed test.

## What happens after a closed pulse

The [original duration study](pulse_duration_results.json) returned all 481 jobs including the comparison. It uses **A minus B** in elapsed model time, the older pulse sign. On each mesh take the mean of the positive and negative drives and subtract the silent run. Keep both amplitudes, both pulse shapes and the switch-off and recovery windows. The [derivative forecast](derivative_forecast.md) predicts an accumulated positive term proportional to \(B^2/T\) for sufficiently slow bare pulses with little free excitation. The static term scales as \(B^2 T\).

With feedback at the earlier inferred coupling and oscillating drive amplitude 0.001, the following are model time units. The derivative column is the original bare prediction used as a comparison.

| Duration | At switch-off | 512 units later | Derivative prediction | Last mesh change at switch-off |
|---:|---:|---:|---:|---:|
| 32 | −1.737 × 10⁻⁵ | −7.866 × 10⁻⁴ | +4.746 × 10⁻⁷ | 1.68 × 10⁻⁹ |
| 128 | +3.077 × 10⁻⁶ | +1.199 × 10⁻⁵ | +1.186 × 10⁻⁷ | 8.20 × 10⁻¹⁰ |
| 512 | +3.742 × 10⁻⁸ | +3.789 × 10⁻⁸ | +2.966 × 10⁻⁸ | 9.70 × 10⁻¹⁰ |
| 1024 | +1.511 × 10⁻⁸ | +1.511 × 10⁻⁸ | +1.483 × 10⁻⁸ | 2.03 × 10⁻⁹ |
| 1536 | +9.147 × 10⁻⁹ | +9.160 × 10⁻⁹ | +9.887 × 10⁻⁹ | 3.15 × 10⁻⁹ |

Short drives change sign and can leave continued clock drift. The 128-unit oscillating drive also gives +3.078 × 10⁻⁶ without feedback at switch-off and +1.200 × 10⁻⁵ later. At duration 1024 the stationary feedback contribution is only +3.71 × 10⁻¹¹. The baseline numerical changes preclude a precise claim about such a small component. No result here establishes a permanent clock change.

The single hump has nonzero area. At duration 1536 without feedback its switch-off reading is −2.47 × 10⁻⁷ with a mesh change of 8.47 × 10⁻⁷. The corresponding change exceeds the signal with feedback too. For the long bare oscillating pulse the mesh change and amplitude-halving discrepancy also approach the signal. This motivated a [separate calculation of the weak response](pulse_variation.md) directly at zero amplitude.

### Isolating the small quadratic response

The [unfiltered calculation](pulse_variation_first_results.json) is rejected. Its short-pulse checks passed, yet a charge variation grew beyond 10⁸⁴ in one long run. Halving the time step retained that failure. The [controlled replacement](pulse_variation.md) suppresses the shortest numerical wavelengths, compares two filter strengths and checks charge directly. All six tests pass on the [110 original-ring trials](pulse_endpoints_results.json) and on the [complete comparison with the longer ring](pulse_variation_results.json). These calculations extract the coefficient of the sign-even time difference at zero amplitude and scale it by 10⁻⁶. They apply to bare clocks and the original additive mass perturbation.

| Shape and duration | Predicted accumulated time | Switch-off, length 384 | Late mean, length 384 | Late mean, length 2176 |
|---|---:|---:|---:|---:|
| Oscillating, 512 | +2.966 × 10⁻⁸ | +3.784 × 10⁻⁸ | +3.818 × 10⁻⁸ | +3.818 × 10⁻⁸ |
| Oscillating, 1024 | +1.483 × 10⁻⁸ | +1.581 × 10⁻⁸ | +1.582 × 10⁻⁸ | +1.582 × 10⁻⁸ |
| Oscillating, 1536 | +9.887 × 10⁻⁹ | +1.017 × 10⁻⁸ | +1.018 × 10⁻⁸ | +1.017 × 10⁻⁸ |
| Single hump, 512 | +4.563 × 10⁻⁹ | +1.022 × 10⁻⁸ | +5.277 × 10⁻⁹ | +5.283 × 10⁻⁹ |
| Single hump, 1024 | +2.282 × 10⁻⁹ | +3.406 × 10⁻⁹ | +2.294 × 10⁻⁹ | +2.335 × 10⁻⁹ |
| Single hump, 1536 | +1.521 × 10⁻⁹ | +9.703 × 10⁻¹⁰ | +1.515 × 10⁻⁹ | +1.506 × 10⁻⁹ |

The late mean covers 256 to 512 units after switch-off. The original ring uses 12 sites per unit, the longer one uses 8. The archive compares lengths at a common 8 as well. At duration 1536 the oscillating pulse's switch-off reading changes by 2.56 × 10⁻¹² on spatial refinement and 2.59 × 10⁻¹² when doubling the filter strength. The late mean for the hump changes by 8.01 × 10⁻¹² and 8.09 × 10⁻¹² respectively. In the latter case the small difference from the prediction is unresolved.

From 768 to 1536 the late means on the original ring fall by factors of 2.18 and 2.16. Both approach the positive derivative prediction. The longest single hump has a late peak-to-peak variation of 5.80 × 10⁻⁹ on the original ring and 2.91 × 10⁻⁹ on the longer ring. A single endpoint is sensitive to ringing and returns even when the average is much more stable. A new [equal-gradient experiment](pair_memory.md) compares pulse shapes with the same derivative integral and the equal-K pair using an exponential mass.
