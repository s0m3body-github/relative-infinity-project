# Can the J0651 light curves select a geometry without the orbital decay?

**Five pixels gave more precise comparison-star photometry. The Gemini light curves did not resolve which secondary speed to use.** Neither orbital-decay law gains an experimental pass from this test. The nominal five-pixel fit still misses the survey with both laws. The seven-pixel example remains conditional.

[Selection rule fixed before running](protocol.md) · [Original Gemini data](../../../../gravity/compact_binary/j0651/secondary/quadrature/data/gemini-photometry.csv) · [Instrument checks](controls.json) · [Paired residuals by orbit](orbits.json) · [Run records](../../../../repo/continuity/individual-parity.md)

## Precision and geometry answer different questions

The earlier decaying-orbit comparison depended on a shift from 310.954 to 328.138 km/s. Both values came from fitting the same exposures. Here the four early eclipse times set the orbit count. The later orbital decay was unavailable to the fitting functions. The original 157 withheld measurements were reproduced for six predictions to within 4.4 × 10⁻¹⁰ in relative flux. All 54 archived regression tests passed.

The main field comparison is the original reference star divided by the summed light of three other stars. After fitting a level and drift per night and filter, held fractional RMS was 0.00538 at five pixels and 0.00678 at seven. All four stellar ratios favored five over seven on all three nights. They reuse stars. Additional terms for the comparison-star concentration, airmass and relative position left the held scatter in the target's log aperture ratio essentially unchanged (0.005132 before and 0.005133 after). Star-to-star scatter alone cannot measure a bias in the target’s inferred mass.

## Predict each of 36 whole orbits once

The nominal reduction omits one displaced exposure and keeps 690. A separate sensitivity uses all 691. Each of four fits reserves whole orbits across filters. It calibrates noise, normalization, drift and the primary velocity constraint on the training data. The two comparisons below use the same held fluxes and uncertainties within each row. Negative differences favor the higher speed or the seven-pixel training aperture. Brackets give the middle 95% of 10,000 resampled sums over whole orbits within night. Training sets overlap and the candidates were known beforehand. The brackets describe sensitivity to the observed orbits.

| Evaluation aperture and surface | Fixed speed, 328 minus 311 km/s, Δχ² | Free geometry, seven-trained minus five-trained, Δχ² |
|---|---:|---:|
| 5, Roche | −0.591 [−2.485, +1.251] | +3.148 [−6.024, +12.336] |
| 7, Roche | −0.767 [−2.235, +0.705] | +4.864 [−2.322, +12.036] |
| 5, free second harmonic | −0.084 [−0.140, −0.027] | +4.075 [−3.824, +12.379] |
| 7, free second harmonic | −0.070 [−0.118, −0.023] | +5.066 [−1.677, +11.736] |

Across all 20 combinations the pooled signs agree within each column. The signs address different questions. Holding the speed fixed and refitting the other parameters gives a small advantage to the higher speed. Transferring the fitted nonlinear geometry and refitting only the linear nuisance terms gives an advantage to the five-pixel training aperture. **Neither direction survives the full stability rule.** On the original 157 exposures alone the Roche speed contrast changes sign between apertures (−0.073 and +0.117).

Allowing independent twice-orbital brightness modulation reduces the weighted distance between the two predicted flux vectors from 0.473 to 0.016 at five pixels and from 0.374 to 0.014 at seven. The free secondary speed then often reaches the 500 km/s search ceiling. The stellar brightness assumption carries much of the velocity sensitivity. The distances use the fitted diagonal noise weights and carry no assigned detection significance.

The [secondary spectrum and timing controls](../../../../gravity/compact_binary/j0651/secondary/quadrature/README.md) remain relevant. Selecting the seven-pixel reduction by its timing success would reuse the outcome we want to predict.

## Reproduction

The original ellc 1.9.1 flux wrapper, its source archive, native library and Fortran runtime are pinned in [runtime.sha256](runtime.sha256). The [provisioner](provision.sh) uses the existing private build and installs a separate read-only copy on each host. It leaves the queue’s Python environments unchanged. [Collection and replay instructions](../../../../repo/continuity/individual-parity.md) include the exact revisions. On an already provisioned cluster, use the stored jobs before considering a rerun.
