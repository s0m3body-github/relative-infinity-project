# What the completed clock and motion experiments show

24 December 2026 · [Predictions frozen before the experiments](speed_forecast.md) · [First speed comparison](speed_findings.md) · [Diagnostic calculations](record_audit.md) · [Numerical audit](record_audit_results.json) · [Scheduler record](runs.md#scalar-speed-and-clock-history)

**All requested records are available.** The special scalar speed survives the smaller-velocity test for passive charge divided by inertia. A large part of the observed acceleration discrepancy comes from including incident interaction energy in the position measurement. In the slow cosmological replay the spatial variation of the field across each clock causes a measurable rate difference. Slowing the history preserves the redshift on a matched path while leaving that difference in place.

## What failed and what was recovered

The [failure ledger](signal_failures.json) has eleven entries. Nine equal-clock runs assumed that a historical leftward crossing time existed. The archive had only the rightward control. This blocked the original comparison. The replacement runs used a kinematic estimate only to place the finer sampling window. They measured the crossing dynamically and recorded the absent reference as null.

All nine replacements completed. Their separate scorer incorrectly required the entire 54-trial grid. The [full join](signal_comparison_results.json) already combined the 45 original successes with those nine records and passed all three checks. The [corrected subset scorer](signal_left_results.json) reused the nine existing jobs, verified their exact parameter grid and original sources and passed six tests. The independent audit matched every replacement row and parent checksum to the join. The [historical failures](signal_comparison_assignments.csv) remain visible. No signal calculation needs another run.

The [slow history](slow_history_results.json), [motion and curvature](speed_review_results.json), [pulse comparison](closed_pulse_results.json) and [independent audit](record_audit_results.json) returned four, four, three and four passing tests respectively, with no flags. These tests cover numerical protocols. The predictions below can still fail.

## What the special speed cancels

Use normalized matter speed one, \(c_s=1/\sqrt2\), and the pressure convention of the [travelling solution](scalar_speed.md). The slow branch obeys \(M-S=2LP_0\). The extra signed speeds ±0.0025 and ±0.00125 reproduce the earlier extrapolation. Across ten single profiles and two composite profiles, three loads and lengths 384 and 768, the largest normalized residual after accounting for pressure is below \(6.3\times10^{-14}\). At the inferred load, the ten-object spread of \(S/M\) on length 768 is \(1.15\times10^{-13}\). Values this small should be read as numerical agreement.

Now apply opposite gradients on length 384. The predicted A-minus-B normalized impulse difference is −3.99598 × 10⁻⁹. At time 24, the finest raw weak-gradient result is +8.75 × 10⁻⁸. The numerical correction exceeds the signal. Extrapolating both slope and mesh gives −3.99524 × 10⁻⁹. The prior fourth-order estimate gives −3.99528 × 10⁻⁹. All five extrapolated values agree with the signed pressure prediction within 1.2 × 10⁻¹². This agreement depends on the even-power extrapolation.

### The two energy centres differ by a predictable amount

The full centre includes the incident interaction energy \(f\sigma\). The internal centre removes that term. For an even resting object in a weak linear gradient, the difference between the two normalized acceleration contrasts is predicted by

\[
 \Omega^2 \left(\frac{I_{2,A}}{E_A}-\frac{I_{2,B}}{E_B}\right),
 \qquad I_2=\int x^2\,2\mathrm{Re}(u^*v)\,dx .
\]

Independent equilibrium profiles give **+0.000621336523891**. The formula was checked after seeing the acceleration data. No coefficient was fitted. The [derivation](record_audit.md) uses the sign, frequency and temporal window of the original detector.

| Time | Full energy centre | Internal energy centre | Measured gap minus prediction |
|---:|---:|---:|---:|
| 8 | +0.0006061615 | −0.0000151751 | −1.39 × 10⁻¹³ |
| 16 | +0.0006129580 | −0.0000083785 | +1.02 × 10⁻¹⁴ |
| 24 | +0.0006196485 | −0.0000016881 | +3.42 × 10⁻¹³ |
| 32 | +0.0006261435 | +0.0000048069 | −3.15 × 10⁻¹³ |
| 40 | +0.0006337028 | +0.0000123662 | −2.57 × 10⁻¹³ |

These are extrapolated A-minus-B accelerations with half-window 8. The result explains the difference between centre definitions. The internal reading still changes sign. The conserved charge centre gives +0.01206 at time 24. A universal ratio of applied impulse to inertia on the isolated branch does not settle the motion of the material clock or an observer tracking a deforming body.

## Why slowing expansion leaves a clock discrepancy

Use the original scalar speed 0.5 and load 0.5. Supply the original field history to a separate copy of the matter. The signed peak is the largest absolute departure of the second clock's cycles per first-clock cycle from the first interval, keeping its sign. The last column follows the original cycle-14 interval stretched along with the source. It need not track the moving extremum.

| Stretch | Forecast, ppm | Evolving peak, ppm | Frozen spatial peak, ppm | Peak cycle in evolution | Mapped interval, ppm |
|---:|---:|---:|---:|---:|---:|
| 1 | +1057.5 | +1057.54 | +143.75 | 14 | +1057.54 |
| 2 | +264.4 | +636.77 | +102.91 | 30 | +122.38 |
| 4 | +66.1 | −215.79 | −158.62 | 95 | +148.39 |
| 8 | +16.5 | −173.77 | −182.57 | 5 | +138.66 |
| 16 | +4.13 | −189.04 | −191.28 | 9 | +136.72 |
| 32 | +1.03 | −192.71 | −193.23 | 19 | +136.28 |
| 64 | +0.258 | **−194.46** | **−193.50** | **38** | **+136.15** |

The 64× peak changes by 0.75 ppm on the last grid refinement and at most 0.027 ppm with time sampling. The full-field replay rejects the proposed inverse-square model. The last three and four stretch fits give peak intercepts of −195.11 and −194.52 ppm, and mapped-interval intercepts of +136.11 and +136.12 ppm. The three-point fit interpolates exactly by construction. The fits are descriptive and give no bound at infinite duration.

**Two checks locate the residual.** First, constrained equilibrium profiles in the actual field predict the correct peak cycle and give +135.98 ppm over the mapped interval at 64×. Replacing the entire field by its centre value gives less than 0.001 ppm in the frozen calculation. In the evolving uniform-centre, uniform-mean and constant controls, the respective peaks +2.66, +2.64 and +2.15 ppm are all smaller than their mesh changes. At 1× the frozen value misses the large original drift. Spatial equilibrium accounts for the slow residual while leaving a substantial faster response to explain.

Second, an independent first-order calculation integrates the field variation against each homogeneous profile's charge derivative. It gives −190.65 ppm at cycle 38, but +162.44 ppm on the mapped interval. Its pointwise RMS error against the frozen spatial clock ratio is 25.43 ppm. Replacing the field variation by its local quadratic approximation predicts the wrong sign, +654.53 ppm at cycle 136. Retaining the field over the width of the clock matters.

| 64× signal path | First line shift | Packet interval change | Radar growth |
|---|---:|---:|---:|
| Fixed 48-unit path | −0.0005012 | −0.0004122 | −0.79620% |
| Lengthened by 64 | +0.0023553 | +0.0025903 | +2.11874% |

The original 1× radar growth was +2.11969%. Lengthening the path preserves observation of corresponding stages. The fixed path samples a different segment of the oscillating history. The calculation uses repeated identical periods and an ideal signal. The slow history is prescribed externally.

## What an internal signal comparison can establish

The [bilateral measurement](signal_comparison.md) uses exchanged phase labels before separation and after reunion. At length 384 and speed 0.375 the one-cycle calibration gives **+0.004859 A cycles** at reunion. Its last spatial and temporal changes are 0.0000872 and 0.00000186 cycles. The passive reading is +0.0000291 cycles. The largest equal-clock discrepancy across both directions and all grids and gates is below \(3.74\times10^{-13}\) cycles.

| Calibration interval, emitted cycles | A cycles at reunion | Last mesh change | Active minus passive |
|---:|---:|---:|---:|
| 1/32 | +0.002430 | 0.001229 | +0.002841 |
| 1/8 | +0.003883 | 0.000507 | +0.004053 |
| 1/2 | +0.005023 | 0.000274 | +0.004932 |
| 1 | +0.004859 | 0.000087 | +0.004830 |

The shortest gate is unresolved on the raw reading. The sensitivity to calibration survives passive subtraction. The one-cycle result is +0.006068 at speed 0.25 and +0.001186 on length 128 at speed 0.375. The protocol measures accumulated cycles. Its finite after-reunion frequency comparison cannot establish permanent change. These units differ from the earlier model-time readings calibrated by instantaneous derivatives.

## The pulse leaves a measurable quadratic contribution

After a 128-unit oscillatory pulse of amplitude 0.001, observe 2,048 additional time units. The estimated linear rate difference crosses zero 57 times in the last 1,024 units. Its RMS there is 3.48 ppm. The linear elapsed-time mean over that interval is −2.17 × 10⁻⁶ model time units with a last mesh change of 5.77 × 10⁻⁶. Complete relaxation has not been observed. The nonzero-area pulse also retains oscillations. This leaves the infinite-time linear integral conditional.

The sign-even component is half the sum of the two driven readings minus the silent reading. The silent endpoint is −0.002591 in the main case, so subtracting it is essential.

| Pulse and control | Even elapsed time after recovery | Full divided by half-amplitude result |
|---|---:|---:|
| 128, length 384 | +3.79644 × 10⁻⁵ | 4.00019 |
| 128, length 768 | +3.78098 × 10⁻⁵ | 4.00018 |
| 128, feedback disabled | +3.79959 × 10⁻⁵ | 3.99990 |
| 128, smooth pulse with nonzero area | +5.66443 × 10⁻⁷ | 3.99908 |
| 512, length 384 | +3.92542 × 10⁻⁸ | 3.99015 |

For the first row the mesh change is 8.75 × 10⁻⁹. The even term grows from +6.09 × 10⁻⁶ after 128 units of recovery to +3.80 × 10⁻⁵ after 2,048. Its mean rate stays positive in all four successive 512-unit windows. The amplitude scaling, longer domain and passive control support a quadratic material response. Two amplitudes and a finite recovery window cannot establish a permanent change of state.

## Remaining questions

The two composition scans each found 42 sign-changing positive clock roots and no simultaneous curvature-zero bracket. The primary curvature stays positive at +5.87990 × 10⁻⁷. The search can miss isolated or tangential roots. The original cosmology and the mechanical cancellation were tested under different scalar laws. The next comparison would need the same autonomous preparation, scalar kinetic coefficient and internal detector for both. These one-dimensional model experiments establish neither universal free fall nor empirical GR/SR parity.
