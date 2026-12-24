# What can two clocks tell us about a travelling disturbance?

**15 December 2026 · Completed production study.** Two synchronized clocks can distinguish the two simulated speeds even when the observer has no record of how the source moved. A small timing error can also make **every case select the same speed**. Electric signals at the same sites supply a separate time reference in this model.

[Interactive timing comparison](../../../../../build/field-and-observer/pulse/timing.html) · [All 384 records and diagnostics](../../../../../build/field-and-observer/pulse/records.csv) · [Frozen test](protocol.md) · [Model](README.md) · [Final evidence](https://scheduler.invalid/api/runs/1a91fe3307874707989281b8c574ca40/evidence)

The original [study on Brain, D1 and D2](https://scheduler.invalid/?study=19be398a316147d29aed81b20a602b9e#studies) finished at 19:42 UTC. Its verdict is **gap**. All 397 jobs completed, with 384 field evolutions, 12 reductions and a final comparison. Only 59 of 96 finest runs met the stipulated 1% accuracy on every sensor. The pilot repeats part of the production grid and adds no evidence. Each grid has 48 physical configurations, each computed with two time steps. Counts describe coverage of a deterministic grid.

## What was decided before launch

Use the recorded source displacement in each run, a quiet past and the same detector geometry for three predictions. Compare the signed local field or clock rate with a continuum wave calculation, an instantaneous field and, for clocks, a wave at the other speed. Score the maximum absolute difference over the full record, divided by the peak magnitude of the correct-speed continuum prediction for that sensor. An instantaneous supported clock predicts zero, so it has no peak of its own to use as a denominator.

| Cells per side | All five below 1% | Worst error | Delay wins on all five | Both clocks select input speed |
|---:|---:|---:|---:|---:|
| 64 | 0/96 | 97.647% | 91/96 | 96/96 |
| 128 | 0/96 | 27.565% | 96/96 | 96/96 |
| 256 | 10/96 | 6.949% | 96/96 | 96/96 |
| 512 | 59/96 | 1.729% | 96/96 | 96/96 |

At 512³ the instantaneous error was at least 57.8 times the retarded error for every sensor. The alternative speed gave at least 97.0 times the clock error. These are ratios of numerical discrepancies. Both calculations assume the same propagation law and share the simulated emitter history.

| Receiver at 512³ | Worst error | At or above 1% |
|---|---:|---:|
| Axial electric | 0.890% | 0 |
| Transverse electric | 1.537% | 22 |
| Diagonal electric | 0.780% | 0 |
| Axial clock | 1.729% | 28 |
| Diagonal clock | 0.914% | 0 |

Thirteen cases missed both limits. All 22 transverse misses had source radius 0.5 and profile power 6. Of 28 axial clock misses, 24 had speed 0.8 and 23 had frequency 7. The worst residual (lattice minus continuum) was **−1.729%** of the axial clock peak at time 2.77734375 for the supported source with radius 0.5, power 6, frequency 7, speed 0.8 and Courant factor 1/4. Its accumulated clock change to time 4 was +0.000840674 per impulse versus +0.000844374 in the reference. The peak and the integrated time difference answer different questions.

All 384 passed the four accounting checks. The largest sampled absolute energy defect, Gauss defect, net source error and mass dipole error were respectively 2.72 × 10⁻¹¹, 8.12 × 10⁻¹³, 6.88 × 10⁻¹⁶ and 1.00 × 10⁻¹⁵ or less. Energy includes the external work in driven runs. Energy and Gauss checks occur at quarter intervals. The largest field magnitude before its continuum front fell from 2.386% to 0.0353% of peak across the grids. The lattice permits early tails. An arbitrarily small first nonzero sample would be a poor arrival marker.

## What the support changes

The supported mass displacement is the difference of two normalized spherical profiles of different sizes. Both have the same static exterior after the dipole derivative, so the two contributions cancel exactly in equilibrium. During a pulse the receivers sample **different distributions of earlier source times** across the two profiles. The subtraction can leave a transient clock signal even with zero net source change and zero total mass dipole. In the 32 supported runs the integrated axial clock changes at time 4 ranged from −0.000861 to +0.002210 per unit impulse.

Two additional comparisons isolate the effects.

* Keep the supported motion fixed in the continuum calculation and remove only the counterweight. The maximum change in the axial clock trace is 15.1% to 508.4% of the supported peak, with a median of 117.7%. A large ratio can reflect cancellation in the supported signal.
* Keep the counterweight and suppress the forces returning to the emitter. Relative to the supported peaks the largest change in motion ranges from 28.5% to 86.6%, and the change in axial clock rate from 13.6% to 60.9%. For comparison, the largest change in motion between matched 256³ and 512³ samples across the whole study is 0.983% of the finer motion peak.

This is why the assumed motion of the supporting matter belongs in a calculation of the signal. The support here is a prescribed relative mode. A freely evolving material or tensor gravity theory could give a different answer. A static inverse-square field, which describes how flux crosses spheres, does not by itself specify how fast changes travel.

## Additional analysis after seeing the results

### Hide the source history

Predict the second clock using only the first clock, the two positions, the known dipole axis and a trial speed. Use the same quiet past, ideal calibrated local rates, linear interpolation and empty-reference time as the solver. No source waveform, profile radius, power, oscillator frequency, support label or speed label enters the prediction. The input speed is used afterwards to score the choice. This comparison was designed after the production results were available and is exploratory.

| Choices of timing | 64³ | 128³ | 256³ | 512³ |
|---|---:|---:|---:|---:|
| Synchronized clocks | 53/96 | 90/96 | 96/96 | 96/96 |
| Each speed fits its own lag | 50/96 | 49/96 | 48/96 | 55/96 |
| Electric receivers set the timing | 50/96 | 95/96 | 96/96 | 96/96 |

At 512³ the largest correct-speed error using synchronized clocks was **0.912%** of the observed second clock's peak. The smallest wrong-speed error was **8.863%**. With electric calibration these were **0.814%** and **8.813%**. The second clock is predicted from the first simulated record, so common numerical errors can cancel. This test cannot replace the original five comparisons against continuum predictions.

### Make a clock error look like a speed change

The two radii are 2 and 2.12132. The difference in travel time between the two hypothesized speeds is just 0.03033. Shift the second site's clock and electric records together by 1/32 = 0.03125, a whole number of samples near that difference. Early shifts trim the end of the common record. Late shifts use the quiet prehistory. Neither operation invents a future signal.

| Second site | Correct choices assuming synchronization | Correct choices with electric calibration |
|---|---:|---:|
| Earlier by 1/32 | 48/96, always chooses c | 96/96 |
| Unshifted | 96/96 | 96/96 |
| Later by 1/32 | 48/96, always chooses 0.8c | 96/96 |

The inferred offset missed the applied value by at most 0.000461. This is a relative measurement against light propagation. It assumes that both instruments at a site share one time offset, that their geometry and relative gains are known, and that the electric signal travels at calibrated speed c. Different instrumental delays, drift, noise and incoming waves remain untested.

With a free lag only 7/48 light-speed records and 48/48 slower records picked the correct speed at 512³. To check for numerical bias, repeat that test using continuum fields generated by the same recorded motion. It recovers 88/96 at the original times and 96/96 with four times as many time intervals, keeping the same piecewise-linear motion. In the last control the worst correct error was 0.00241% and the best alternative error 0.0287%. Small shape differences survive once the lag can float. They are much more vulnerable to discretization than the synchronized signal. This control uses the reference equations to generate the records. It establishes no general impossibility or experimental precision.

### How to eliminate the emitter

In the [continuum integral](README.md#independent-observation-calculation) the outgoing spherical factor outside the source is $F(t-r/v)/r$. Absorb the unknown amplitude and source history into $F$. For either support choice the signed fractional clock rate obeys

$$
 C_i(t)=-\frac{\mu_i}{r_i}\left[\frac{F'(t-r_i/v)}{v}+\frac{F(t-r_i/v)}{r_i}\right],
 \qquad (r_1,\mu_1)=(2,1),\quad(r_2,\mu_2)=(1.5\sqrt{2},1/\sqrt{2}).
$$

Write $Z_i=r_i C_i/\mu_i$ and $D=d/dt$. After shifting the first signal by $L=(r_2-r_1)/v$, the transfer is $(D+v/r_2)/(D+v/r_1)$. Invert the denominator with zero initial disturbance. For $s=t-L$,

$$
 Z_2(t)=Z_1(s)+v(1/r_2-1/r_1)\int_0^s e^{-v(s-u)/r_1}Z_1(u)\,du .
$$

Set the prediction to zero before the lag. Integrate with the trapezoid rule, interpolate at the delayed times and compare maximum absolute residuals divided by the same measured slant peak. The free-delay control replaces $L$ by the best lag in $[0,2(r_2-r_1)]$ independently for each speed. In each sample bin the interpolated residuals are affine in lag. Their largest absolute value is the maximum of an increasing and a decreasing envelope. Test both endpoints and bisect their crossing for 32 steps, then take the best across bins. This allows sub-sample shifts without assuming a differentiable error function.

The electric calibration uses a different, also unknown, outgoing waveform $U$ including the coupling. At matched retarded times the axial field gives $H=r_1^2 E_{x,1}/2=U'+U/r_1$. Recover $U$ by the same exponential integration. The diagonal geometry gives $2r_2 E_{x,2}=-U''+U'/r_2+U/r_2^2$. To avoid numerical differentiation, write $I$ for integration from rest and align

$$
 2r_2 I E_{x,2} \quad\text{with}\quad
 -H+(1/r_1+1/r_2)I H+(1/r_2^2-1/(r_1r_2)-1/r_1^2)I U .
$$

Subtract $r_2-r_1$ from the fitted electric lag. Add that single offset to both proposed clock lags before scoring. The clocks and electric waveforms may have different shapes. This uses the dipole equations and known geometry but never the actual emitter trajectory.

## Why spatial resolution is the next numerical test

Across all 480 paired sensor errors, doubling the resolution from 256 to 512 cells per side at fixed Courant factor reduced errors by factors of **3.944 to 4.083**. On shared sample times the largest absolute combination $(4e_{512}-e_{256})/3$ of signed residuals is 0.156% of the corresponding fine-grid reference peak or less. This is evidence for a leading second-order error. It uses both known references and is neither a bound on a new solution nor a replacement score.

At fixed 512³ spatial resolution, halving the time step **increased** the maximum absolute discrepancy on matching sample times in all 240 comparisons, by factors of 1.148 to 1.784. The empty stencil gives a plausible mechanism. Substitute a plane wave of speed parameter $u$ and wave vector $k$ into the nearest-neighbour wave update with spacing $h$ and time step $d$.

$$
 \sin^2(\omega d/2)=(ud/h)^2\sum_j\sin^2(k_j h/2),\qquad
 \frac{\omega}{u|k|}=1-\frac{(|k|h)^2}{24}
 \left[\sum_j\hat k_j^4-(ud/h)^2\right]+O((|k|h)^4).
$$

The time term partly compensates the spatial term. Shortening the time step reduces this compensation. Axial modes and short wavelengths are especially sensitive. Source discretization, receiver averaging, onset and interpolation can also contribute. The grid comparisons alone cannot assign each a share.

**Recommended next test.** Freeze a small set including the worst supported case, the worst transverse case, a broad source, both speeds and the driven control. Compare a less dispersive spatial update with the current one at identical detector locations and times. Require the same charge and energy checks, external work, signed pre-front records and original 1% criterion. Separately reserve unseen source profiles and offsets with independent channel delays and noise before testing the electric calibration again. Then identify actual synchronized observations and calibration errors suitable for the two-receiver test. No production score here is an empirical gravity result or a selection of global simultaneity. The [binary counterexample](../../../../../gravity/compact_binary/strong_fall/moving_shell/kick/README.md) remains in force.

## Reproduce the review

The [reader](review.py) checks the SHA-256 digest of the final packet, follows all 396 parent digests and verifies each completed receipt and pinned revision. It replays the twelve panels and final reduction, then reevaluates the signed residuals and three sets of peak errors from the full time series using the original reference routines. Review code and tests are separate from the pinned solver. Run from the project root after collecting the [study packets](README.md#continue-from-any-project-session).

~~~sh
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
py=build/lunar-rotation/env/bin/python
"$py" -B -m unittest rip_queue.test_field_pulse foundations.five_dimensional_model.clock_and_fall.charged_pair.pulse.test_review
"$py" -B -m foundations.five_dimensional_model.clock_and_fall.charged_pair.pulse.review
node foundations/five_dimensional_model/clock_and_fall/charged_pair/pulse/check.cjs
python3 -S -m unittest simulator.test_charged_pair
~~~

In the CSV each sensor's signed error is the residual at its maximum magnitude divided by that sensor's retarded peak. Timing columns give maximum discrepancies divided by the second recorded peak. The suffix `_other` selects the alternative speed. Lags, offsets, times and clock integrals use empty-reference units. Blank fields are inapplicable comparisons. The early and late injections, continuum timing controls and interactive display use the 512³ grid. No measurement or parity status changes.
