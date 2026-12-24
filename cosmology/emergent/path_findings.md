# What the clocks remember at reunion and after a pulse

24 December 2026 · [Original protocol](clock_paths.md) · [Calibration check](path_review.md) · [Trajectory and pulse records](path_results.json) · [Reanalysis](path_review_results.json) · [Reproduction](runs.md#path-and-recovery-records)

**The equilibrium cancellation has a narrow scope.** At the [inferred coupling](cancellation_findings.md) \(\lambda=0.003741800\), two co-located clocks with \(Q_1/4=0.60\) and \(Q_2/4=0.85\) have the same fractional response to an infinitesimal static background change within numerical resolution. Their frequencies differ. After travel they accumulate different readings under the launch calibrations tested on the long ring. After a temporary disturbance at rest, they oscillate relative to one another even when scalar feedback is disabled.

These tests use one spatial dimension, \(g=c=1\), a periodic domain and model time units. The zero was inferred on length 384. The short ring reuses that input. The author's prior forecast 0.00374 remains a separate control.

## The reunion depends on how the clocks were set

Superpose two individually prepared travelling waves and their scalar fields at the same point. They leave in opposite directions and meet again after their combined paths span the ring. The initial superposition can readjust. At reunion time \(t_r\), read the unwrapped centre phases of \(u_i+v_i\), with sign reversed and their initial values removed. For starting rates \(r_i\) the reading is

\[
 \Delta=\frac{\Phi_1(t_r)}{r_1}-\frac{\Phi_2(t_r)}{r_2}.
\]

A positive value means the lower-charge clock counts more elapsed time. At length 384 and speed 0.375 the **original reading changes sign**. With the three-point forward derivative spaced by 0.25, the results at 24, 48 and 96 cells per unit are −0.09214837, −0.01006414 and +0.01046037. The last mesh change exceeds the final reading. The 96-cell feedback-disabled run gives −0.00684331. Doubling the derivative spacing gives +0.01418033 in the active run. A small error in the starting rate affects the entire trip.

The retrospective [launch check](path_review.md) changes only the divisors. The second wave adds its initial scalar field to the first wave's local reversal rate, leaving the initial density current unchanged. This gives \(r_i=\omega_{i,\mathrm{isolated}}/\gamma_i+h_{j\ne i}(0)\) for the prepared travelling profiles. A direct spatial derivative from the field equations with the moving centre determined by continuity agrees to within \(2.96\times10^{-12}\) on the finest grids. The launch replays reproduce the recorded forward derivatives within \(2.56\times10^{-15}\).

| Rate convention, length 384 and speed 0.375 | Active, 96 | Absolute change from 48 | Active minus passive, 96 | Change of difference from 48 |
|---|---:|---:|---:|---:|
| Original forward derivative | +0.01046037 | 0.02052451 | +0.01730367 | 0.00000454 |
| Instantaneous rate at release | +0.02042027 | 0.00062814 | +0.02020988 | 0.00000277 |
| Isolated travelling rate | +0.00800248 | 0.00062733 | +0.00779209 | 0.00000358 |

For the instantaneous calibration the passive reading is +0.00021039, smaller than its 0.00063091 mesh change. Successive second-order extrapolations of the active reading give +0.02021219 and +0.02021089. The corresponding passive extrapolation on the finest pair is +0.0000000874. **About +0.0202 model time units** is supported for that calibration. The sampled history already gives +0.003760, +0.010220 and +0.016663 at one, two and three quarters of the flight. The isolated calibration extrapolates to +0.00779337. The two calibrations answer different questions about the reference rate.

| Ring length | Speed magnitude | Instantaneous, active minus passive | Isolated, active minus passive |
|---|---:|---:|---:|
| 384 | 0.375 | +0.02020988 | +0.00779209 |
| 384 | 0.250 | +0.02299947 | +0.00920740 |
| 128 | 0.375 | +0.00314568 | −0.00100356 |
| 128 | 0.250 | +0.00230427 | −0.00235236 |

At length 384 and speed 0.25 the instantaneous difference is +0.02299947 with a last change of 0.00000958. At speed 0.375 on that ring, the forecast coupling gives +0.02020015 and the earlier coupling 0.5 gives +2.951534. The short ring shows that even the sign can depend on the calibration. The passive subtraction changes both preparation and subsequent motion. It diagnoses feedback in this protocol and cannot isolate a clock defect at a fixed trajectory.

Equal clocks agreed within \(4.55\times10^{-13}\). Reversing travel changed the instantaneous comparison by at most \(4.33\times10^{-12}\). Every trip returned a meeting. The minimum circular density moment magnitude was 0.99680, a localization check. The largest charge change across both experiments was \(2.89\times10^{-11}\).

The meeting itself is a second observable. At length 384 and speed 0.375 the active and passive times are 512.250880 and 512.009052 at 96 cells per unit, against 512 for ideal uniform motion. The extra delay is +0.241828 with a last mesh change of 0.0000844. Signal arrival intervals are dominated by relative motion. For a first one-cycle packet the coordinate interval factor is 2.199006, compared with 2.199968 passive and 2.2 kinematic. The receiving clock counts 1.758339 cycles because the two carriers differ.

## A slower pulse leaves much less oscillation

Start both profiles at rest in a joint equilibrium. Apply \(b(t)=B\sin^2(\pi t/T)\cos(4\pi t/T)\) to the reversal term for duration \(T\), then evolve freely for another 128 units. Here \(B=0.001\). For each sign measure \(Y=\dot\Phi_1/\omega_1-\dot\Phi_2/\omega_2\) relative to the equilibrium rates. The table gives the actual odd response \((Y_{+B}-Y_{-B})/2\), with the same operation on accumulated time. The original comparison also reports responses per unit amplitude.

| Duration | Peak during pulse, ppm | Peak in last 32 samples, ppm | Accumulated time difference at end | Last mesh change of end value |
|---|---:|---:|---:|---:|
| 128 | 27.429 | 13.446 | −6.6414 × 10⁻⁵ | 8.39 × 10⁻⁷ |
| 256 | 1.819 | 0.314 | −6.9514 × 10⁻⁷ | 4.55 × 10⁻⁸ |
| 512 | 0.392 | 0.0865 | −2.4760 × 10⁻⁷ | 1.41 × 10⁻⁸ |

These are absolute rate peaks on unit-spaced samples at length 384 and 96 cells per unit. Stretching the disturbance fourfold reduces the peak by about 70 times and the late oscillation by about 155 times. Three durations establish a strong dependence on the drive history. They leave the slow limit and any scaling exponent open. Rescaled half-amplitude peaks for durations 128 and 256 agree within 0.004%.

**The clocks themselves respond strongly to the imposed drive.** With scalar feedback disabled the shortest pulse still produces 27.426 ppm during the pulse and 13.415 ppm late in recovery. The RMS difference of the active and passive rate histories divided by the RMS active signal is 0.13%, 0.17% and 0.28% in increasing order of duration. These controls retain the direct perturbation of matter. Delayed response of the self-generated scalar field can explain very little of the difference between clock rates in these weakly coupled runs.

For the shortest pulse, the odd elapsed-time difference moves from +3.4331 × 10⁻⁵ at switch-off to −6.6414 × 10⁻⁵ at the end. The rate difference crosses zero seven times during recovery. The endpoint samples a continuing oscillation. The undriven numerical offset at that endpoint is −0.00030281, larger than the odd effect. Both drive signs and the matched silent control matter.

The even energy excess after recovery is +1.759 × 10⁻⁸ above the undriven run, with last mesh change 8.75 × 10⁻¹². The even net outward scalar energy through the two surfaces at radii 16 and 32 is 5.90 × 10⁻¹² and 5.76 × 10⁻¹². Positive-only and net flux records are retained separately in the [original runs](path_results.json). The two final overlap losses relative to the silent control are 1.99 × 10⁻⁸ and 2.11 × 10⁻¹¹. A nearly recovered shape can still give an oscillating phase rate.

## Limits and the next discriminating measurement

The audit compares each reading with four times its last grid change and a numerical floor. This is a sensitivity check. The starting-rate reconstruction uses the model equations, and endpoint interpolation and finite observation time still limit the interpretation. Neither a permanent phase memory nor a lasting final rate difference follows from these records.

The [original +0.10575% drift](universality.md#why-there-is-still-clock-drift) arose in a different, autonomously evolving preparation. The earlier spatial reconstruction already recovered +0.10625% at cycle 14 by tracking the evolving wave gradients and nonlinear terms. The unresolved question is what drove that deformation. The almost unchanged pulse response with feedback disabled supports the same interpretation as the [harmonic sweep](cancellation_findings.md). The material profiles themselves take time to adjust.

To test this explanation, keep the original initial profiles, prescribe the recorded background to the matter without self-feedback, and compare its clock phases to the original coupled run on identical windows. Separately vary the rate of the prescribed history. The results here do not predict the original drift or establish empirical GR/SR parity.
