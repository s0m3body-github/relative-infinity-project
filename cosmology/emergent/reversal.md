# Why does the echo turn near cycle 17?

24 December 2026 · [Protocol](turn.md) · [All 255 histories and comparison](turn_results.json) · [Earlier long histories](history_results.json)

**In this preparation the restoring potential sets the approximate time of reversal.** The effect survives removal of feedback. The local matter source changes the energy balance, the phase and the emission cycle of the turn. Changing the periodic images shifts the result without imposing a delay proportional to the ring length.

## Use the time at the middle of the trip

The clock records cumulative cycles \(C\) and a launch at \(s\) returns at \(s+96\). The derivative of the echo distance with respect to the launch count changes sign when the rates at these endpoints are equal. We label this event by \(s+48\). For the primary preparation at 96 cells per unit,

* The first decline comparing launches \(N\) and \(N+2\) starts at **17**. The highest sampled integer-launch echo has midpoint time 188.593.
* The first positive-to-negative crossing of the continuous derivative estimated from sampled rates has midpoint **192.384**. The same calculation gives 192.382 and 192.384 on the preceding meshes.
* The sampled central scalar has its maximum at 191. The spatial mean reaches its maximum at 192. Their respective frozen clock predictions both give decline at 17. On matched launch indices the maximum absolute error in radar distance is 0.00385 cycles with the central field and 0.07434 with the spatial mean.

For a passive, homogeneous field released from rest at −0.1, the exact continuum solution is \(-0.1\cos(\Omega t)\). In the frozen clock approximation the difference of the endpoint rates is proportional to \(\sin(48\Omega)\sin[\Omega(s+48)]\). For the tested positive frequencies the first reversal is therefore expected at midpoint \(\pi/\Omega\). The following comparison keeps the flight time, initial displacement and the live feedback coefficient fixed. In the passive runs feedback is disabled.

| Ω/Ω₀ | Passive first zero predicted | Passive measured | Reciprocal measured | Reciprocal first declining launch |
|---:|---:|---:|---:|---:|
| 0.75 | 256 | 256.008 | 243.236 | 22 |
| 1 | 192 | 192.017 | 192.384 | 17 |
| 1.25 | 153.6 | 153.597 | 152.798 | 12 |
| 1.50 | 128 | 128.000 | 128.395 | 9 |

The table uses the **first** reversal. A later maximum of the field can be the highest over the whole run. Varying the initial velocity between −0.03 and +0.03 in units of Ω₀ shifts the primary midpoint from 228.014 to 155.219 and the first declining launch from 21 to 13. The potential supplies the scale and the initial state selects the phase.

## Backreaction and the role of the ring

The exact spatial mean satisfies \(\ddot{\bar\phi}+\Omega^2\bar\phi=-\kappa\bar S\). In the frozen η = 0 approximation the total source per isolated sector is \(4\sin a\), the derivative of the rest energy with respect to the uniform field. With time-independent total source the solution is an oscillator about \(-\kappa\bar S/\Omega^2\). It can have a different excursion at the same half period. This approximation breaks down if the profile or its source changes appreciably.

At time 192 the primary bare matter energy has changed from 5.2636915 to 5.2637236. The interaction goes from −0.5263692 to −0.0534324. Scalar potential energy has dropped from 0.4800000 to 0.0043855 with 0.0025374 kinetic and 0.0001107 gradient energy. The maximum gain of matter including interaction is 0.472969. The largest sampled absolute total imbalance falls from \(4.09\times10^{-5}\) to \(1.02\times10^{-5}\) to \(2.56\times10^{-6}\) with refinement. Energy transfer is substantial, and the passive example already turns without it. Removing the second sector leaves a turn at 192.111 and first decline at 17.

| Length, one initial pair | Midpoint of first zero | First declining launch | Mean field maximum |
|---:|---:|---:|---:|
| 48 | 192.384 | 17 | 192 |
| 96 | 185.535 | 16 | 192 |
| 192 | 200.837 | 18 | 192 |

A larger ring with a single initial pair also dilutes the mean source. The experiment cannot assign all of the shift to one returning wave. Tiling the same density instead replays the original distances to within \(3.52\times10^{-13}\) cycles. A recurrence of a wave crossing the whole domain is unnecessary for the reversal. Finite-domain changes are resolved. The fixed-path test uses an ideal mirror even where the larger ring has no material station.

## Failures kept in the comparison

All 256 jobs completed and the four implementation tests passed. The reduction records a gap. With no restoring force, the 48-unit two-sector preparations lose a positive clock rate at all three velocities and all three resolutions. The minimum mass coefficient on the fine mesh is −0.3592, −0.1894 and +0.00460 in order of increasing velocity. A positive coefficient alone does not ensure a usable local clock. The passive zero-frequency, zero-velocity control has a constant background. Tiny numerical variations still cross the fixed decline threshold there, with the first flagged cycle changing under refinement. Its frozen prediction has no decline. Do not assign those crossings a physical period.

These comparisons diagnose the original reversal. They do not select a replacement potential, remove the finite energy supply or predict sustained expansion.
