# Which signal comes back first?

24 December 2026 · [Forecast before computation](order_forecast.md) · [Study ledger](runs.md#signal-order-and-screening) · [Private paper II](reciprocal_geometry.md) · [Paper I review guide](clock_review.md)

**One observer can tell that the two paths are changing relative to one another without trusting the rate of the clock.** In the original stronger-feedback run the local-first sequence always finishes later. If the two bodies are initially launched apart, the order reverses during the run. The crossing of the objects occurs much later. These observations distinguish a finite return after an outward perturbation from evidence for prolonged binding.

## 1. What a single clock can establish

F sends a passive unit-speed signal to the other moving core and immediately reflects it back. G sends a signal once around the periodic line in the same initial direction. Also repeat with the earlier long radar path, a lap and a return lap with a turn at the moving emitter. Start both sequences at one event, with transparent signals and no waiting at the intermediate returns. The instruments measure their final events on the same material worldline. Write \(a=G(F(\tau)), b=F(G(\tau))\).

**Proposition.** The sign of \(a-b\), including equality, is unchanged by any strictly increasing relabelling of the recorded events. Indeed, conjugation of the two maps by h gives the two endpoints \(h(a),h(b)\) from \(h(\tau)\), and a strictly increasing h preserves their order. Only an inverse on the range of the readings is needed. The *size* of the discrepancy in cycles depends on the clock. This argument assumes identical intervening dynamics for the two operations. Backreaction of the signals or an order-dependent turnaround delay would require additional controls.

For a fixed emitter on the static ring \(G(t)=t+L\), the coordinate difference is \(\ell(t)-\ell(t+L)\) with \(\ell=F(t)-t\). Even a changing path can give zero when it repeats after a lap. The [moving-emitter identity](passage.md) replaces elapsed coordinate time by a null-coordinate increment. Acceleration of the emitter can itself give noncommutation. Thus one observation alone cannot identify gravitation, expansion or binding.

## 2. Original releases

The [earlier records](local_echo_results.json) contain elapsed phase on 23 send dates. They lack the separate worldlines and cumulative phase at intermediate events. The [replay](signal_order.md) reconstructed those data on each grid. The maximum difference from the earlier readings was below \(6\times10^{-12}\) cycles. Direct and long readings use the earlier out-and-back circuit for ratios. The ordering test uses 17 dates from 0 to 256 and both definitions of circuit. The calibrated material difference is local-first minus circuit-first.

![One-lap completion differences in A cycles for the two moving bodies and controls](order_comparison.svg)

| Preparation | Direct / long change | \(\beta\) over sends 0–352 | One-lap order difference in cycles |
|---|---:|---:|---:|
| AB, feedback onto b off | −10.521% | +0.79238 | +0.02410 to +0.04953 |
| AB, weaker | −11.339% | +0.69399 | +0.07014 to +0.26907 |
| AB, stronger | −16.615% | −0.66803 | +0.17197 to +0.70227 |
| XY, stronger | −16.825% | −0.76470 | +0.21343 to +0.84994 |
| AB, stronger, opposite sites | −1.037% | +0.90606 | unresolved around zero |

Here AB has angles 0.60 and 0.85, XY has 0.40 and 1.29877495384. The three feedback strengths are 0, 0.00003 and 0.0001. All keep h active. The [complete signed records](signal_order_results.json) retain the two completion dates, original cycles, a nonlinear increasing recalibration, coordinate differences and the half-cadence comparison. On both sides and for both pairs, all 17 ordinary-gap starts at each load have positive differences for either circuit. All opposite-site controls are consistent with zero. The [independent audit](order_audit_results.json) checks both directions of placement. The maximum numerical sensitivity of the stronger AB one-lap result is 0.000229 cycles. It combines changes across extrapolations, the finest mesh and cadence. It is not a statistical uncertainty.

With the stronger AB emitter following its actual trajectory and the gap artificially fixed, the one-lap contrast is still +0.03450 to +0.05262 cycles. Keeping the emitter fixed and replaying the gap alone gives +0.13737 to +0.64312. These controls are separate paths. Adding the two is generally unjustified. The two-lap rigid control even has the opposite sign. The opposite-site result shows why a distance ratio can drift while the paths commute. A changing rate weights two different intervals differently.

## 3. Restoring motion versus binding

The [longer releases](binding_order.md) used the same field law and boosted both matter and its h profile. The reported speeds are per object. A return is scored when the charge gap first grows by more than 0.05 and subsequently falls more than 0.05 below its starting value before the first antipode. The event order uses the local marks. The following times are in simulation coordinates, on the 32-cell grid, with common dates across meshes for the echo comparisons.

| AB starting at 36 | Outward speed | Return below 35.95 | First mark crossing | First antipode |
|---|---:|---:|---:|---:|
| Stronger | 0 | Already approaching | 717 | — |
| Stronger | 0.0025 | 157 | 799 | — |
| Stronger | 0.01 | 693.5 | 1179 | — |
| Stronger | 0.025 | — | — | 280.5 |
| Weaker | 0.01 | 1539 | 2015.5 | — |
| Feedback off | 0.01 | — | — | — |

A dash means no such event before the available record ended. With feedback off the reference phase becomes unusable at 1005. At speed 0.01 and stronger feedback, the sampled charge gap rises from 36 to 39.267 near 336. The one-lap difference changes from −0.01288 cycles at send 224 to +0.00742 at 240, with the same signs on all three grids. Changing the order tests a finite future interval, so this transition need not coincide with the instantaneous separation maximum. The return times on the three grids are 694.5, 693.5 and 693.5. The XY pair at the same speed returns at 681.5, 682 and 682, but its original central reflector fails before a resolved crossing. At 0.025 the initial path loses its status as the shortest arc. A periodic domain cannot certify escape to infinity.

For the AB speed-0.01 stronger case use \(B=\log(D_{\rm local}/D_{\rm local,0}),\ N=\log(D_{\rm long}/D_{\rm long,0}),\ \beta=B/N\). Both echoes are timed with the original moving material clock. The table keeps the entire initial interval through each send.

| Last send | B | N | \(\beta\) | Direct distance range, cycles |
|---:|---:|---:|---:|---:|
| 176 | +0.09043 | +0.04614 | +1.960 | 4.272–4.676 |
| 352 | +0.16374 | +0.11131 | +1.471 | 4.272–5.032 |
| 704 | +0.13785 | +0.17516 | +0.787 | 4.272–5.179 |
| 992 | −0.27889 | +0.06633 | −4.205 | 3.232–5.179 |

The long distance peaks at send 672 and then declines. A finite beta can pass through zero when the direct distance happens to return to its initial size. This does not imply a bound subsystem. Even bounded B implies a vanishing ratio only along intervals where N grows without bound. For a finite experiment record both extrema and whether growth is still monotone.

The [162 releases](binding_order_results.json) reached the full horizon in 12 runs. In 103 runs the selected mark no longer supplied a subluminal sampled trajectory. In 47 runs a phase increment failed its positivity or sampling criterion. This does not establish that physical information propagated superluminally. A zero selected from a deforming field need not track one piece of material. Preserve the 2.287% energy drift in the 8-cell inward AB weaker run. The corresponding 16- and 32-cell drifts were 0.0374% and 0.0113%. The [independent charge-centre study](passage.md) follows the material distribution after a failed local reading.

## 4. What the screening tests establish

For any finite positive load vector and symmetric positive semidefinite sharing kernel, the reduced equilibrium is unique. The [matrix derivation](screen_array.md) proves that for three identical clocks at equal adjacent spacing on the line the central sensitivity is strictly smaller at every finite nonzero scaled gap. Equal composition alone does not ensure identical local response. Sharing also depends on geometry. This is a reduced-model theorem. The following [extended profiles](screen_array_results.json) at \(q=1/2\), load 0.15 and range multiplier 512 test its application to held matter.

| Triple | Outer C | Central C | Predicted difference | Solved difference |
|---|---:|---:|---:|---:|
| XXX | 0.85465131 | 0.83551242 | +0.01913875 | +0.01913888 |
| YYY | 0.74227565 | 0.71098565 | +0.03128991 | +0.03129000 |

Reflection agrees to the recorded precision. The maximum individual sensitivity changes with tolerance by \(3.55\times10^{-7}\) for XXX and \(1.17\times10^{-10}\) for YYY. The two support-force discrepancies relative to gap stress are below \(2\times10^{-12}\). At a scaled gap of 1/128 the XXX contrast at 2048× is 0.00054502. At twelve ranges and 512× it is \(4.79\times10^{-7}\). These are different routes to near agreement.

For the original 21 compositions and loads the [second-moment derivation](screen_moment.md) gives a signed coefficient of −0.00995259 for the largest corrected discrepancy, the isolated 0.40 wave at load 0.15. The coefficient contains both the total second moment per energy and its charge derivative. Its magnitude depends on the chosen matter and the reference inverse range. The [independent long-range runs](screen_moment_results.json) give the following maxima.

| Range | Author's estimate | Isolated conversion | After ring pressure | After pressure and moment |
|---:|---:|---:|---:|---:|
| 512× | 3.81e−8 | 3.799e−8 | 3.794e−8 | 1.814e−10 |
| 1024× | 9.54e−9 | 9.540e−9 | 9.488e−9 | 2.274e−11 |
| 2048× | 2.38e−9 | 2.425e−9 | 2.372e−9 | 2.846e−12 |

The corrected maximum times the squared stretch reaches 0.00995059 at 2048×. At each doubling the largest residual after the moment correction falls roughly eightfold. In the shorter ring the uncorrected 2048× maximum is still \(1.63\times10^{-5}\). The change in the long-ring corrected conversion between spectral orders stays below \(3\times10^{-14}\). The remote-tail and source-work checks have larger discrepancies, up to \(1.62\times10^{-9}\) across the full study. The small remainder refers specifically to the integrated source and directly differentiated frequency. It has no rigorous continuum error enclosure.

## 5. The environmental potential

The [sign argument](potential_sign.md) holds under the additional local derivative postulate, positive potential, canonical kinetic term and an initially resting homogeneous field. At equal initial energy, the source-off solutions are opposites in log scale. In the AB 48-unit ring, the rising potential \(U\propto e^{2b}\) gives −51.99% radar growth versus +108.76% for the falling potential. With weaker feedback the corresponding readings are −63.87% and +45.04%. All rising cases in this panel give negative growth. The potential choice alone cannot supply an isolated gravitational universality theorem. It changes the vacuum dynamics.

The [original reduction](potential_sign_error.json) tried to compare a missing reciprocal energy in the one-way control with a numerical bound. The [recovery](order_audit_results.json) verified the common input hashes of all [36 original records](potential_sign_inputs.json), left the energy undefined there and applied the original drift bound to reciprocal runs. All 35 tests in that audit passed.

## 6. The acceleration offset is range dependent

The [earlier two values](dynamical_scale.md#3-direct-acceleration-against-the-same-source) permit two different interpolations. The [new matched releases](fall_limit_results.json) use the same interval from L to 3L, both source directions, silent controls and grids of 8, 16 and 32 cells per unit. Take the difference of the two source directions for each body before comparing bodies. The table uses **percent** for all contrasts. The reference load is \(\tau=\kappa L=0.001\). Keep \(L=64\), separation \(6L\).

| Relative load | Offset plus linear forecast | Power forecast | Momentum | Stress | Stationary prediction |
|---:|---:|---:|---:|---:|---:|
| 0.01 | 0.03538% | 0.01886% | 0.035349% | 0.035395% | 0.035346% |
| 0.001 | 0.03494% | 0.00894% | 0.034880% | 0.035324% | 0.034902% |

The momentum mesh sensitivities are 0.000044 and 0.000143 **percentage points**. The first simple extrapolation captures the effect at this range. The second misses both values by much more than the mesh changes. The largest silent momentum drift relative to the force is below \(2\times10^{-14}\) in these two cases. At the smallest load, the fitted matter position gives 0.03354% and the supported radar instrument gives −2.98% after reversal. This comparison still depends on the receiver. The silent station drift relative to the force is 0.0525, so a one-direction radar estimate is especially problematic.

An independent [zero-load calculation](fall_limit.md) weighs the dressed probe source with the incident \(\cosh(x/L)\) mode. The full integral differs between objects even when the unweighted charge equals inertia. Its leading departure is the second moment divided by \(2L^2 E\). These are response coefficients in a limit of nonzero force. Exactly zero driving force would leave the acceleration ratio undefined.

| Range | Leading moment | Full integral at zero load | Momentum at \(\tau=10^{-6}\) |
|---:|---:|---:|---:|
| 32 | 0.139229% | 0.139389% | 0.139630% |
| 64 | 0.034843% | 0.034853% | 0.034880% |
| 128 | 0.008713% | 0.008714% | 0.008807% |

Increasing the range changes the apparent floor by almost a factor of four per doubling. At range 64 the unweighted contrast at the smallest load is only \(4.93\times10^{-7}\) as a fraction. The weighted contrast is \(3.49\times10^{-4}\). Stored b energy explains part of the load dependence. Finite spatial sampling accounts for most of the residual at weak load here. This diagnosis does not establish exact universal motion at any finite range.

### Where the momentum diagnostic fails

With range 64 and distance \(8L\) the smaller-load momentum estimate is 0.03533% with 0.00058 percentage points of mesh sensitivity. At \(5L\) the central-window estimate is −1.351% with 50.31 percentage points of sensitivity. Retain the latter as unresolved. The original early window at \(5L\) gives +0.034893% from momentum and +0.034902% from stress. The cuts are at \(d/2\), so a unit-speed launch disturbance can reach them at 160, inside the central window. The [sampled force](fall_limit_results.json) of the smallest-load X release on the finest grid changes sharply between 160 and 176. This is consistent with contamination at the cut. A causal attribution requires testing a different cut on the same initial data.

## 7. Following matter past a failed reflector

The [independent detector](passage_results.json) uses the circular first charge moment of each species and samples the material phase at that centre every quarter unit. It requires the whole charge distribution. An observer with just a local mark has no automatic access to this information. The second record leaves the first failure in place.

At gap 36, speed 0.01 and stronger feedback, the AB pair shows the following sequence. The first three charge exchanges are timed after moving 0.25 units beyond one another. All three grids follow the charge centres to time 2304 without a failed phase increment or antipodal passage.

| Cells per unit | First exchange | Second | Third | Minimum charge fraction within radius 8 |
|---:|---:|---:|---:|---:|
| 8 | 1181.50 | 1335.75 | 1444.50 | 0.776 |
| 16 | 1180.00 | 1334.00 | 1445.75 | 0.886 |
| 32 | 1179.50 | 1333.50 | 1446.50 | 0.800 |

The local 32-cell mark had failed at 1636. The independently timed passages support recurrent approach, although the late amount of localized charge varies across grids. The same test with XY loses concentration on the two coarser grids and the subsequent passages disagree substantially. The first AB exchange at this launch occurs **after** the long echo peaked at 672. These records alone cannot demonstrate repeated motion during expansion.

The independent charge-centre timing reproduces the AB order transition for the positive lap between 224 and 240. Reversing just the circuit changes that bracket to 272–288. Both senses give 240–256 when the emitter is held fixed and only the gap is replayed. Rigid translation has opposite signs in the two senses. The [null-coordinate identities](passage.md) differ from the explicit operations by at most \(6.33\times10^{-13}\) in the 32-cell AB example. These results explain how an observer's motion enters a comparison invariant under clock recalibration.

For the adverse inward weaker AB release, the longer charge record has 4.55% energy drift at 8 cells per unit. It falls to 0.0113% at 32 and 0.00497% at 48, then increases to 0.0132% at 64. The first three exchanges at 48 and 64 agree to within 0.25 time units, but the finest record loses its phase at 1316.75. No claim about late clock stability follows from the early convergence.

## 8. Six passages during net growth

**No preparation met the strict criterion** of three exchanges and a strictly increasing long echo at every sampled send on all three grids. For the [shorter initial gaps](return_span.md) an exchange requires the two centres to swap sides and move at least one unit beyond one another. Each signal must complete before either clock or mark becomes unusable. The direct ray is sent toward the partner's current position. This requires knowing its side at launch. The long echo keeps its original direction.

The [first comparison](return_span_results.json) failed a [test with identical taps](return_span_test_first.json). A numerical phase increment computed using the complex conjugate could be positive for a repeated value. The [corrected check](span_guard.md) uses differences in the same unwrapped phase that times the signals. All 108 trials were replayed because the original packets lacked raw taps. All five tests passed, including a stalled clock after phase wrapping. The [replay](span_guard_results.json) changed no recorded stopping time or exchange list. The largest change in a common distance was below 0.00000515 cycles.

**Exploratory endpoint test.** After seeing the strict result, we separately asked for positive net long-echo growth from launch and from the first shared send after the first passage. A particularly clear example is AB at gap 20, outward speed 0.01 each, \(\kappa=0.00003\), through send 576. Each grid and both detectors record six exchanges. On the finest mesh the local marks exchange at 221.5, 325.5, 390.75, 459, 509.5 and 557.5. This example was selected from the panel after the comparison.

| Cells per unit | Long growth from launch | Long growth after send 224 | Falling long increments | Sixth exchange |
|---:|---:|---:|---:|---:|
| 8 | +98.87% | +62.80% | 12 | 558.75 |
| 16 | +102.61% | +66.12% | 11 | 557.75 |
| 32 | +103.33% | +66.78% | 11 | 557.50 |

The 32-cell long echo rose from 11.238 to 22.851 cycles. The direct echo ranged from 0.171 to 2.364, ending at 0.804 against an initial 2.353. The largest 16-to-32 changes in these histories were 0.1145 long and 0.0221 direct cycles. The charge-centre timing gave +103.79% long growth. The smallest fraction of either species' charge within radius eight of its centre across grids and sampled dates through 576 was 97.54%. Those two regions can overlap. Both material phases and marks remained usable to 1152 in this preparation. Its finest reciprocal energy drift was below 0.01%.

The 576 endpoint gives \(\beta=-1.51\). The direct distance oscillates and the global signal has intervening decreases. By send 928 the three grids report 20, 22 and 18 exchanges. The later count has not converged. The same gap and kick with off or stronger feedback loses the local mark on all three meshes. A different preparation at rest with b feedback off also gives repeated crossings during net growth, with the original h interaction still present. The effect cannot be assigned uniquely to b feedback. This is evidence for repeated return within a growing net radar record, conditional on preparation and detector. Persistent binding and a sustained cosmological regime remain open.
