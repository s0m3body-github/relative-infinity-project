# What a pair of extended clocks can establish

24 December 2026 · [Prior predictions](crossed_forecast.md) · [Proofs](clock_mechanics.md) · [Reproduction and diagnostics](runs.md#clock-moments-and-crossed-returns)

## 1. Derivatives measured two ways

A change in the energy of a stationary object measures the integral of the external field against its source. Its clock reads the **charge derivative** of that integral. With unit-speed, isolated, stress-balanced inertia equal to rest energy, this gives \(K=d(EB)/dE\). The [derivation](clock_mechanics.md) states the boundary, regularity and external-work hypotheses. It applies to a whole family. Equal clock coefficients at two charges alone cannot identify equal forces.

At fixed charge perturb the external log scale by 1, \(x^2/2\), or \(\cosh(x/L)\), with \(L=32,64,128\). For each drive solve the linearized boundary problem for the frequency response. In a separate solve change the charge at zero drive and integrate the induced change in source. The [tangent results](moment_tangent_results.json) cover six angles, both box choices and three couplings. On the finer calculation the largest absolute discrepancy is \(1.42\times10^{-11}\) or less. The largest change in directly measured response between resolutions is \(7.44\times10^{-10}\). These are numerical comparisons, without a rigorous error enclosure.

All differences below are second angle minus .60. The mechanical sign convention follows the signed source ratio, so the magnitudes can be compared with the author's forecasts. R is the source weighted by the incident mode divided by independent translational inertia. The last column uses the full integral.

| Source | Second angle | ΔK | ΔB | ΔB / 64² | ΔR at 64 |
|---|---:|---:|---:|---:|---:|
| Bare | .85 | +.4734310494 | −.580128367 | −.000141633 | −.000141676 |
| Bare | 1.29877495384 | −2.67 × 10⁻¹¹ | −.932739425 | −.000227720 | −.000227776 |
| Reciprocal h | .85 | +.141363263 | −.369022980 | −.000090094 | −.000090109 |
| Reciprocal h | 1.29877495384 | −.899331755 | −.642820518 | −.000156939 | −.000156954 |

The bare matched pair gives the predicted approximately 1.61 times larger mechanical difference while suppressing the leading clock difference. At finite range its clock difference remains \(+1.65\times10^{-7}\). The tiny second-order residual is consistent with the precision of the rounded input and numerical solution. The [classification](clock_mechanics.md#3-classification-on-the-bare-branch) gives a stronger result for exact matching.

Holding the external potential weight at zero instead of two leaves the same equilibrium at zero drive. Its uniform clock differences become −.0329569 and −.0737585. The corresponding mechanical differences already exist at infinite range. The full reciprocal h source restores the uniform response and changes the curvature response. This experiment takes the external b as prescribed. It does not test the inertia of a self-generated b cloud or replace the [independent momentum measurements](order_findings.md#6-the-acceleration-offset-is-range-dependent).

**Two initial test failures.** The [first finite-increment run](moment_link_results.json) and [test log](moment_link_first.txt) remain available. The endpoint test used EB instead of \(I_2=2EB\). The coarse frequency derivative missed unit response by \(1.82\times10^{-6}\) in one test. At .40 the coarse bare curvature derivative also missed the original numerical thresholds. Correcting the moment normalization and rerunning the clock test at the finer settings preserved the clock tolerance. Direct differentiation removed step-size subtraction. The largest difference of the refined finite-increment clock readings from the independent linear system is \(2.78\times10^{-8}\) or less. All six follow-up tests passed.

## 2. A crossed signal order removes one ambiguity

[Two moving observers](crossed_echo.md) · [Launch-by-launch readings](crossed_echo_results.json) · [Replay audit](crossed_audit_results.json)

On a fixed coordinate ring let the positive direction be the outgoing reflection ray. The observer performs local reflection then a negative lap, or a positive lap then local reflection. With \(v=t+x\), the difference in final v is exactly minus twice the reflector's signed displacement between reflection events. The observer determines its sign by which sequence finishes first. Acceleration changes the elapsed phase, and can affect which operations are available. For the same launch event and lifted branch, it cannot change the criterion. This is a measurement relative to the ring. Even a rigidly translating pair can give a nonzero result.

With the light, .01, gap-20 preparation, a ray from A sent at zero reflected at 20.151 and 115.402 in the two sequences. B displaced by −.749155 along the first launch direction. The final null difference was +1.498309 and the arrival difference was +.174733 A cycles. Across the entire panel the null identity had maximum residual below \(4.0\times10^{-13}\). Recalibration did not reverse any resolved order. The velocity, stationary, reversal, rigid, clock and unavailable-image synthetic tests all passed.

| Detector and emitter | Valid out of 145 on finest grid | Image unavailable | Positive / negative | Common launches across meshes | Sign disagreements |
|---|---:|---:|---:|---:|---|
| Local mark A | 78 | 67 | 60 / 18 | 75 | 548 |
| Local mark B | 79 | 66 | 61 / 18 | 75 | None |
| Charge centre A | 80 | 65 | 62 / 18 | 75 | 304, 548 |
| Charge centre B | 79 | 66 | 60 / 19 | 75 | 548 |

The signs use each launch's orientation. Near passage the reflector can be behind the emitter on the second local send. Inserting a different image would change the experiment. No sign was imputed. The largest 16-to-32 change in the local null differences on common launches was .2343 for A and .3264 for B, rounded upward. This sensitivity of the worldlines is distinct from the numerical residual of the identity.

In the crossed replay all selected six-passage direct and long histories reproduced exactly. The later velocity code reproduced the first 37 long echoes within 8.3 × 10⁻¹¹ cycles. The overall replay retained an adverse flag. For AB released from rest with b feedback off, the 16-cell long mark first exceeded the \(10^{-7}\) cycle comparison at send 720 and the charge reading at 736. The worst difference was −.000815213 charge-centre cycles at send 928. The 32-cell charge echo first exceeded tolerance at 816. The compared runs were on different hosts. This association alone identifies no cause. The audit ran 46 test instances successfully.

## 3. Instantaneous scales and the two-lap instrument

For feedback off, unit signal speed and initial rest at zero, \(\ddot b=-U'(b)\) with \(U_\pm=\Lambda e^{\pm 2b}\) gives \(b_\pm=\mp\log\cosh(\sqrt{2\Lambda}\,t)\) by substitution. With \(a=e^b\) their product in scale is one. On the growing branch \(d\tau=a\,dt\) gives \(a(\tau)=\sqrt{1+2\Lambda\tau^2}\). The homogeneous solution grows indefinitely in this model. This statement assumes no feedback and gives no stability result for embedded clocks.

For the actual signal records \(1/\sqrt{2\Lambda}=384\). The initial interval is [0,2L] and the final one is [576−2L,576]. Use primitives \(384\sinh(t/384)\) and \(384\arctan[\sinh(t/384)]\). The product of normalized radar ratios is the product of means on the final interval **divided by** that on the initial interval. Cauchy–Schwarz bounds the two products separately. It does not alone order their quotient.

| Pair and L | Integrated homogeneous scales | Stationary finite-ring clocks | Recorded product |
|---|---:|---:|---:|
| AB, 48 | 1.003947195 | 1.002297543 | 1.002318531 |
| XY, 48 | 1.003947195 | 1.002203192 | 1.002230351 |
| AB, 96 | 1.013667243 | 1.013664061 | 1.013667388 |
| XY, 96 | 1.013667243 | 1.013663864 | 1.013670753 |

[Initial comparison](moment_link_results.json) · [Finite-ring hypothesis](rolling_window.md) · [Independent stationary quadrature](rolling_window_results.json)

The short-ring discrepancy is concentrated in the contracting branch. Its AB final-to-initial ratio was .480120241, versus .480903456 from the integrated homogeneous scale. At fixed mass m the frequency on a ring obeys \(\omega(m,L)=m\omega(1,mL)\). In the contracting preparation the clock therefore samples a smaller effective ring and its periodic tails. Integrating independently computed instantaneous equilibria gives .480111998. The AB short-ring product residual shrinks from −.001628664 to +.000020988. The same test also helps XY at 48. At 96 the product prediction gets slightly worse for both pairs. This follow-up was chosen after seeing the mismatch. The direct simulations are time-dependent and the stationary calculation neglects dynamics. The remaining differences cannot be assigned uniquely.

## 4. Restoration, winding and loss of the instrument

[Study design](ring_escape.md) · [480 trajectories and eight tests](ring_escape_results.json) · [Joint comparison](ring_balance_results.json) · [Additional resolution and cadence](ring_check_results.json)

**The original six passages are not repeated laps.** On the 96-unit ring the unwrapped charge separation has maximum absolute value 20.34401 on the finest original mesh through 1152, well below the first antipode at 48. All three resolutions give no change of relative image. The marked crossing times through send 576 reproduce the archived list. The pair begins by moving apart. Its gap peaks at time 34 and first falls below 19.95 at 69.75 on the two finer grids. At least 97.53% of each charge remains within eight of its own centre through 576 at the sampled times across the three grids. The two regions can overlap. Charge labels cannot by themselves certify unchanged internal states.

For the original light AB outward speed .01 and gap 20, the following are 32-cell results. The radar column measures the change in the long echo from send 0 to send 576. Each final signal still has to get home.

| Ring | First maximum | Marked passages to 576 on each mesh | Long radar growth | Interpretation |
|---:|---:|---:|---:|---|
| 96 | 20.344006 | 6 | +103.33% | 11 falling increments |
| 144 | 20.343995 | 7 | +144.56% | Late energy drift, prefix only |
| 192 | 20.343992 | 8 | Unavailable | Local position jumps before reception |

The first turning point is insensitive to length at this scale. The later count and the long echo are sensitive to length. The mean source density also changes when the same pair occupies a longer ring. All three grids agree on the respective counts within each of these preparations. The earlier unresolved 20/22/18 late mark counts on the original ring remain unresolved.

**Time of failure matters.** On L=144 the additional 1/8-cadence measurement at 32 cells per unit receives the last echo at 865.94. Energy drift stays below .00857% through the bracketing energy sample. It first exceeds 1% at 1108 and reaches 10.1% over the full record. The local phase also fails at 1115.5. At 48 cells per unit the full relative drift is below .008% and the measured growth is +144.565%. The original failure remains excluded from the full-window comparison. On L=192 the position of A selected by a core zero moves by more than light can travel in a single sample near 635.5 on the three finer grids. This is failure of a mark as a worldline. At 48 the charge detector would have returned at 961.70 with +158.69% growth. It cannot replace the local mark. On L=96 the 48-cell growth is +103.50% and the clock remains readable to the horizon.

**Identity and energy accounting.** In the original light AB case the finest translated initial-profile overlaps at 576 are .883 and .937. The full-record minima are .624 and .823. A fixed-width comparison includes genuine change of scale. The maximum absolute total-charge error over the panel was below \(5.78\times10^{-14}\). Three trials exceeded the 1% full energy threshold, including the two 192-unit AB gap-24 cases listed in the [flags](ring_escape_results.json). Over the first 44 units of the original 32-cell case the signed outward b flux was −.01470335, and the outward-only h flux was .00001211. The conservation residual was about \(3.38\times10^{-7}\) in energy units. The negative signed result includes inward energy supply. The two cuts do not measure permanent energy loss to radiation.

**Across the panel**, 117 trials reached the antipode, 12 accumulated a full relative lap from launch, 98 local records stopped on speed, six on phase, and 259 reached the horizon with the local instrument. Among 22 preparations giving three or more marked passages and both long echoes on all three meshes, none passed the monotone-growth criterion. Nine had positive net change on all meshes with concordant counts, no early winding and acceptable charge and energy checks. Three of the nine had static b. For example, static AA at gap 20, L=192 and speed .015 gave three passages and +2.05% on the finest grid. Net operational growth can arise even with a static background. This is a control on causal interpretation.

For the separate rest control with b feedback off, changing a single initial real port amplitude to the next larger representable value changes the 16-cell charge echo by up to .0009662 cycles, yet by less than \(10^{-10}\) through send 576. The negative perturbation gives a smaller change. Repeating unchanged reproduced the more recent long readings within \(8\times10^{-14}\) cycles. This shows late sensitivity sufficient to account for the scale of the [historical mismatch](crossed_audit_results.json). It does not identify which microscopic difference initiated it.

## 5. A first excursion is different from escape

The frozen coordinate cut is 40 before return below d−.05. Of 480 trials, 162 had a radius-first outcome and 204 ever registered 40 on the local radar in initial calibrated units. These are different protocols. At AB gap 20 with light feedback, .03 returned first and .05 reached 40 first on all three lengths and all grids. The 144-unit panel fails the full energy gate. Without b feedback the .03 example on L=96 was still unresolved at 1152. In the 192-unit light case at .05, the fine trajectory reached 40 at 314.75, turned near 47.943 at 696.75 and had not returned by 1152. Extrapolating the outward leg alone would miss the turn.

For the static equal-body control the following sampled brackets agree on L=96 and L=192 across all three grids. They require a monotone sequence of resolved outcomes. Ratios divide brackets conservatively, without treating midpoints as measurements.

| Gap | Per-body speed bracket | Ratio to gap 20 | Predicted ratio for 40 | Predicted ratio for infinity |
|---:|---|---|---:|---:|
| 20 | [.030, .050] | Reference | 1 | 1 |
| 22 | [.020, .030] | [.40, 1.00] | .7771 | .7788 |
| 24 | Unresolved | — | .6030 | .6065 |
| 28 | [.010, .015] | [.20, .50] | .3598 | .3679 |

At gap 24 the .02 case reached 39.436 on the 192-unit fine grid by 1152. The available intervals are too broad to select either prediction. The [prospective refinement](excursion_limit.md) fixes the absolute force amplitude from the tail and inertia of a single undisturbed object, extends the time limit and follows moving pairs beyond a first radius hit. It does not define escape to infinity on a ring.

### Extended time changes the interpretation

The [first nine completed records selected for these two questions](excursion_early.jsonl) resolve two ambiguities. The [completed comparison](operational_binding.md#4-limits-on-escape-claims) now covers all 384 trajectories.

| Cells per unit | AB L=192, .05 reaches 40 | Maximum gap | Return below 19.95 | AA L=192, d=24, .02 reaches 40 |
|---:|---:|---:|---:|---:|
| 8 | 315.75 | 47.87438 | 1393.75 | 1256.50 |
| 16 | 315.00 | 47.92922 | 1377.25 | 1248.75 |
| 32 | 314.75 | 47.94294 | 1373.50 | 1246.75 |

The AB pair crosses the cut and returns on every mesh without reaching the antipode. Its fine-grid energy drift through the return is .03691% or less. This is a counterexample to identifying radius-first with escape. The static AA case also reaches the cut on L=96 at 1254.25, 1246.50 and 1244.50 respectively. These events all fall outside the original horizon of 1152. In these follow-ups the position comes from the full charge distribution. No new radar reading or permanent orbit is inferred.

All experiments are tests of the specified one-dimensional equations. The [full regression](crossed_regression.json) passed 980 simulator tests. Both preparations retain 132 joint passes, 83 joint gaps, 33 reference-only passes, 13 project-only passes and 52 open components. No new measured GR/SR parity is claimed.
