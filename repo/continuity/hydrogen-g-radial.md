# The hydrogen 40° count after refining the continuum

15 December 2026 · [Earlier three-wave test](hydrogen-g-channel.md) · [Interactive angle test](../../build/g-radial/angles.html) · [Numerical archive and replay](../../build/g-radial/README.md)

**With the earlier 52 probabilities frozen, seven g functions leave the predicted 40° ratio too high on the larger atom.** At 54.4 eV the prediction on 52 orbitals is 0.470149. Williams measured 0.422 ± 0.042, with Kingston at 0.408. The smaller 43-orbital calculation gives 0.446561 but misses the summed excitation at 10° and two readings at 90°. The first priority remains the measured components that their reference describes. The new predictions fail that requirement.

**The conflict depends on how the continuum is represented.** A new 57-entry fit passes 2,054 correlated checks with the two seven-g targets included. It also satisfies both readings of the 3s figure. It uses the highest calibration setting considered. Keeping the two four-g targets as simultaneous requirements excludes every stationary mixture in the library. One particular path couples the first positive-energy s levels to both 2p and 3s. Changing only s has the predicted sign in all four settings of the other orbitals at J = 5. This is the most promising place to test a different local propagation rule.

[Crossed target tests](#which-target-forces-the-incompatibility) · [Both figure readings](#a-fit-that-passes-both-3s-digitizations) · [Angular response](#could-the-detector-explain-the-40-excess) · [Continuum diagnosis](#locating-the-difference-within-the-continuum) · [Next tests](#what-to-do-next)

**Keep the experimental decisions.** The 40° ratio and the integrated direct 2p yield Q are different observables. The [previous adjudication](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) keeps both James and Williams and a working interval of about 1.917–3.030 a₀². No independent absolute calibration here chooses between them. Every complete calculation in the table falls in the unsupported gap from 2.343 to 2.550. Each output preserves both signed differences. Omitting all Q constraints is a robustness test only.

## Same encounter, same detector, two targets

Start from [Hajduch's local process](../../foundations/five_dimensional_model/five_dimensional_process_model.md). A region holds the incident and outgoing electron channels, the target states and a record of what entered the return paths. In this implementation the wave leaving an encounter can return to it after propagation. It can also leave a distinguishable record in an unresolved channel. The [exchange and propagation assumptions](hydrogen-causal-return.md#the-local-operation) supply the amplitudes. Add indistinguishable paths before squaring, count the released intensities separately and average the singlet and triplet counts in a 1 to 3 ratio. A common mixture of event types sets the measured counts. Divide only after averaging. The model still needs a law for the event probabilities.

The [radial protocol](../../build/g-radial/protocol.md) preserves the 25 calibration inputs at 100 eV and the [52 probabilities](../../build/g-channel/isolate.json) of the earlier H4 trial. That trial was selected using the earlier measurements. No probabilities were adjusted for the first table. The A and H families use respectively (10, 11, 8, 7) and (13, 14, 11, 7) radial functions for s, p, d, f. The final digit gives the number added for g. A complete calculation keeps all open positive-energy exits through J = 112, exchange through J = 32, the return on J = 1 to 16, and the same analytic Born correction. Changing the radial basis changes the approximation to one atom. The repeated comparisons reuse the measurements.

| Target | 40° 2s/2p | 20° 2s | 100° sum | Q | Passes / 64 | Integrated 3s | Passes / 20 at 1 and 1.25 |
|---|---:|---:|---:|---:|---:|---:|---:|
| [A0](../../build/g-radial/full-A0.json) | 0.439721 | 0.120061 | 0.006241 | 2.518166 | 64 | 0.050228 | 15, 20 |
| [A4](../../build/g-radial/full-A4.json) | 0.453795 | 0.119007 | 0.006265 | 2.508264 | 64 | 0.049848 | 15, 20 |
| [A7](../../build/g-radial/full-A7.json) | 0.446561 | 0.119549 | 0.006213 | 2.506841 | 61 | 0.049860 | 15, 20 |
| [H0](../../build/g-radial/full-H0.json) | 0.463847 | 0.123789 | 0.006200 | 2.523237 | 64 | 0.053132 | 14, 20 |
| [H4](../../build/g-radial/full-H4.json) | 0.472052 | 0.121970 | 0.006212 | 2.511650 | 63 | 0.052814 | 15, 20 |
| [H7](../../build/g-radial/full-H7.json) | 0.470149 | 0.122180 | 0.006156 | 2.510777 | 63 | 0.052780 | 15, 20 |

The second-shell column counts the 64 priority readings out of 106 recorded, with Q merged. Using Williams alone costs one pass on every row. The 20° column uses method 2, interval 0.099–0.133, reference 0.100. Method 1 is also kept. The 100° band is 0.00542–0.00660, reference 0.00553. Differential counts use a₀²/sr and integrated counts a₀². For A7 the 10° sum is 7.347825 against 7.35–8.49, reference 7.408. The 90° 2p is 0.00298428 against 0.00300–0.00412, reference 0.00409. The ratio there is 1.715918 against 1.49–1.71, reference 1.59. The three signed errors on A7 in printed widths are −1.004, −1.028 and +1.054. The H7 ratio is +1.146 widths high. Keep each miss, including the small 10° discrepancy.

The [third-shell protocol](hydrogen-g-channel.md#where-the-third-shell-check-fails) uses the **average** calibration uncertainty reported by [Williams et al. (2006)](https://doi.org/10.1088/0953-4075/39/3/023) as a sensitivity range for one shared multiplier. The plotted integrated 3s count is 0.0361101 with tips 0.0329769 and 0.0393083 a₀² in the converted figure. At 1.25 the integrated 3s upper limit is 0.05313314 a₀² from the converted drawing and 0.05311801 from the native vector marks. H0 passes the converted limit by 0.00000070 and fails the native one by 0.00001443. Keep that ambiguity. A7 and H7 lie below both. At scale 1 both earlier printed references, PECS and CCC, pass the 20 bands, giving 0.03591 and 0.03658 for 3s. The H7 trial needs at least 1.24169 to satisfy the converted bands.

The seven earlier forecasts include the three pulse durations. On A7 those seven score 59–62 of 64. On H7 they score 56–61 and all seven miss the 40° ratio. Six also miss 3s at the upper calibration setting. Only the earlier 50-entry example passes all 20 third-shell checks on H7 there. The [detector records](../../build/g-radial/summary.json) distinguish these transfers from the 52-event trial.

## Which target forces the incompatibility?

Here the question changes. Allow a new common nonnegative distribution over all 182,069 stationary choices. Retain the single shared multiplier s ∈ [0.75, 1.25] on the third-shell observations. Probabilities sum to one. Each allowed ratio becomes two linear constraints on counts because its denominator is positive. We can exhibit a strictly feasible distribution or prove exclusion by a nonnegative weighted sum of constraints. [Reproduction and input checks](../../build/g-radial/README.md) · [Fits, signed scores and integer bounds](../../build/g-radial/replacement.json)

The first 1,030 checks use nominal energies. The next 256 also require stability of averaged counts over the earlier incident-energy profiles. The final 768 require stability at 54.3943 and 54.3944 eV on the six **earlier** numerical targets. Those settings are additional computational requirements on shared observations. Only the leading waves at these two offsets were recomputed for the new atoms. Their full detectors enter at 54.4 eV.

| Two added targets in the 2,054-check system | A4 | A7 |
|---|---|---|
| H4 | Excluded even without direct Q | Excluded even without direct Q |
| H7 | 57-entry fit | 58-entry fit with converted 3s marks |

The [earlier result](hydrogen-g-channel.md#the-full-exclusion-and-one-failing-prediction) establishes the upper left entry. For the upper right, inspect the 55 nonzero multipliers of the expanded test with all direct Q constraints removed. None uses A4 or H7. Of the four newer atoms, only H4 at 15°, 40° and 80°, and A7 at 10° and 90°, enter. The other terms use the earlier calibrations and stability checks. The maximum over every column and both ends of the allowed scale is below −0.000004924 in that weighted sum. This proves exclusion even if A4 and H7 are both omitted. The magnitude depends on the normalization of the multipliers.

The [H7 transfer](../../build/g-radial/transfer.json) first kept A4 and omitted H4 and all Q constraints. A 58-entry example meets the 1,945 earlier checks and predicts R40 = 0.463869 on H7. It misses λ at 15° with 0.2200155 against the upper edge 0.220 and the reference 0.2194. A separate 57-entry example passes all 2,028 including the entire H7 panel. It gives R40 = 0.463871 and λ = 0.219990. The [restored Q test](../../build/g-radial/restore.json) checks those same weights on the 26 omitted conditions. All 26 fall between 2.505486 and 2.604515 a₀² and pass the merged interval. This example still fails two H4 and three A7 readings. It uses the converted 3s marks.

For A7 and H7 together, the nominal and folded tests each admit a 53-entry example. Their 2,054-check fit after including the offsets uses 58 entries and s = 1.25. It gives 0.444817 and 0.463964 at 40° and Q = 2.504747 and 2.508500 a₀². Several margins are very small. The 10° sum on A7 is 7.350035 against 7.35 and P90 is 0.00300022 against 0.00300000. On H7, λ at 15° is only 0.00000277 below its upper edge. The fit fails λ on both older four-g atoms and R40 on H4. Keep those adverse transfers.

Requiring **all four** added targets at once permits 55-entry and 52-entry examples for 1,198 nominal and 1,454 folded checks respectively. With both offset settings it fails even after removing all direct Q checks, leaving 2,194 conditions. The nominal fit alone leaves the stability under energy changes open. Importantly, the conflict tracks H4 in these crossed tests. This gives a reason to study the continuum representation. It gives no independent reason to discard a measurement or select a numerical target.

### A fit that passes both 3s digitizations

There is a subtle failure in the 58-entry fit with converted marks. Its H0 integrated 3s value of 0.05313152 exceeds the native upper edge by 0.00001351 a₀² at s = 1.25. We kept both readings of the same figure and required both intervals simultaneously on all six third-shell evaluations. The [resulting 57-entry distribution](../../build/g-radial/native.json) is different from the earlier 57-entry H7 transfer. Each old and additional margin is strictly positive in the integer and rational recheck of the stored data. The six repetitions of a second reading of the same figure give no new independent observations.

| Target | 40° ratio | Q | 3s | Misses among priority second-shell readings |
|---|---:|---:|---:|---|
| A0 | 0.434984 | 2.516011 | 0.050502 | None |
| H0 | 0.458390 | 2.520972 | 0.05311649 | None |
| A7 | 0.444908 | 2.504665 | 0.050151 | None |
| H7 | 0.463967 | 2.508413 | 0.052788 | None |
| A4, held out of this fit | 0.451267 | 2.506061 | 0.050111 | 15° λ |
| H4, held out of this fit | 0.466803 | 2.509296 | 0.052810 | 15° λ, 40° ratio |

The [direct replay](../../build/g-radial/direct.json) reconstructs the six detectors from the stored scattering waves. On the converted fit its 106 pairs of counts and 20 third-shell predictions agree with the library calculation to within 1.2 × 10⁻¹². It independently reproduces the two new detectors on the second fit and scores the four earlier controls. The margin on H0 below the stricter 3s edge is only 0.00000152 a₀². On A7 the 90° 2p count exceeds its lower edge by about 0.000000207 a₀²/sr. H7 is 0.00003345 below the ratio limit. Small numerical or calibration changes matter. The common calibration is still at its allowed ceiling. The two measured absolute scales still disagree. In particular, both new Q values still land in the gap.

This fit answers an existence question on the finite library. It is retrospective. The probabilities were selected after the observations and the extra digitization were known. The original prediction column and the failures on the other targets remain essential controls.

## How the leading waves move

The earlier search found a unique way to repair the H4 ratio by undoing three partial waves. To understand the sensitivity, here only J = 5, 6 and 7 change together on a fixed four-g background. The raw J = 6 number is the integrated 2p contribution before the return and the Born correction. Every ratio in the two right-hand columns includes the other waves and the common probabilities. Only the four-g row describes one common atom across J. [Counts and full interference terms](../../build/g-radial/summary.json)

| g functions on the three waves | Raw J = 6, A | Raw J = 6, H | 40° ratio on A4 | 40° ratio on H4 |
|---:|---:|---:|---:|---:|
| 0 | 0.2340901 | 0.2339337 | 0.436889 | 0.463920 |
| 1 | 0.2319519 | 0.2318968 | 0.446315 | 0.470492 |
| 4 | 0.2327103 | 0.2323763 | 0.453795 | 0.472052 |
| 6 | 0.2325939 | 0.2324390 | 0.461241 | 0.469678 |
| 7 | 0.2326488 | 0.2321482 | 0.448336 | 0.467698 |

The first g level moves from +0.006248 to −0.001401 hartree at the last step. The seven-g J = 6 calculation includes 25 positive and five negative g exits. The A ratio reverses direction. For H, the zero-g substitution still exceeds the integrated 3s upper bound by about 0.00000021 a₀² and the seven-g substitution still misses the ratio. Replacing the rest of the waves raises that last ratio by 0.002451. No hybrid earns credit.

### Same three waves at the earlier offsets

Here the 40° amplitudes include only the three selected partial waves at the indicated energy, with the direct Born term projected onto them. Include interference among those waves. The last column is their contribution to the integrated 3s count. These numbers must not be added as intensities to a different angular background. The two energy offsets are numerical stress tests.

| Target | eV | S40 | P40 | Integrated 3s |
|---|---:|---:|---:|---:|
| [A7](../../build/g-radial/subset-A7-a.json) | 54.3943 | 0.008371707 | 0.127506490 | 0.012207458 |
| [A7](../../build/g-radial/subset-A7-b.json) | 54.3944 | 0.008373832 | 0.127506251 | 0.012210260 |
| [A7](../../build/g-radial/subset-A7-c.json) | 54.4000 | 0.008619658 | 0.127523419 | 0.012440743 |
| [H7](../../build/g-radial/subset-H7-a.json) | 54.3943 | 0.008777117 | 0.127430783 | 0.013291367 |
| [H7](../../build/g-radial/subset-H7-b.json) | 54.3944 | 0.008777996 | 0.127427964 | 0.013292888 |
| [H7](../../build/g-radial/subset-H7-c.json) | 54.4000 | 0.008861512 | 0.127296540 | 0.013420465 |

Across 54.3943 → 54.3944 eV both S counts increase and both P counts decrease. By 54.4000 eV the A value of P has reversed direction. No derivative inferred from the two close settings should be extrapolated to the full energy spread.

### Interference and spin

Use E = S40 − 0.464 P40. For each event, split its complex amplitude change into the change d of the background and the change q of the return. For the old field F the intensity change is 2 Re(F* d) + 2 Re(F* q) + |d|² + |q|² + 2 Re(d* q). The background and return columns below each receive half of the last term. Equivalently contract each amplitude increment with the conjugate of the sum of the old and new fields. This also resolves the contributions by J. All values in this table are signed changes in E in 10⁻⁶ a₀²/sr. The spin weights are already included. The two decompositions each sum to the total up to rounding.

| Transition | Total | Background | Return | Singlet | Triplet |
|---|---:|---:|---:|---:|---:|
| A4 → A7 | −328.57 | −83.84 | −244.74 | −265.59 | −62.99 |
| H4 → H7 | −85.39 | −99.15 | +13.77 | −174.59 | +89.20 |
| H4 → seven g on the three waves only | −193.54 | −120.39 | −73.15 | −159.53 | −34.00 |
| Finish the remaining H waves | +108.15 | +21.13 | +87.02 | −15.06 | +123.21 |

For H4 → H7, the five terms in the expansion are −99.34, +9.33, +0.10, +4.33 and +0.19. Both counts decrease, by 0.00013656 for S and 0.00011029 for P. A lower 2p count offsets part of the improvement. The triplet contribution outside the three selected waves explains the rebound. A4 → A7 is especially sensitive to J = 6, which contributes −235.72 of the total −328.57. The [full signed records](../../build/g-radial/summary.json) close the count changes to within 2.3 × 10⁻¹⁵ in absolute units.

### One more g function or the next angular family?

The [J = 6 probes](../../build/g-radial/probe.json) keep the other waves on seven g. On A the ratio is 0.452637 with six g, 0.446561 with seven, 0.453069 with eight and 0.449475 with seven plus one h. On H the same sequence is 0.469574, 0.470149, 0.469691 and 0.470987. The eight-g step changes the raw 2p contribution by −0.00050512 on A and +0.00070354 on H. These exceed the corresponding absolute six-to-seven changes of 0.00005487 and 0.00029075. The h step moves the H ratio more than either radial step. Neither source of numerical error is under control.

## Could the detector explain the 40° excess?

At 54.4 eV write S and P for differential excitation of 2s and 2p in a₀²/sr. Q is the direct 2p integral in a₀². The measured R40 is S40/P40. H20 and H80 here denote P20/Q and P80/Q in sr⁻¹. Williams reports the three ratios separately from his direct integral. The angular normalization still uses the model's own Q. I checked the [original Table 2](../../build/hydrogen-collision-response/williams1981.pdf#page=17) and [the page image](../../build/g-radial/table.png). Each printed width is two standard deviations. The Kingston values in the same table provide the standard comparison.

| Reading | Observation | Kingston (signed widths) | H4, fixed trial (signed widths) |
|---|---:|---:|---:|
| R40 | 0.422 ± 0.042 | 0.408 (−0.333) | 0.472052 (+1.192) |
| H20 | 0.421 ± 0.008 | 0.414 (−0.875) | 0.41333 (−0.959) |
| H80 | 0.00159 ± 0.00024 | 0.00163 (+0.167) | 0.00182994 (+0.99975) |

[Williams (1981), pp. 1205 and 1209](https://doi.org/10.1088/0022-3700/14/7/014) gives an incident beam angle of about 1° and an electron analyser solid angle of 0.004 sr when measured with the primary beam. The paper reports no detectable effect of setting errors or finite apertures. The [printed exponent](../../build/g-radial/analyser.png) is −3. A circular cap of that solid angle has radius 2.044564°. The paper gives neither a hard bound on the incident directions nor a profile for collecting the scattered electrons. The following limits are sensitivities. The calculation concerns the reduced scalar rates, assuming identical weights for the two exits. It does not reconstruct the photon optics or replace the point criteria.

### Shared angular zero

![A common negative offset decreases R40 and increases the normalized 80° signal.](../../build/g-radial/angles.svg)

[Move both angles together](../../build/g-radial/angles.html) in the fixed trial. At −0.25°, R40 decreases to 0.463970, inside the band. H80 then increases to 0.00184784, outside. Use Q = 2.51164955 a₀² from the same calculation. The external absolute decision is immaterial here.

A much broader class of responses fails. Suppose the whole analyser rotates rigidly through 40°, with the same normalized ray weights relative to the analyser and the same incoming directions. Allow arbitrary weights and correlations between the incoming and outgoing directions. For any one ray the rotation moves the outgoing direction by at most 40°. By the spherical triangle inequality, its scattering angle at the second setting exceeds the first by at most 40°. Write a and b for the angular errors at 40° and 80°. Then b ≤ a. No axial symmetry is required.

For every pair of shifts in ±3.1° with b ≤ a, the [interval calculation](../../build/g-radial/linked-H4.json) gives

    S(40+a) − 0.464 P(40+a) + 8 [P(80+b) − 0.00183 Q] > 0.00035525 a₀²/sr.

Both successful readings would require the averaged expression to be nonpositive. Averaging over any distribution of those ray pairs preserves the lower bound. The factor 8 was selected from the slopes after observing the conflict. Even allowing b − a up to 0.2459° leaves the sum strictly positive. Independent settings can succeed. An offset of −0.25° for R40 and zero for H80 is one example. This limits the conclusion to a shared physical response. The historical data do not establish that all readouts used identical responses.

### A control entirely below 70°

The [earlier audit](../../quantum/electron_current/collision_light/response/distorted_return/README.md) retains the warning about large-angle coincidences. Test the same R40 together with H20. For arbitrary common in-plane shifts inside ±3.1°, the excess S40 − 0.464 P40 plus 0.0071719 times P20 − 0.429 Q exceeds 0.00006456 a₀²/sr. The coefficient uses the slopes at the two upper-edge crossings.

There is an informative exception for rays outside the scattering plane. For a parallel incident beam let u be the cosine of a ray’s displacement from the central direction, and x20 and x40 the cosines of its two scattering angles. Rotation about the common normal gives

    2 cos(20°) x20 = x40 + u.

At a fixed x40 the smallest possible u gives a lower bound for P20 because its polynomial approximation increases with x20. The numerical error is charged separately. Substitution and a Bernstein bound give a positive minimum excess for **every** common ray distribution supported within 1.850°. At 1.851079° a single ray already suffices. It tilts 1.829144° out of the plane with an azimuthal offset of −0.284169°. The resulting H20 is 0.428999992 and R40 is 0.463999997. This is a mathematical example, extremely near the two edges. It lies inside the equivalent circular aperture. The short-angle pair therefore does not justify ruling out arbitrary asymmetric responses throughout that cap. [Geometry and numerical margins](../../build/g-radial/short.json)

### Circular response

Take a common azimuthally symmetric response and first integrate a cap uniformly in solid angle. On H4 the ratio **increases** to 0.473734. Allowing any axial profile within this cap gives 0.472052–0.475334, rounded outwards. Adding a possible one-degree incident spread and requiring only axial symmetry of the combined direction gives 0.472052–0.478508. Even H without g, which passes at the central angle, moves to 0.466098 in the uniform cap. Its earlier point pass stays in the archive. These checks average counts before forming the ratio. [H4](../../build/g-radial/aperture-H4.json) · [H](../../build/g-radial/aperture-H0.json) · [A4](../../build/g-radial/aperture-A4.json) · [A](../../build/g-radial/aperture-A0.json) · [Proof and numerical allowances](../../build/g-radial/README.md#error-accounting-for-the-angular-tests)

On [H7](../../build/g-radial/aperture-H7.json), the uniform cap gives 0.471871. The [same rotating-pair test](../../build/g-radial/linked-H7.json) with coefficient 8 gives a lower bound above 0.00022345. It stays positive even if the relative setting error b − a can reach 0.1513°. At −0.25° the ratio is 0.462068 and H80 is 0.00184586. The 80° penalty survives this refinement. On [A7](../../build/g-radial/linked-A7.json) the same sum has a negative lower bound. This distinction matters because a common offset across experiments was never established.

## Can any event mixture rescue the 40° readout?

Write E = S40 − 0.464 P40 in a₀²/sr. A fit requires E ≤ 0. Withhold **every** direct Q measurement. The 2,027 remaining checks include all the older conditions except these totals and the failed H4 ratio. The 1,945 subset further drops every H4 check. The new H7 prediction is evaluated under exactly these same restrictions. Keep earlier detector settings fixed for all other readings. In this experiment only the new 40° acceptance is unknown. A trial change to all the old angles would require a separate joint calculation.

Each row below bounds **every** probability distribution on 182,069 stationary entries and every common scale in [0.75, 1.25] allowed by that row. The [continuous angular calculation](../../build/g-radial/README.md#error-accounting-for-the-angular-tests) bounds the response by a line in t = (1 − cos α)/(1 − cos 3.1°) below every ring average. The first two numeric columns are lower bounds at its endpoints. Their smaller value also bounds the average over **any common axially symmetric response** supported inside 3.1°. The third column lets each event choose its own ring weights. Values are rounded down and multiplied by 10⁶.

| Predicted atom | Prior checks | Center | Lower line at t = 1 | Independent profiles |
|---|---:|---:|---:|---:|
| [H4](../../build/g-radial/shared-H4.json) | 2,027 | 204.61 | 274.46 | −688.50 |
| H4 | 1,945 | 15.82 | 74.01 | −875.73 |
| [H7](../../build/g-radial/shared-H7.json) | 2,027 | 69.22 | 126.56 | −825.10 |
| H7 | 1,945 | −116.07 | −43.02 | −1001.34 |

Thus H4 fails even after withholding all H4 conditions. H7 fails when the other H4 conditions remain in the comparison. A negative lower bound cannot establish feasibility. The event-specific relaxation still gives an exclusion when the support is reduced to 1.451° on H4 and 0.843° on H7 for the 2,027 checks, or 0.404° on H4 for 1,945. These smaller limits use the minimum endpoint of the lower line for each event and interpolate back toward the center. All conclusions condition on the numerical amplitudes, the event catalogue, the older energy stability checks and the specified shared calibration. The bounds cover neither arbitrary dynamics nor general independent detector settings.

## Why the same two paths affect 3s and 40°

The largest two extra 3s contributions on H4 are from stored events 12 and 13. Both use the same local probe, strength 0.01616037089 fixed by the earlier calibration, the same parity convention, and the same treatment of an unresolved positive-energy cell. The path length changes from 3.5π to 4.5π Bohr. The trial weights are 9.56426% and 2.50667%. The [population test](../../build/g-radial/weights.json) asks how much freedom there really is. Each row has a strict feasible example and independent integer bounds on the two weights and their difference. All direct 2p integral constraints are withheld here. Intervals below are outer bounds rounded outwards in percentage points.

| Retained conditions | Short | Long | Short minus long |
|---|---:|---:|---:|
| Earlier 1,696, before the new atoms and third-shell extension | 6.105–11.443 | 1.611–3.471 | 3.243–9.247 |
| 1,945, all H4 withheld | 8.524–9.863 | 2.133–2.874 | 5.832–7.576 |
| 2,027, only H4 ratio withheld in addition to Q | 9.210–9.667 | 2.310–2.686 | 6.619–7.284 |

Equal probabilities for these two entries are excluded on each row. Even the 1,272 folded checks on the two four-g targets and earlier controls force a difference above 4.3590 percentage points with every Q condition withheld. The 1,020 nominal checks alone give inconclusive individual lower limits. However, the attempt to set **both** to zero is excluded by a separate 47-term sum over the remaining 182,067 choices, even without Q. [Folded bound and joint omission](../../build/g-radial/replacement.json) This is a property of the library, whose other path options are discrete. It does not imply a measured microscopic asymmetry.

### Independent reconstruction of the returning column

For each spin and partial wave, b is the incoming scattering column, o the projected outgoing probe and u its normalized component magnitudes with the parity sign. Set r = 1/(1 + κ‖o‖²/8) and τ² = 1 − r². The diagonal leg D uses exp(i p L) times sinc(Δε L/(2v)), with sinc(x) = sin(x)/x. The bin width Δε is zero for a bound state. p and v are the channel momentum and group speed. A round trip is D(I − 2uuᵀ)D. Eliminating the repeated round trips by a rank-one inverse gives

    C = I − rD²                 w = C⁻¹Du
    β = Σᵢ uᵢ² (1 + rDᵢ²)/(1 − rDᵢ²)
    η = wᵀ b                    y = (rI − D²) C⁻¹ b + 2τ² w η/β.

The transpose in η has no conjugation. Each nonzero term in β has positive real part since |rDᵢ²| < 1. For a bound exit |Dᵢ| = 1, so the first term alone preserves its uncorrected modulus. The second mixes ground, bound and continuum channels. The same scalar η/β affects both 2p and 3s. The [independent calculation](../../rip_queue/radial_pair.py) checks this formula against the dense solve, including released flux, and applies the same Born correction to the observed channels.

| Atom | Extra 3s from short | Extra 3s from long | Share of all extra 3s | Short change in E | Long change in E |
|---|---:|---:|---:|---:|---:|
| [A4](../../build/g-radial/pair-A4.json) | 0.001952 | 0.006033 | 50.14% | +0.000074 | +0.001833 |
| [H4](../../build/g-radial/pair-H4.json) | 0.004554 | 0.006475 | 60.45% | +0.001067 | +0.001948 |
| [A7](../../build/g-radial/pair-A7.json) | 0.001959 | 0.005786 | 49.67% | +0.000129 | +0.001692 |
| [H7](../../build/g-radial/pair-H7.json) | 0.004630 | 0.006147 | 60.14% | +0.001265 | +0.001787 |

These are weighted changes from the same background in each calculation. The longer path produces a larger 3s increase despite its smaller probability. The **difference between H and A** is more sensitive to the shorter one. On seven g functions its contribution changes by +0.002671 a₀², compared with +0.002920 for the entire 3s prediction. Other terms can cancel.

### Locating the difference within the continuum

For the additional signal from the short path, compare H minus A. At each J write the mixing term as N/β. Use the exact identity

    Δ(N/β) = mean(1/β) ΔN − mean(N) Δβ/(β_A β_H).

Here mean takes the arithmetic average of the two complex values. Resolve Δβ by the orbital group in its sum. Multiply the amplitude increments by the conjugate of the sum of the two complete fields and take the real part. This gives the intensity difference including interference. At 40° use the coherent angular field with its full exterior remainder. For the integrated 3s total do this separately in each J. Subtract the change in the background intensities and apply the same event probability. The resulting signed terms add exactly. Their allocation depends on this choice of product identity. [Calculations by spin, level and J](../../build/g-radial/resolve.json)

| g functions | Short-path change in 3s | From positive s in β | Short-path change in E | From positive s in β |
|---|---:|---:|---:|---:|
| 0 | +0.002692 | +0.002572 | +0.001072 | +0.001383 |
| 4 | +0.002602 | +0.002516 | +0.000993 | +0.001246 |
| 7 | +0.002671 | +0.002574 | +0.001136 | +0.001403 |

On seven g functions, the positive s term gives 96.37% of this path's 3s difference. At 40° the corresponding term exceeds the net change. The positive p and d terms contribute −0.000165 and −0.000137 respectively. The positive g term contributes only +0.0000012 there. This comparison varies the lower orbitals at fixed g size. The effect of varying g at fixed lower orbitals is a separate question.

There is a concrete reason to inspect the first s continuum cell. For the short path on A7 its target energy is +0.033155 hartree and its leg phase is 18.82823 radians, just 0.02133 below 6π. The factor 1 − rD² in the denominator is small there. At J = 5 its triplet contribution to β has modulus 2.794. On H7 the first two s cells have energies +0.006688 and +0.072043 hartree, phases 18.99744 and 18.57682 and corresponding moduli 0.374 and 0.256. These are levels of a finite radial approximation. Evidence for a physical resonance would require stability under changes in continuum resolution and agreement with independent energy-dependent observations.

### Check the diagnosis with new calculations

The decomposition suggests that changing just the s radial basis will raise the short-path contribution to 3s. The [crossed test](../../build/g-radial/cross.md) set that expectation before computing six intermediate atoms. At J = 5, use every combination of 10 or 13 s, 11 or 14 p, 8 or 11 d functions. Keep seven each of f and g. Solve the coupled scattering equations anew at every intermediate combination. For each family there are four comparisons changing only that family. The [complete results](../../build/g-radial/factor.json) include both endpoint replays and all eight sector calculations.

Changes from the smaller to the larger radial set are in 10⁻⁶ a₀². The endpoints shown are rounded to the nearest 0.1 in these units. The 3s column for the short path gives its weighted increase relative to the background. The last two columns include the whole 52-event distribution, including the background.

| Changed family | Raw 2p | Short-path additional 3s | Total 3s | Total 2p |
|---|---:|---:|---:|---:|
| s | −46.1 to −16.7 | +886.4 to +933.4 | +818.5 to +866.5 | +4516.5 to +4713.7 |
| p | +76.9 to +84.4 | −53.4 to −25.6 | −116.6 to −63.5 | −1424.6 to −1360.3 |
| d | −1854.4 to −1825.8 | +20.5 to +58.5 | +30.3 to +65.1 | −1983.8 to −1834.9 |

**All four s comparisons have the predicted sign.** For the raw 2p contribution, the largest effect is from d. After including the returning amplitudes, increasing s gives the largest effect in both 2p and 3s, with a sign reversal in 2p relative to the raw change. The factors share the same fitted probabilities. This isolates an important sensitivity of the operation. It does not show convergence of the angular observable. This comparison is restricted to J = 5.

## What to do next

1. **Resolve the positive-energy s contribution at J = 4, 5 and 6.** Keep the two path lengths, the 100 eV inputs, the original 52 probabilities and the new 57-entry fit fixed as distinct controls. Change the spacing and placement of the first continuum cells independently of the size of the bound basis. Track the complex β, 2p and 3s together. A physical effect should be stable against arbitrary movement of a cell boundary. A large change concentrated near a computed phase of 6π would implicate the way the model propagates unresolved energies.
2. **Test a finite return rule that carries the same unresolved energy through successive visits.** The current operation projects onto one averaged leg at each step. For a finite set of energies in each interval, keep the energy label during propagation, state which records stay distinguishable at the detector, and verify probability conservation before scoring. The phase average of repeated propagation and the repeated product of the one-leg average can differ. This is a proposed physical test. The present results do not determine the correct rule.
3. **Repeat the complete angular detector before crediting recovery.** Cross the next g and h changes with the s comparison. The first priority measurements are the 10° sum, 15° λ, 20° 2s, 40° ratio, 80° normalized 2p, both 90° checks and the 100° sum. Keep the two absolute measurements, both readings of 3s, the other third-shell counts and all earlier energy and calibration controls. Seek independent evidence on the shared calibration before interpreting a fit at its endpoint.

## Checks and limitations

The [reproduction archive](../../build/g-radial/README.md) contains 260 new wave files. D1, D2, Brain and the local solver used the same target and response code. Interrupted controller jobs were resumed or reassigned. All sectors were verified, including the remote checksums. On the six complete detectors the largest recorded scattering, normalization, reciprocity or projection discrepancy was below 1.33 × 10⁻¹¹. The continuous angular tests have separate approximation and rounding allowances. These checks cover arithmetic and the stated discretizations. They give no upper bound on the physical error from the truncated radial basis.

The 62 radial and 47 previous g-channel tests pass. The 123 focused simulator controls and 960 simulator tests pass. The [ideal](../../build/g-radial/ideal.md) and [stage-survival](../../build/g-radial/stage-survival.md) tables and priority registers match the earlier archive byte for byte. Both still cover 261 cases and keep the 52 open targets, including three unscored targets, and two merged decisions. The new fits are research diagnostics. The original measurements, standard comparisons, model failures and simulator status remain in force.
