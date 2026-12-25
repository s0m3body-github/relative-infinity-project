# Physical Observability and Predictive Information

**Relative Infinity™ · [Programme](programme.md) · [Research cards](cards.md) · [Manuscript for review](physical-references.md) · [Review decision](review-decision.md) · [Receiver theory](receiver-paper.md) · [Validation register](validation.md)**

**A fresh detector can read a retained physical reference.** One terminal velocity identified both changes in three successive binary signs on [64 histories with hidden timing variations](memory-record.md). The two earlier detector records were unavailable. Replacing the rotor just before the last shot removes the earlier information. A shared unknown orientation keeps every absolute sign at chance. The [wider pilot study](numerical-review.md#how-many-coordinates-are-needed) required two sampled coordinates under its error model. [Exact bound](physical-references.md#2-a-persistent-orientation) · [Pilot uncertainty and shared orientation](sequence-record.md) · [Independent implementation and signed exclusions](numerical-review.md)

**Can a pilot restore a useful reference?** In [three successive sign measurements](restore-record.md), a decoder trained on externally timed pulses recovered every sign across 32 held-out histories of a moving apparatus. The old one-sample decision fell to chance on use two. No site met the 24-unit relative hold criterion. This assumes a pilot prepared in relation to the new source. A hidden common half-turn at probability one half removes absolute sign information. The original controller missed four third-use appointments. Keep them in the denominator.

The [mechanical study](hold-record.md) proves the two-thirds optimum for the specified uniform ensemble with prescribed preparation. A moving controller gave a small conditional excess measured by two numerical methods. The [right-angle study](weak-record.md) supports a fifth-order response and retains all seven failed light-rotor histories.

**What must the calibration share?** A [random hidden reversal](reference-record.md) makes the sign unreadable at 50% reversal probability. A shared, even unknown, orientation recovered every sign on the tested pairs. A [dynamical reference](rotor-record.md) could also work for a second shot after 24 model units of free drift at two inertias. An initial right angle hid the initial projection but allowed a later contrast when the projected current interaction was active. Seven momentum failures block the lightest-reference comparison.

**What can a physical receiver learn?** On the tested grid of 96 possible input states and couplings, the oscillator supplied with an original and a swapped copy still needs one extra bit to forecast the coherent clock and zero to forecast the centroid. A coherent quarter turn instead of a swap separated all 96 in the simulation. A [different coupling inside the instrument](closed-record.md) resolved the phase signs on one copy and lost the distinction between the two endpoints. These findings are model-specific.

[Preparation design](design.md) · [Energy and detector record](closed-record.md) · [Nonlinear fibre proposal](fibre-pilot.md) · [Joint recovery](validation.md#computational-capacity) · [Registered forecasts and all runs](runs.md)

**Working report · 25 December 2026 UTC · 90-day investigation launched 24 December**

Can one observer see identical resting waves, including their absolute frequencies, and predict their clocks without having enough information to predict their motion? **Yes in two specified wave models, for the sampled tasks below.** The stronger example keeps every interaction coefficient fixed. Physical realization, rigorous numerical bounds over the full interval and independent specialist review are open.

[Blind results and measurement costs](active-findings.md) · [Physical alternatives](alternatives.md) · [Assessment](physics.md) · [Predictions and execution receipts](runs.md) · [Bound and assumptions](information.md) · [Field experiment](energy-findings.md) · [Optical feasibility](lab.md) · [Question for a reviewer](review.md)

**New result.** A blinded observer estimated an unknown continuous preparation, its branch and an unknown coupling from two complex pulse readings and a calibrated current. The [public predictions](blind-predictions.json) preceded the opened test on a different drive with two preparation settings. [All 48 target readings](reveal_results.json) met their tolerances on 12 ordinary trials. The observer abstained on three controls. Fixing the coupling at one third missed 39 readings. This identifies a parameter of an assumed law. Precision, intervention and control of the preparation matter.

In a [separate test of any decoder](active-findings.md#an-obstruction-for-every-decoder), each of three designed pairs admits an identical coarse pulse record. Predicting the position of a new copy within two millionths costs zero additional bits per pair in the original arm and one bit after a quarter turn of the preparation phase. One example holds the law fixed, another holds the state fixed and the third changes both.

## 1. What the observer receives

The observer knows the input protocol, calibration and pre-release detector history. An informed encoder can supply one fixed-length message. The decoder must forecast all 65 readings at $t=j/64$ through time 1, without updates. The allowed absolute errors are $10^{-4}$ in normalized central phase rate and $10^{-6}$ in whole-density position. Both were selected before testing. A single common prediction works for a pair exactly when every difference is at most twice its allowed error. The midpoint works even at equality.

These are two separate prediction tasks. Agreement as clocks means one forecast meets the rate tolerance for both preparations. The rates can differ. The setting does not imply identical integrated counts, entire waveforms or perfect indistinguishability by every detector. Calibration is available before release. A receiver handed the missing label can already select the correct history.

## 2. First test with two interaction laws

The [public protocol](forecast.md) gives the massive Thirring and rescaled Kerr coupled-mode equations. The same resting complex profiles solve both because the directional current vanishes. At release the mass coefficient switches to $1+\delta\tanh(x/2)$, with $\delta=\pm0.04$. The input angle is 0.85. Differences below are Kerr minus Thirring for the positive drive.

| Check | Result | Decision |
|---|---|---|
| Initial power, absolute frequency, acceleration | Same profiles, angular rate 0.659983145885, acceleration −0.0160519803124 for both | Matched |
| Leading displacement | Predicted $C=0.0003794571674$ in $Ct^4$. At 1/16 and 1/8 the quotients are 0.000379622652 and 0.000380115286. Doubling exponent interval 4.00134–4.00240 | Passes the registered onset test |
| Position at 1 | +0.0004041875162, numerical allowance $5.13\times10^{-12}$ | One bit, first needed at 18/64 |
| Normalized rate at 1 | −0.0000717524593, numerical allowance $5.54\times10^{-10}$ | Zero bits through all 65 samples |
| Reversed gradient | Position difference changes sign. Rate difference retains its sign | Within numerical allowances |
| [Additional rate prediction](clock-forecast.md) | At 1/8 the magnitude of the fourth-order quotient is too large for the 5% window | **Failed for both signs** |

Both centres start moving left under the positive drive. The positive difference says the Kerr centre is farther right. The position separation rises from 0.00000190343 at 17/64 to 0.00000239449 at 18/64, straddling the two-error threshold. The [computed record](matched_results.json) retains the signed histories, crude second differences, velocity estimates and the independent release identity. The rate forecast failed even though the doubling exponent met its criterion. A [retrospective local series](series_results.json) recovers the predicted fourth-order coefficient. Adding the sixth-order term at 1/8 changes the discrepancy from $+6.58\times10^{-10}$ to $-1.93\times10^{-11}$, within the numerical allowance. The original failure stands.

The angle 1.30 and length 1 controls need a rate bit by samples 51 and 64 respectively. Zero drive gives no motion split. A gradual switch moves the first position split to sample 25. A 0.001 mismatch of the occupied Kerr angle changes the raw calibration by −0.00075161 and leaks the distinction. An off-centre coherence reading already changes at second order. Its detection deadline depends on its own precision.

This comparison hides the occupied species or equivalently the active scalar law. It does not isolate a hidden preparation within a single scalar equation.

## 3. The same effect within one fixed interaction

The [second protocol](hidden-state.md) changes only the initial mixing phase of a two-component wave. A receiver sees the complex sums in each propagation direction and the sum of powers. An inaccessible difference port carries a relative phase. The entire visible rest history and raw frequency agree. For $p=\sin^2(\theta/2)=j/8$ the leading motion difference from $p=0$ is $Cp^2t^4$. Each of the seven interior states passed the signed short-time test on both drives. Linear interpolation $Cp$ failed for all seven. The endpoints were already known.

Across the nine preparations the smallest pairwise maximum position gap was $6.49416\times10^{-6}$, above $2\times10^{-6}$. The largest rate gap was $7.51105\times10^{-5}$, below $2\times10^{-4}$. The [original vector solver](vector_results.json) and a [separate characteristic solver](stream_results.json) agree. **One rate history suffices. Nine position histories require four fixed-length bits.** Conjugate mixing phases can have identical total-density motion and different coherent rates. With the extra interaction turned off the dependence on composition disappears within resolution.

The second solver doubled the sampling density after the first result. On that schedule the minimum number of position labels changes as follows, for both signs.

| Sample index out of 128 | 0 | 35 | 43 | 49 | 52 | 56 | 60 | 69 | 97 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Position labels | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
| Fixed-length bits | 0 | 1 | 2 | 2 | 3 | 3 | 3 | 3 | 4 |

Tightening the rate tolerance tenfold requires four rate labels by the end. Giving the receiver a coherent difference-port measurement with bounded errors of 0.05 in each normalized quadrature fully identifies these nine states. At 0.25 it still needs three position labels in the worst case. The information requirement belongs to a specified instrument, deadline and error budget.

### What a pulse can reveal without a new port

The [next prediction](pulse-forecast.md) asks what happens if the observer can act on the two visible propagation directions. A localized stationary density in each component forces its current to vanish on the line. The extra interaction is then invisible to the whole family of such resting profiles, even if the static mass varies in space. A common rotation creates current. The [separate derivation](pulse-review.md) shows that the initial relative phase response measures occupation and the amplitude response can separate its conjugate branches. An empty second component and zero coupling remain confounded if neither is calibrated.

The [two numerical methods](pulse_results.json) resolved every one of the 120 pairs of sixteen preparations for each signed rotation at time 1/256. The smallest contrast separation in the better-resolved quadrature, after the numerical allowance, was 0.0000378368 against a two-error threshold of 0.000002. The largest relative discrepancy from the leading complex coefficient was about 0.405% across both times and signs, inside the registered 5% window. Both null controls passed. At half occupation the two conjugate preparations have identical undisturbed centroid histories. For the positive rotation their log-amplitude contrasts at 1/256 were −0.000230093 and +0.000228239.

Predicting this active reading from the common prehistory requires sixteen labels, or four bits. Observing it on a reproducibly prepared copy could instead identify the phase among the sixteen. This changes the experiment. No undisturbed individual trajectory has been measured by this intervention. [Physical interpretation and further tests](physics.md)

### Precision, location and cost

The [analytic gap and cost bounds](intervention.md) include all conjugate branches on a grid with 2M states. The smallest leading gap in units of twice the absolute coupling times current times elapsed time is √(M−1)/M². All [12 lower and 12 upper settings](threshold_results.json) gave the registered decisions. At time 1/256 a localized rotation gave the same central readings as a uniform pulse with less than 0.49% of the absolute system work. The model omits the actuator. In the [precision audit](robustness.md), the earlier classification error of one part in a million no longer guaranteed both parameter tolerances on any of the twelve draws with the two-time estimator.

The [first receiver study](receiver_results.json) found nine position labels in the original drive but only eight for an aperture of half-width one. The first incompatible pair moved from sample 18 to 25 out of 64. The point-rate convergence check failed. On the central tap the last two extrapolated changes grew from 2.19 to 5.49 times 10⁻¹¹. The negative phase perturbation left three to four labels possible for the window. Keep these unresolved calls.

An [alternative Fourier calculation](robustness_results.json) on the same 13 combinations of preparation and drive in both directions passed its separate checks. The table gives minimum **labels** per rate history at the original 10⁻⁴ tolerance. Changing the detector alone alters the cost. The phase errors were imposed at release and can exchange work.

| Case | Centre | Left at −½ | Right at +½ | Coherent window |
|---|---:|---:|---:|---:|
| Standard positive drive | 1 | 5 | 4 | 1 |
| Reversed drive | 1 | 4 | 5 | 1 |
| Initial angle 1.30 | 2 | 9 | 9 | 2 |
| Positive phase perturbation | 4 | 5 | 5 | 4 |
| Negative phase perturbation | 4 | 5 | 5 | 3 |

## 4. What generalizes

The [information argument](information.md) gives a necessary and sufficient condition for arbitrary scalar query histories under a one-message worst-case criterion. Preparations consistent with the same observation can share a label exactly when every requested reading lies in a range of width at most twice its tolerance. For a continuous parameter whose pairwise gaps grow monotonically, the terminal range divided by twice the tolerance, rounded up with a minimum of one, is exact. The first positive cost for separation $H t^m+o(t^m)$ occurs near $(2\epsilon/H)^{1/m}$ as the tolerance shrinks. The claim is local in time under explicit regularity conditions.

A [separate derivation](vector-review.md) gives a factorization over the full mixing circle, including the endpoint where a simple derivative test degenerates. Its phase-odd fifth-order rate coefficient is a candidate for a fresh prospective test. It was received after the initial vector computation. Do not treat it as a tested forecast.

The [field experiment](energy-findings.md) studies another source of uncertainty within one model. At 64 cells per unit a matter-only predictor has minimum worst error 30.24599 over the original six trajectories. A stricter set with matched total energy and momentum gives 30.14182. The six feedback-off energy failures remain in the record. The cause of the apparent kinetic gain is open.

## 5. Evidence and next decisions

| Milestone | Evidence needed for the decision |
|---|---|
| Day 15, 8 January | Audit the [public records](runs.md), detector definitions, launch order and exclusions. Retain all signed failures. |
| Day 30, 23 January | Seek external mathematical scrutiny of the [blind derivation](blind-math.md), the vector result and the assumptions behind the continuum bounds. |
| Day 45, 7 February | Review solver agreement, finite-aperture and preparation controls, time versus space refinement and outstanding energy discrepancies. |
| Day 60, 22 February | Challenge the exact information criterion, continuous-family regularity, imperfect observations and the difference between state and law uncertainty. |
| Day 75, 9 March | Determine which receiver and preparation changes preserve the effect. Compare alternatives on the same error budgets. |
| Day 90, 24 March | Report successes, refutations, unresolved assumptions, laboratory requirements and the funding decision. |

The [optical study](lab.md) maps the Kerr sector to a coupled-mode grating and gives conditional targets and a pilot budget. No matching second sector, engineered vector medium or calibrated distributed receiver has been demonstrated. Defer construction. The original [Hidden Phase](../../../foundations/hidden_phase/README.md) and [Extended Clocks](../extended-clocks/README.md) results motivate this research. It supplies no experimental evidence for a new gravitational law.

OpenAI Codex contributed to the theory, simulations, analysis and writing. A separate AI session worked from the [question alone](review.md) with the optical source, and another independently wrote the [finite-difference code](blind_fd.py). This separates implementations and derivations within the project. Human specialist review and independent laboratory replication remain outstanding. Numerical allowances measure sensitivity to the tested choices. They give no rigorous enclosure of all continuum errors.
