# How long does the returning hydrogen wave stay in the collision?

15 December 2026 · [Earlier source model](hydrogen-finite-source.md) · [Calibration decision](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) · [Inputs, signed scores and reproduction](../../build/causal-return/README.md)

**The two orbital descriptions of hydrogen still disagree after refitting.** With the same distribution over 182,069 stationary entries and both nearby stability tests, the calculation starting from 36 orbitals gives at least 0.06734 a₀² more direct 2p excitation than the one starting from 34, even with two p orbitals added to each. Withholding the absolute angular readings still leaves at least 0.03788 a₀². Both bounds omit the disputed integrated yield. [Calibration dependence](#which-experimental-information-forces-the-gap) · [Orbital comparison](#is-the-result-stable-as-orbitals-are-added)

A finite incident pulse exposes a second weakness. The previous 52-event solution with Williams’s original absolute scale loses 14 of its 950 conditions at a test width of 20 meV. One of the losses is only 0.00013 of a printed width beyond the limit. In the stationary library, requiring stability 5.7 meV below the nominal energy prevents reaching the Williams integral on the enlarged 34-orbital target. This statement depends on a numerical stability condition. There is no new observation 5.7 meV below the center.

## What was kept fixed

The [six original distributions](../../build/causal-return/offsets.json) were frozen before the [timing calculation](../../build/causal-return/protocol.md). Brain, D1 and D2 completed all 36 scheduled reports, including four central replays. The 32 offsets provide 2,048 correlated conditions. All 156 earlier distribution and offset combinations reproduced exactly in the count pairs. The best of the six earlier distributions kept 1,972/2,048, with two complete panels. The two distributions without point returns serve as unchanged controls.

Each complete angular calculation keeps the positive-energy channels and high-wave completion through J = 112. Only J = 1 to 16 receives the additional response. The study retains the 12-, 34- and 36-orbital targets, the four one-p and two-p enlargements, the original 25 inputs on 34 at 100 eV, both spin baselines, the Fletcher 3.2 eV bracket and all signed components of the angular, optical and spin detectors. The original interaction strengths stay fixed. Only the later exploratory fits change the event probabilities and one shared third-shell scale s in [0.75, 1.25].

The 950 conditions combine 694 nominal tests with four 64-reading checks using 1, 2, 1 weights on counts at the center and two endpoints, normalized by four. The center has weight two. Offsets are ±10 and ±25 meV on both parents. With a pulse these folds add jitter of its central energy. The ±50 and ±100 meV folds remain outside the fits. [Original protocol and correlated counts](hydrogen-finite-source.md#results-before-and-after-refitting-probabilities)

Williams reports adjustable incident resolution between 0.02 and 0.25 eV on [page 1205](https://doi.org/10.1088/0022-3700/14/7/014). The [archived original](../../build/hydrogen-collision-response/williams1981.pdf) gives the range without specifying the full energy distribution at each setting. A gun resolution does not identify a single electron’s coherence time. We test three rectangular coherent preparations using 20, 50 and 250 meV for the full width at half maximum of the central squared-sinc lobe. The durations are 183.2, 73.3 and 14.7 fs from T = 5.566229513 ℏ / width, with [ℏ in eV s](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=45). These are hypotheses about a packet. The published data do not select one.

## The local operation

Following [Hajduch’s starting point](../../foundations/five_dimensional_model/five_dimensional_process_model.md), specify a region, its incoming signals and the detector record. A region has a complex amplitude for each external channel and one or two initially empty paths. A local exchange sends outgoing amplitude to the detector and circulating amplitude to the next encounter. Each active incident path returns after a positive time. Different partial waves of one event remain coherent. Spins and mutually exclusive events contribute separate probabilities. The detector accumulates numerator and denominator counts before division, including the late output.

For this experiment only the incident propagation in the point versions of the two-source and ground-transfer operations has a resolved delay. At each carrier energy the archived background is recomputed or reloaded. Over the pulse envelope the background, excited-channel operations and other event types are instantaneous. In particular, an excited second mode keeps its carrier phase and closes at the same encounter. That approximation can fail near an excited-channel resonance. The calculation does not derive a time law for the entire atom.

For emitted column oᵢ with the earlier strength κ let Bᵢ = oᵢ √[κ/(16 + κ‖oᵢ‖²)]. Use K = (I + B†B)⁻¹, D = 2BK and round-trip phases Zᵢᵢ = exp(2iφᵢ). With the time convention exp(−iEt/ℏ) the [local exchange](../../rip_queue/causal_port.py) is

\[
\begin{pmatrix} y_t \\ x_{t+1} \end{pmatrix}
=
\begin{pmatrix} I-DB^\dagger & -D \\ D^\dagger & 2K-I \end{pmatrix}
\begin{pmatrix} b u_t \\ Z x_t \end{pmatrix}.
\]

The incident column is b and u is its envelope. In a singular-vector basis each coupled pair is a rotation with cosine (1−σ²)/(1+σ²) and sine 2σ/(1+σ²). The matrix preserves norm, giving ‖yₜ‖² + ‖xₜ₊₁‖² = ‖b uₜ‖² + ‖xₜ‖². For a common carrier, multiplying this flux account by its energy gives the corresponding energy account within the envelope approximation. In the stationary state elimination of x uses (1+Z)/(1−Z) = i cot φ. This reproduces the earlier Cayley response, including the limiting reflection of an active resonant direction. A pole in the cotangent need not be a divergence in the measured cross section.

For a path of length L and momentum p in atomic units use the round-trip group time τ = 2ℏ L (1+Kₑ/c²)/(p Eₕ) where Kₑ = E/Eₕ and p² = 2Kₑ + (Kₑ/c)². This linearizes the propagation phase over the envelope. After instantaneous closures write xₜ₊₁ = A xₜ + f uₜ and yₜ = g uₜ + C xₜ. For a stationary unit incident column the time in the active paths is τ‖(I−A)⁻¹f‖². Differentiating the unitary transformation with respect to a common round-trip phase gives the same result from the outgoing column’s phase derivative. This is the storage contribution to the [Smith time-delay calculation](https://chaosbook.org/library/SmithDelay60.pdf), with the rest of the response held fixed.

For a pulse lasting N = T/τ round trips, form the time sum of outer products of [u, x] for all coupled partial waves of a spin together. If N = m + a, the unnormalized sum combines m and m+1 bins with weights 1−a and a. Divide by N. At the end of the drive the state norm gives the energy still in the region. Doubling the number of free returns supplies the late counts until the remaining normalized state norm squared is below 10⁻¹³. A [factorization](../../rip_queue/causal_field.py) presents exactly those first and second moments to the existing quadratic detectors. It keeps cross terms between partial waves. A simple mean of amplitudes would discard delayed intensity.

## What the frozen distributions lost

The table gives passes out of 950. Each direct row applies Williams to the ten integrated tests. The merged rows keep the [single interval and gap flag](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md). No other band changes. The two finite controls, which have no timed point event, remain at 950.

| Frozen example | Stationary | 20 meV | 50 meV | 250 meV |
|---|---:|---:|---:|---:|
| Combined, merged | 950 | 948 | 939 | 913 |
| Combined, Williams | 950 | 936 | 924 | 894 |
| Combined without paths 3 and 11, merged | 950 | 943 | 932 | 904 |
| Combined without paths 3 and 11, Williams | 950 | 934 | 917 | 874 |

For the 52-event Williams example at 20 meV, four central angular readings, nine folded readings and one third-shell reading fail. The [signed detector records](../../build/causal-return/transfer.json) include the additional 12-orbital control, all 21 signed phase readings at 16.5 eV, the two 100° reductions and the alternate 147 eV spin baseline. All 28 reserved 50 eV counts on each parent and both spin baselines remain inside their bands. The 12-orbital central score is only 51/64 under the merged criterion.

| Target and observable | Measurement | Reference (signed) | Stationary | 20 meV (signed) |
|---|---:|---:|---:|---:|
| 34, 60° magnetic fraction | 0.922 ± 0.062 | 0.9473 (+0.408) | 0.860877 | 0.859915 (−1.0014) |
| 36, 20° 2s method 2, a₀²/sr | 0.116 ± 0.017 | 0.100 (−0.941) | 0.132484 | 0.133002 (+1.00013) |
| 34 plus two p, 20° normalized 2p, sr⁻¹ | 0.421 ± 0.008 | 0.414 (−0.875) | 0.413072 | 0.412933 (−1.0084) |
| 36 plus two p, 40° 2s/2p | 0.422 ± 0.042 | 0.408 (−0.333) | 0.463088 | 0.467494 (+1.0832) |

Signed differences use the original printed width once. The numerical disagreement at the 20° 2s edge is much smaller than the precision of the printed observation. Retain the failure under the frozen rule.

## Storage near the predicted crossing

D1 and D2 [recomputed six sectors](../../build/causal-return/sectors-remote.log) at 54.41987471422817 eV after checking the solver files. The largest of the reported input defects was below 3.1 × 10⁻¹⁴. These are J = 6, 8 and 12 on both parents. They suffice to check the selected paths. A complete angular distribution at this energy would require the other partial waves.

The [timing records](../../build/causal-return/probe.json) concern one selected event in the singlet sector at a time. The arrows give storage delay in fs from 54.4 eV to the calculated crossing. The last column gives the fraction of incident energy still in the active path when a 20 meV pulse ends on 36 at the crossing. The detector receives that energy later.

| Event | Interaction | J | 34 orbitals, fs | 36 orbitals, fs | Stored on 36 |
|---|---|---:|---:|---:|---:|
| 42911 | Two sources | 8 | 14.325 → 27.626 | 14.411 → 27.921 | 15.14% |
| 68177 | Two sources | 6 | 12.104 → 24.328 | 11.590 → 22.331 | 12.11% |
| 55297 | Two sources | 12 | 25.726 → 55.704 | 25.769 → 55.913 | 30.16% |
| 26244 | Ground transfer | 12 | 30.806 → 62.782 | 30.838 → 62.930 | 34.05% |

Freezing the background at 54.4 eV changes each crossing delay by less than 0.24%. The round trip for event 26244 on 36 takes about 0.399 fs. Repeated returns account for the longer storage time. Neither the absolute delay of a scattered electron nor a measured excited-state lifetime follows from these numbers.

To separate phase sensitivity from background sensitivity, hold the new crossing background fixed. In event 68177 on 34, varying only the incident energy in the propagation phase and group time by ±0.1, 1, 5, 10 and 25 meV gives about 24.327, 24.266, 22.86, 19.36 and 9.35 fs, respectively. Varying the incident length by ±1, 10 and 100 parts per million at fixed crossing energy gives 24.327, 24.254 and 18.659–18.663 fs. The assumed geometry matters even when the background is well controlled.

Across 152 timing calculations the phase derivative and state-norm times agree within 1.34 × 10⁻¹⁰ fs. On the [86 panels](../../build/causal-return/panel/manifest.json) the largest stationary amplitude discrepancy is below 1.07 × 10⁻¹³, the flux discrepancy below 3.41 × 10⁻¹³ and the remaining stored fraction below 10⁻¹³. Independent detector counts agree within 2.32 × 10⁻¹¹. The [direct recurrence test](../../rip_queue/test_causal_port.py) also checks the summed moments. These bounds cover numerical replay. They leave the physical errors from instantaneous closures and unknown source shape open.

## What refitting can recover

First restrict the search to the union of the six earlier fits, 104 distinct entries including 16 timed point interactions. With the original Williams interval, [separate fits](../../build/causal-return/search.json) recover all 950 conditions at 20 and 50 meV. At 250 meV the same problem is infeasible. With the merged interval a [single 54-entry fit](../../build/causal-return/fit-primary-all-merged.json) at s = 1.249610 meets all 950 in the stationary calculation and at all three widths. At each width and in the stationary calculation it keeps just one complete set of 64 in 32 additional panels. Requiring all 32 alongside the 950 excludes every mixture of the 104 entries in each preparation separately, even with every direct Q band removed. Q denotes the angle-integrated direct 2p cross section.

The subsequent [expanded test](../../build/causal-return/extension.md) uses 54.3943 and 54.3944 eV on all six descriptions of hydrogen. This adds 12 × 64 correlated constraints. At each energy and on each description all 113 partial-wave inputs were checked. The largest count difference in the [batch and dense comparison](../../build/causal-return/batch.log) was below 4.1 × 10⁻¹².

* The stationary calculation allows all 182,069 entries.
* The finite subset retains 128,337 older, excited-only and spatially extended entries. It excludes the point two-source and point ground-transfer families.
* Each pulse calculation adds the 16 timed point interactions to that subset. Its 128,353 entries cover only 16 of 53,732 possible point transformations dynamically. All other entries retain instantaneous envelope response.

The [five fits](../../build/causal-return/bounds.json) below meet 1,718/1,718 with the merged interval. Each uses the maximum permitted s = 1.25. The 67 distinct events in the five solutions were all in the earlier union. A [dense replay](../../build/causal-return/confirm.json) checks the predictions against the detector tables, including all 20 remaining offsets and four wider folds. The offsets had already informed development. They are sensitivity checks on the same observations and do not supply independent validation.

| Calculation | Events | Central Q on 34 plus two p, a₀² | Other offsets out of 1,280 | Complete panels out of 20 | Wider folds out of 256 |
|---|---:|---:|---:|---:|---:|
| Stationary | 55 | 2.511203 | 1,257 | 11 | 231 |
| Finite subset | 47 | 2.515848 | 1,241 | 6 | 228 |
| 20 meV | 54 | 2.511580 | 1,250 | 9 | 234 |
| 50 meV | 53 | 2.514623 | 1,254 | 10 | 233 |
| 250 meV | 51 | 2.511750 | 1,252 | 7 | 236 |

None keeps a complete 64-reading panel in the ±50 and ±100 meV folds. For the stationary fit on 34 at 54.406 eV the signed normalized 2p errors at 20° and 70° are −1.941 and +1.201 widths. On 36 at 54.408 eV the earlier 20° 2s method 2 pass becomes +1.157 widths. The apparent success in the table also relies on the unsupported gap between the absolute measurements in every row.

## Two angular constraints that limit the integrated yield

Remove the ten direct Q constraints from the 950 and every offset Q constraint. Keep the ratios that use Q. Let Pθ and Sθ be the differential 2p and 2s counts. For each mixture form Hθ = Pθ/Q and Rθ = Sθ/Pθ after adding counts. The [objective](../../rip_queue/causal_integral.py) is the highest central Q on 34 with two additional p orbitals. This asks whether even one of the Williams lower limits, 2.55 a₀², is still attainable.

| Entry set | Upper bound after adding 54.3943 eV, a₀² | Upper bound after both additions, a₀² |
|---|---:|---:|
| Stationary | 2.53192430 | 2.53190792 |
| Finite subset | 2.52186873 | 2.52183335 |
| 20 meV | 2.52916964 | 2.52907907 |
| 50 meV | 2.52765994 | 2.52758201 |
| 250 meV | 2.52629167 | 2.52628663 |

A search for a [small sufficient set](../../build/causal-return/angles.json) gives two one-sided limits at 54.3943 eV. Retain all original non-Q conditions from the 950. Add only the specified lower limits. The table gives outward upper bounds in the full stationary library. Feasible examples reach the quoted values to within 10⁻⁷ a₀².

| Added requirement | Original reading | Kingston reference in the central experiment | Upper bound on central Q, a₀² |
|---|---|---|---:|
| None | | | 2.55671609 |
| H20 ≥ 0.413 on 34 plus two p | 0.421 ± 0.008 sr⁻¹ | 0.414 (−0.875) | 2.55232748 |
| R90 ≥ 1.49 on 36 plus two p | 1.60 ± 0.11 | 1.59 (−0.091) | 2.55306871 |
| Both | | | **2.54849354** |

Either added bound alone allows 2.55 on this target. Both together exclude it. The search gives a sufficient pair without establishing uniqueness. [Original angular readings](../../quantum/electron_current/collision_light/response/material_channels/data/williams1981_ratios.csv)

The [reverse calculation](../../build/causal-return/tolerance.json) enforces only this central Q ≥ 2.55 alongside the original non-Q constraints. Enforcing R90 gives H20 ≤ 0.41256550 sr⁻¹. Enforcing H20 gives R90 ≤ 1.44401973. The first shortfall is about 0.000435 sr⁻¹, smaller than half a unit in the last printed decimal of the central H20 reading. The narrow two-angle exclusion is sensitive to rounding. The official widths stay unchanged. These calculations impose numerical stability over a 5.7 meV shift. No experimental result establishes that stability.

The [integer check](../../rip_queue/causal_integer.py) independently reconstructs all four stationary two-angle bounds, both stationary bounds with complete offset sets and both reverse bounds. Write each feasible lower margin as N − lower × D and each upper margin as upper × D − N. Verify positive denominators and add a nonnegative weighted sum of these margins to the proposed violation. Maximize the remaining linear scale term at the appropriate endpoint. If every entry is strictly negative, so is every probability mixture. Expressing stored binary numbers as integers divided by 2²⁵⁶ gives [strict signs for these eight checks](../../build/causal-return/integer.json) on all 182,069 entries, independently of optimizer tolerances. The proof covers these stored detector tables and thresholds. It does not bound changes to the underlying atomic calculation.

## Which experimental information forces the gap?

A fitted value in the gap could have been an accident of the optimizer. Test both ends of the [allowed range](../../build/causal-return/calibration.json) of the central 34 plus two p integral across every stationary mixture. In the first calculation omit only direct Q bands. In the second, also withhold the 23 priority absolute angular counts per panel at 54.4 eV and its sensitivity settings. These are the sums and both 2s and 2p reductions where enrolled. Keep the angular ratios, magnetic populations, polarization, other energies, spin and third-shell controls. This diagnostic separates the effect of using the absolute counts. It cannot remove shared detector systematics from the remaining data.

| Starting conditions | With angular counts, kept | Central Q range, a₀² | Without absolute angular counts, kept | Central Q range, a₀² |
|---|---:|---:|---:|---:|
| Nominal 694 | 688 | 2.47204–2.66180 | 550 | 2.19002–2.68227 |
| With folds, 950 | 940 | 2.48256–2.55672 | 710 | 2.21193–2.55918 |
| With both offsets, 1,718 | 1,696 | **2.49380–2.53191** | 1,190 | 2.22508–2.53675 |

Endpoints are rounded outwards. The original angular information and both numerical offsets together force the central prediction into the unsupported gap. The lower limit is particularly sensitive to the absolute angular counts. The earlier [60° bound](hydrogen-two-source.md#keeping-the-two-direct-measurements-visible) already showed how shared calibration enters the comparison.

To check all targets together, restore each experiment’s Q interval separately in the diagnostic without absolute angular counts. [One set of probabilities](../../build/causal-return/targets.json) gives Q = 2.24767–2.34063 over all 22 panels, inside James throughout. With only the original ten panels, separate distributions give 2.25251–2.33905 for James and 2.55066–2.64167 for Williams. All three examples use s = 1.25. With the offsets the Williams solution fails even on 34 plus two p, as the upper limit 2.53675 shows. The change depends on the added stability test, the selected library and freedom to fit distributions. It cannot decide which instrument was miscalibrated.

**Measurement decision unchanged.** Use the [merged interval](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) of about 1.917–3.030 a₀², flag the gap above 2.343 and below 2.55, and retain every original score. Withholding counts here tests a dependency. All those counts stay in the main fits and in the experimental record.

## Is the result stable as orbitals are added?

One physical atom should give one yield. Let ΔQ be the prediction on 36 minus the prediction on 34, using the same event probabilities and shared s, with the same number of p orbitals added to each. Minimize the difference directly, since the two single-target extrema use different distributions. The [lower bounds](../../build/causal-return/targets.json) remove all direct Q constraints. Values are in a₀².

| Conditions before withholding | Parent | One p added | Two p added |
|---|---:|---:|---:|
| 694 | | | 0.04494113 |
| 950 | | | 0.06175466 |
| 1,718 | 0.06952947 | 0.05486027 | **0.06734671** |
| 1,718, also withholding absolute angular counts | | | **0.03788945** |

Blank cells were not optimized. These are separate minima over the same allowed mixtures in each row. Neither the discrepancy nor its sign can be eliminated by reweighting this library at the tested sizes. The last row retains it after removing the absolute angular data. The integer calculation checks all six differences using the exact subtraction of the stored yields. It also checks both ends of the two 1,718-condition ranges above. This discrepancy concerns two numerical descriptions of hydrogen. It is not a measured difference between two atoms and gives no bound on the infinite-orbital limit.

## Where the difference enters the collision

Freeze the five distributions that passed all 1,718 fitted conditions. For each of the six central targets [reconstruct Q by angular momentum and spin](../../rip_queue/causal_sectors.py). Keep the detector’s Born completion and subtract each already projected Born count once. For the background amplitude b and return δ in each 2p exit, sum |b|², 2 Re[b* ⟨δ⟩], ⟨|δ|²⟩ and any separately released intensity, with weight π(2J + 1)/kᵢ² and singlet and triplet weights ¼ and ¾. Average over the pulse before adding event probabilities. This decomposition uses orthogonality in the integral. The differential detector must still retain interference between partial waves.

In all 15 comparisons, **J = 6 gives the largest absolute contribution to ΔQ**. The [signed records](../../build/causal-return/sectors.json) preserve J = 0 through 112, both spins, the projection remainder and the result of replacing each 36 contribution by its 34 counterpart. Replacing a count in this sum is a diagnostic on Q alone. It does not construct a consistent new scattering state.

| Stationary 55-event example, a₀² | Background | Interference | Returned intensity | Total ΔQ |
|---|---:|---:|---:|---:|
| Parent | +0.075617 | −0.013539 | +0.014612 | +0.076691 |
| One additional p | +0.066958 | −0.007180 | +0.007581 | +0.067359 |
| Two additional p | +0.063739 | −0.002040 | +0.012124 | +0.073822 |

On the two-p extensions the singlet and triplet contributions to the stationary difference are +0.034446 and +0.039376 a₀². Across all five distributions the background already accounts for 86.3–87.1% of the difference. J = 4 through 9 together supply 71.9–72.5% of the full difference. Matching those six counts leaves +0.02026 to +0.02069 a₀². The separately released term is zero here. The reconstruction agrees with all 30 earlier Q predictions to within 4.5 × 10⁻¹⁵ a₀². Changing the projection order from 320 to 224 moves any of them by less than 9.7 × 10⁻¹² a₀². This checks integration accuracy at fixed orbital space.

## Does the incident crossing remain necessary?

Restrict the optional point events to the same 16 entries in all three preparations, keeping all 128,337 other entries. Eight of these 16 have the incident crossing. With Williams restored in the original 950, [minimize](../../build/causal-return/crossing.json) each probability separately using all allowed entries. The table rounds the lower bounds down.

| Preparation | Any of the 16 | Any of the eight crossing entries |
|---|---:|---:|
| Stationary | 0.33248% | 0.31618% |
| 20 meV | 0.34417% | 0.32815% |
| 50 meV | 0.57947% | 0.54083% |

At 250 meV the restricted Williams problem is infeasible, so it has no minimum probability. The finite subset alone meets the merged criterion. These probabilities are conditional on the original Williams interval and the stated timing sample. They give no evidence for a measured resonance.

## What to do next

1. **Resolve the orbital discrepancy first.** Keep the five distributions fixed. Start with J = 6 and both spins, followed by J = 4–9. Recompute the background on a larger common radial basis, checking the 1s supply and the separate 2p exits before adding the return. Retain both smaller bases as adverse controls. A smaller disagreement in one example cannot establish convergence.
2. **Close the remaining delayed paths.** Include the excited exits and older exchanges in the time evolution. Test the original 20° 2s count, H20, R90 and the crossing weight with the same strengths. The independent physical inputs still missing are a propagation law for both path preferences and an incident energy profile at the detector setting.
3. **Keep the measurement decision separate.** A new absolute calibration with documented detector acceptance, molecular background and cascade correction could reopen the decision. Greater flexibility in the event probabilities cannot supply that calibration.

No successor is credited. The [simulator replay](../../build/causal-return/README.md) retains the original discrepancies, including 52 open priority comparisons and two merged comparisons in each preparation.
