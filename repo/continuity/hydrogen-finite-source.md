# Does a finite hydrogen source stabilize the returning wave?

15 December 2026 · [Earlier two-source study](hydrogen-two-source.md) · [Calibration decision](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) · [Transfer protocol](../../build/finite-source/protocol.md) · [Inputs and reproduction](../../build/finite-source/README.md)

**The fitted hydrogen response is still unstable.** A finite source can match the 950 correlated conditions with the merged optical interval. Matching the original Williams interval requires point interactions in the tested library. Every such fit assigns at least 0.316% probability to paths with an incident pole at 54.419875 eV. Across six example fits, the best nearby-energy score is 1,614 of 1,664 conditions, with only two complete sets out of 26. The evidence supports testing the propagation law next. It cannot decide which optical measurement is correct.

## A finite region and its detector

The [Hajduch proposal](../../foundations/five_dimensional_model/five_dimensional_process_model.md) starts with a region, a record and exchanges between neighboring regions. Here the region stores the complex amplitudes of all open channels for each spin and partial wave. An incident 1s column enters. A spatial source launches a coherent return that can reach the ground and excited exits. The detector adds amplitudes within an event. Across distinct events it adds count numerators and denominators before division. The readouts include angle-resolved orbital populations, polarization, relative phase, absolute light, elastic scattering and spin asymmetries.

The earlier [point mechanism](../../rip_queue/two_source.py) samples a standing wave at a single radius. Two arcs of radii 4 and 4.5 Bohr produced large changes near 54.419875 eV. The dispersion in atomic units is p² = 2K + (K/c)². At p = 2 the phases on the second modes reach 8π and 9π. This energy depends on the specified propagation length and dispersion. There is no independent observation of a hydrogen resonance there.

### A coherent spatial projection

Use the [previous radial basis](hydrogen-geometry.md#the-physical-rule-under-test). A single launch has F(t) = max(1 − t², 0)² at displacement t from its center R in Bohr. A neighboring pair has F(t+d) ± F(t−d), with d half the center separation. Square the chosen real function and normalize to unit integral to obtain ρ(t). The single-site variance is 1/11 in squared Bohr radii. For a real mode that both launches and receives at the same local coordinate, the two factors of the spatial amplitude yield ρ in the matrix element.

The [new assumption](../../rip_queue/finite_source.py) is that each local standing wave contributes to a common **real reaction matrix** before the exit amplitudes are formed. Take the symmetric principal value at each pole. This chooses a lossless stationary response and introduces no unresolved absorbing channel. It would take a separate physical derivation to select that boundary condition for a time-dependent material. For path factor a = 1 or π and phase offset δ = 0 or π/2 use

\[
 q(p)=\operatorname{PV}\int \rho(t)\cot\big(a p (R+\eta t)+\delta\big)\,dt .
\]

The two specified choices are η = 1 (the whole radial displacement) and η = 1/c (a boundary moving one atomic speed unit over a light crossing of that displacement). Neither width is fitted. The incident energy and the option of subtracting the 1s to 2p threshold for the second mode stay as before. For emitted complex vectors oᵢ, strength κ and incident column b, the operation is

\[
 A=\sum_i\frac{\kappa q_i}{16+\kappa\|o_i\|^2}o_i o_i^\dagger,
 \qquad b'=(I-iA)(I+iA)^{-1}b .
\]

For each real qᵢ the matrix A is Hermitian, so this preserves flux. A common isometric relabeling of all source and exit vectors transports the result. The previous condition on the complete incident matrix for reciprocity still applies. The archives expose only the ground incident column. The two-source rule uses two terms. The earlier [ground-state transfer](../../rip_queue/packet_supply.py) uses one followed by its unchanged excited-channel operation. Neither alteration changes the collision background. Positive-energy exits, both spins, J = 0 through 112, high-wave completion and the correction restricted to J = 1 through 16 remain.

### What happens exactly at the pole

For every even density and positive η, when apR + δ is an integer or half-integer multiple of π, the integrand is odd in t. All poles cancel in symmetric pairs or at the midpoint and **q = 0**. At the integer multiple a point source instead reflects the active resonant span. Taking η to zero and approaching the resonant energy do not commute. An arbitrarily small symmetric width therefore need not approximate the point law uniformly. This statement concerns the projected mode. It gives no bound on the full detector response from the other modes.

The numerical integral divides each cotangent period at its pole t₀. On the positive half integrate [ρ(t₀+u) − ρ(t₀−u)] cot(apηu), splitting at each reflected endpoint of the piecewise polynomial. Subdivide long intervals next to a knot close to the pole. Omitting that last subdivision initially spoiled the 16 versus 32 node test. An [independent calculation](../../rip_queue/finite_radial.py) uses the vanishing endpoint values and integration by parts,

\[
 q(p)=-\frac{1}{ap\eta}\int \rho'(t)\log|\sin(ap(R+\eta t)+\delta)|\,dt .
\]

### Independent choices for the path probabilities

The previous common longer-path probability needed to exceed 0.9453125 even with the merged integral. Equal outward flux through either sphere gives equal weights. Alternatively, equal incident intensity per unit area gives weights proportional to (1±x)² for relative offset ±x. The longer share is then (1+x)²/[2(1+x²)]. On the 51 earlier pairs it ranges from 0.53764 to 0.91501. These are pair-dependent values. The previous common-probability bound alone cannot exclude them.

The [larger test](../../rip_queue/finite_geometry.py) allows each pair any exponent between zero and two in the radius weight. At each x the resulting probability lies between 1/2 and the area value. Give every pair an independent total probability and mix both endpoint columns, rounding the area endpoint outward. Centered paths also have free weights. Failure here covers arbitrary intermediate exponents, including ones chosen separately for every pair. The exact original quadrature and the area-reweighted quadrature are also tested with their internal dependence retained.

## What the calculation found

The [calibration](../../rip_queue/finite_train.py) retains the original 25 excitation readings on 34 orbitals at 100 eV, the side-specific RMS in one quoted error, the zero trial, 96 logarithmic strengths from 2⁻¹⁶ to 2⁸ and 12 local refinements. This search does not enclose all continuous strengths. There are 73,728 two-source trials and 34,560 ground-transfer trials per width. Collapsing zero-strength copies within each library leaves 40,433 and 16,998 for full displacement and 36,815 and 16,834 for boundary travel.

The three events below were singled out by the previous 56-entry Williams fit. The numbers are dimensionless standing-wave responses q for the mode crossing the pole at p = 2. At 54.4 eV every finite value is smaller in magnitude. The sign can change. Over seven energies on these three events and both widths the 16 and 32 node results differ by at most 4.62 × 10⁻¹⁴. Integration by parts differs by at most 1.04 × 10⁻¹⁰. These are numerical comparisons at the evaluated points.

| Previous index and source | Point q | Full q | Boundary travel q | Strength, point → full → boundary travel |
|---|---:|---:|---:|---|
| 52906, two sources | −217.862 | +0.00001776 | −5.689 | 0.00058188 → 38.996 → 0.00058025 |
| 42253, two sources | −193.655 | −0.00004800 | −21.466 | 0.00174238 → 0 → 0.00173875 |
| 27032, ground transfer | −165.989 | −0.00006889 | +7.109 | 0.00093548 → 0.00090459 → 0.00093556 |

The changes at fixed weights separate calibration from propagation. For the Williams example on 34, the 10° excitation at the center moves from 7.42126 to 6.95237 a₀²/sr with full extent at the old strengths, then to 6.95205 after recalibration. The lower edge is 7.35. H20 moves from 0.41571 to 0.37783 and 0.37853 against a lower edge of 0.413. At the narrow width the two H20 predictions are 0.39303 and 0.39302. Most of the loss in these counts already occurs when the strengths are held fixed. [Individual substitutions and simultaneous controls](../../build/finite-source/effect.json)

### Results before and after refitting probabilities

The nominal 694 include six descriptions of the same 64 priority readings at 54.4 eV, 20 third-shell readings on each parent, 154 other excitation and elastic checks including training, 84 lower-energy controls and 32 spin conditions. The 950 add 64 readings on each parent for each of two energy folds. Average count pairs with weights 1, 2, 1 at the lower, central and upper energies before dividing. Each fold uses the original bands as a sensitivity criterion. The orbital descriptions and the energy choices are correlated tests. They are not new independent observations.

The 159 older paths and the 17,098 excited-only packets remain available in the finite family. Its two-source and ground-transfer entries all have positive width. The combined family also admits the two point versions of these mechanisms. The complete search contains 182,069 stored entries before grouping. A distribution must be common to all energies and targets. Only the original two-source and ground-transfer events change in the first three rows.

| Probability choice | Nominal / 694 | Central 34, 36 / 64 | ±10 meV | ±25 meV | ±50 meV | ±100 meV |
|---|---:|---:|---:|---:|---:|---:|
| Previous Williams fit | 694 | 64, 64 | 55, 52 | 39, 39 | 53, 54 | 50, 55 |
| Same weights, full extent | 613 | 50, 53 | 53, 53 | 53, 53 | 52, 52 | 54, 54 |
| Same weights, boundary travel | 620 | 53, 53 | 53, 52 | 53, 53 | 53, 54 | 52, 55 |
| Combined, original path groups, fitted on 694 | 694 | 64, 64 | 55, 57 | 41, 41 | 50, 54 | 51, 51 |
| Finite, free old paths, fitted on 694 | 694 | 64, 64 | 59, 61 | 60, 58 | 50, 57 | 48, 55 |
| Finite, free old paths, fitted on 950 | 694 | 64, 64 | 64, 64 | 64, 64 | 59, 60 | 50, 57 |
| Combined, free old paths, fitted on 950 | 694 | 64, 64 | 64, 64 | 64, 64 | 57, 57 | 49, 57 |

The ±50 and ±100 meV comparisons stayed outside all fits in this study. [Scores, signed residuals and weights](../../build/finite-source/transfer.json) · [Independent dense replays](../../build/finite-source/replay.json)

### Which assumptions are necessary inside these libraries?

As in the [previous study](hydrogen-two-source.md), one s multiplies all third-shell centers and both two-bar edges. The 0.75–1.25 sensitivity range reflects the authors’ approximate 25% calibration uncertainty. The minimum scale calculations omit all disputed absolute Q intervals. Any resulting lower bound also applies when those intervals are restored.

| Available interior mechanisms | Older path probabilities | Requirements | Minimum s, approximately |
|---|---|---:|---:|
| Point | Area on original quadrature | 694 | 1.346736 |
| Point | Any intermediate area exponent, free pair totals | 694 | 1.309768 |
| Full extent | Free | 694 | 1.293783 |
| Boundary travel | Free | 694 | 1.312243 |
| Both finite widths | Free | 694 | 1.181649 |
| Both finite widths | Free | 950 | 1.201838 |
| Combined | Original groups | 694 | 1.166243 |
| Combined | Original groups | 950 | 1.383549 |
| Combined | Any intermediate area exponent, free pair totals | 950 | 1.355306 |
| Combined | Free | 950 | 1.194872 |

[Ten searches](../../build/finite-source/joint.json) · [Reoptimized trials and integer bounds](../../build/finite-source/recheck.json)

Both finite widths are needed if the point versions of the interior operations are excluded. The 47-entry finite example at s = 1.225919 places 36.16% of its probability on the old paths, 3.36% on excited-only packets, 12.25% and 35.30% on full and narrow two-source returns, and 3.78% and 9.16% on full and narrow ground transfer. These probabilities were selected using the 950 conditions. The calculation supplies no independent physical assignment to the two widths.

On the parents the example keeps all 28 reserved 50 eV counts, the 25 original 100 eV inputs, both Fletcher reductions at five settings, the 3.2 eV bracket and both 147 eV spin baselines. It keeps 18/21 and 17/21 on the signed 16.5 eV panel. The separate 12-orbital control keeps only 51/64 central angular readings. At the unadjusted third-shell scale it keeps 14/20 and 15/20 against 20/20 for PECS. Neither model receives new simulator credit.

## What the two absolute measurements allow

Write Q for the direct 2p integral in a₀², Pθ and Sθ for the differential 2p and 2s counts, and Hθ = Pθ/Q. The [calibration review](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) retains Williams 2.55–3.03, James approximately 1.917–2.343 and a merged single interval 1.917–3.03 for row 105 alone. A value in the gap is flagged. The [lower limit of 2.35577 from P60 and H60](hydrogen-two-source.md#keeping-the-two-direct-measurements-visible) reuses the Williams calibration. It cannot settle the disagreement independently. The following results keep that decision in place.

Remove every Q cut, keep the other conditions from the 950 and ask how high Q can reach on one target. The following [upper limits](../../build/finite-source/absolute.json) round outward. Each cell has its own maximizing mixture. All older paths have free probabilities.

| Interior operations | 34 | 34 with two extra p orbitals |
|---|---:|---:|
| Finite widths | 2.553240 | **2.542193** |
| Combined with point versions | 2.566540 | 2.556717 |

The finite library cannot meet Williams on the expanded target. Its 47-event fit and the combined 46-event fit both use the unsupported gap on all three descriptions of 34 and the Williams interval on all three descriptions of 36. Conversely, the combined 64-entry example using the original path groups meets Williams for all six nominal targets. It loses 62 of 256 conditions on the two folds.

Restoring the original Williams band on all six nominal targets and four folds gives a [52-event combined example](../../build/finite-source/williams/transfer.json) that passes all 950. At 34, 36, 34 with one extra p, 36 with one, 34 with two and 36 with two, Q is respectively 2.55987, 2.63843, 2.56387, 2.63012, **2.55045** and 2.62344. On 34 with two extra p orbitals H20 = 0.413072 against the lower edge 0.413 and S140/P140 = 1.92622 against 1.92. The corresponding [Kingston values](../../quantum/electron_current/collision_light/response/material_channels/data/williams1981_ratios.csv) are 0.414 and 2.10. The integral reference is 2.8526. The example uses 39.28% old paths and s = 1.249985. A separate [minimization](../../build/finite-source/paths.json) requires s ≥ 1.2323837 for the combined library with Williams. The original third-shell calibration gives only 14/20 on each parent against 20/20 for PECS. These fitted optical probabilities give no independent evidence for either measurement.

## Why the old path probabilities matter

At offsets −x and +x let the absolute path weights be u and v. Uniform radial flux through the two spheres requires v = u and equal surface intensity requires v = B u where B = [(1+x)/(1−x)]². The greatest mass accounted for by mixtures of these assumptions is found by retaining all of the smaller limiting weight and pairing as much of the other as allowed. The residual is

\[
  \max(u-v,0) + \max(v-Bu,0).
\]

Minimize the sum over pairs subject to the 950 conditions with the merged interval and 0.75 ≤ s ≤ 1.25. Even allowing every other event in the combined library, **at least 7.594% of all collisions** must have a path probability outside this geometric prescription. Minimizing the two terms separately requires at least 0.5369% excess on the short side and at least 0.3177% excess on the long side. Those minima can occur at different distributions. A universal preference in one direction cannot account for both. The 47- and 46-event examples leave 22.06% and 20.18% unexplained by this prescription. The [probability bounds](../../build/finite-source/bias.json) use nonnegative weighted detector inequalities with each floating operation rounded upward and an exact rational coefficient for s. The three numerical optima agree with their respective bounds to within 1.4 × 10⁻¹³ on the stored detector tables.

## What happens between the fitted energies

The [first snapshot](../../build/finite-source/reports.txt) contains 24 additional energies and targets, including the two one-p extensions at 54.3943 eV. The [next snapshot](../../build/finite-source/late/reports.txt) adds 34 at 54.406 eV from D1 and 36 with two extra p orbitals at 54.3943 eV from Brain. Each has 113 sector files verified against its report. D2 has supplied all twelve scheduled parent energies. Together with four central replays there are 30 of the earlier 36 reports. The six remaining calculations are outside these results. Use the same weights and compare to the central bands as a sensitivity check. None of these 26 calculations supplies a new measured energy point or a measured beam profile.

The [signed count decomposition](../../build/finite-source/drift.json) for the finite fit at 54.3943 eV identifies two older paths. Event 3 has only 0.341% probability. Its contributions to the change in S70/P70 are −0.09059 and −0.15619 on 34 and 36. At 140° they are −0.32121 and −0.62329. Event 11 contributes −0.03718 and −0.08303 to the 90° change. Some other events compensate. The table gives ratios and signed residuals in units of the printed allowed width, in parentheses.

| Sθ/Pθ | Williams | Kingston | Finite at 54.4 eV, 34 / 36 | Same fit at 54.3943 eV, 34 / 36 |
|---|---:|---:|---:|---:|
| 70° | 1.15 ± 0.11 | 1.22 (+0.636) | 1.11372 (−0.330) / 1.11592 (−0.310) | 0.97687 (−1.574) / 0.96192 (−1.710) |
| 90° | 1.60 ± 0.11 | 1.59 (−0.091) | 1.55631 (−0.397) / 1.55406 (−0.418) | 1.48009 (−1.090) / 1.48272 (−1.066) |
| 140° | 2.17 ± 0.25 | 2.10 (−0.280) | 2.37539 (+0.822) / 2.39977 (+0.919) | 1.88542 (−1.138) / 1.82651 (−1.374) |

In a [single partial-wave substitution](../../build/finite-source/sector.json), use the central energy only in the phase exp(ipL) of one event and one J. Keep the actual speed in the attenuation, all outgoing vectors, the incident state and the off-center detector. In event 3 the biggest changes at 70° and 140° both occur at **J = 13**. The resulting 70° ratios are 1.06496 and 1.11218. At 140° they are 2.20079 and **2.43082**, so 36 overshoots the 2.42 upper edge. The finite example moves from 56/64 on both to 60/64 and 59/64. A separate change to event 11 at **J = 12** restores the 90° ratios to 1.51855 and 1.56654 while both 70° ratios remain low. Holding a phase fixed isolates sensitivity. It supplies no reason to change a physical phase selectively.

## Can both sensitive paths be removed?

Yes. The [minimum total probability on 3 and 11](../../build/finite-source/paths.json) is zero in all three families tested below. Remove them together, refit on the same 950 conditions and freeze each new distribution before computing the offsets. All three [new distributions](../../build/finite-source/without/transfer.json) contain 49 events, use s above 1.2499 and meet all 950. Each Williams row below applies the original interval. Other rows apply the merged interval. The columns headed 34 and 36 show the parent targets at 54.3943 eV, followed by 36 with two added p orbitals at that same energy.

| Family and optical criterion | Paths | 34 / 64 | 36 / 64 | 36 + two p / 64 | All offset conditions / 1,664 | Complete offset sets / 26 |
|---|---|---:|---:|---:|---:|---:|
| Finite, merged | All | 56 | 56 | 54 | 1,503 | 0 |
| Finite, merged | Omit 3 and 11 | 59 | 62 | 48 | 1,566 | 1 |
| Combined, merged | All | 57 | 58 | 56 | 1,538 | 1 |
| Combined, merged | Omit 3 and 11 | 63 | 62 | 58 | **1,614** | 2 |
| Combined, Williams | All | 56 | 57 | 56 | 1,521 | 2 |
| Combined, Williams | Omit 3 and 11 | 59 | 59 | 55 | 1,562 | 1 |

[Original Williams replay](../../build/finite-source/williams/replay.json) · [Refits on the first snapshot](../../build/finite-source/without/replay.json) · [Later transfers](../../build/finite-source/without/late.json)

The omitted paths were identified after seeing the sensitivity results. The new comparison is exploratory. The weights and in two cases the calibration also changed appreciably. A gain in total counts can come with larger local losses. In particular the finite example loses six additional readings on 36 with two extra p orbitals. None of the six fits keeps all 64 on either parent at the wider ±50 or ±100 meV folds.

The combined merged refit misses six rows on 36 with two extra p orbitals. P140, S40/P40, H100 and H120 are high. S70/P70 and S90/P90 are low. At 90° the ratio moves from 1.49499 to 1.40228 (−1.797 printed widths). The [exact decomposition](../../build/finite-source/without/expansion.json) attributes −0.04049 of the −0.09271 change to event 68177, a point return with two sources and only 0.434% probability. Its numerator contributes −0.04161 and its denominator offsets +0.00112. The finite-only refit has a different problem. At 140° event 144 contributes +1.27239 to a total change of +1.15951. Holding only its J = 9 phase at center changes the ratio by −1.26987 and the score from 48 to 58 of 64.

For event 68177, restoring the two incident phases at the central energy throughout that event brings S90/P90 only to 1.44288, below 1.49. The score drops from 58 to 57. Separate substitutions at J = 6 and 10 add 0.01920 and 0.01686. At 70° the leading contribution is instead −0.03358 from point event 42911. Restoring just its J = 8 phase gives 1.04146. The two events both have an incident cotangent pole at p = 2.

## A constraint on the entire point family

Individual sensitive paths may be dispensable. Is an incident pole dispensable too? To test this, restore every path, including 3 and 11. Keep Williams at all ten settings, all 950 conditions and free probabilities. Give an event a cost of one if it belongs to a chosen class, zero otherwise. Minimize the expected cost over the entire 182,069-entry library. An incident pole means that a nonzero point interaction uses an arc with 2R + δ/π an integer, in a mode using the incident energy. This classification excludes the finite-width operations where the principal value cancels at the pole. Only the two-source and ground-transfer operations enter this classification.

| Charged class | Entries | Minimum probability, rounded down |
|---|---:|---:|
| All point versions of the two operations | 53,732 | 0.33248% |
| Either operation with an incident pole | 16,219 | **0.31618%** |
| Two-source point operation with an incident pole | 12,222 | 0.29449% |
| Ground-transfer point operation with an incident pole | 3,997 | 0% |

These are separate optima. The [calculation](../../rip_queue/finite_crossing.py) retains feasible examples and [weighted inequalities](../../build/finite-source/crossing.json) that bound every stored entry. The estimates and outward bounds differ by less than 10⁻¹³. This is a lower bound on the probability of choosing such a propagation rule. It supplies no lower bound on the observable amplitude of its resonance. The merged fit can omit the entire point family. The data therefore do not identify a physical resonance.

## Verification and next experiment

The [earlier five-angle inequality](hydrogen-packets.md) admits positive margins simultaneously on both parents for 6 full two-source, 0 full ground-transfer, 24 boundary-travel two-source and 2 boundary-travel ground-transfer entries. [None individually meets all five conditions](../../build/finite-source/verify.json). Across the dense replays, weighted counts agree with the stored calculations within 8.0 × 10⁻¹³, folds within 8.0 × 10⁻¹² and spin and third-shell values within 6.3 × 10⁻¹⁵. The first solver indexed an empty third-shell placeholder on extensions. After fixing the shape and checking all nonempty columns, all ten reoptimizations changed by less than 8 × 10⁻¹⁵. The original signed results and solver are retained. The bounds apply to the stored numbers. They do not enclose orbital truncation, true beam spread, unknown systematic error or continuous interaction strengths.

The 960 simulator tests and 88 focused tests passed. The measurement and priority outputs in both preparations match the earlier study byte for byte. Of 261 cases, the register still has 52 open priority comparisons and two merged entries. No model was promoted. [Checks and reproduction](../../build/finite-source/README.md)

1. **Test a causal response at the incident crossing.** Derive a time-dependent launch, storage and return at one fixed material width. Account for energy still in the region at the detector read and avoid assigning unobserved losses to light. Start by computing both sides of 54.419875 eV at fixed orbital space and independently refining the radius and energy grids. Recheck the lower bound on the required point weight with each change. The earlier finite principal value is a stationary boundary assumption.
2. **Derive the probability of the two paths.** A viable local rule needs a signed reason for both shorter and longer preferences. Test a dependence on outgoing channel, angular momentum and spin before using the 950 conditions. Preserve the 7.594% lower limit and the 36 plus two p failures as controls. A single improved score after adjusting dozens of weights cannot identify the law.
3. **Keep the external measurement test separate.** The [Michigan experiment](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.63.052715) includes a 40 eV panel. The [NIST integral comparison](https://nvlpubs.nist.gov/nistpubs/jres/107/4/j74sto.pdf#page=6) does not give the needed angle-by-angle uncertainties. The [earlier forecasts](december-transfer.md) remain unscored there. Collect the outstanding [host reports](hydrogen-coherence.md#resume-from-the-compute-hosts) into a fresh snapshot and transfer the frozen examples before further optimization.
