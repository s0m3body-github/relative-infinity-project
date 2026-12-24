# Two hydrogen sources recover the angular pattern at a cost

14 December 2026 · [Previous five-angle test](hydrogen-packets.md) · [Measurement decision](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) · [Numerical records and reproduction](../../build/two-source/README.md)

**A common distribution now fits all 694 nominal conditions, even with Williams’s original absolute interval.** It needs a strong preference for the longer of two paths and uses nearly all the allowed third-shell calibration increase. The original path probabilities still fail. The successful examples also fail a small change in the assumed energy distribution. These are fitted, correlated conditions, including the training data. Neither the physical origin of the preference nor the experimental beam profile has been established. The simulator retains all previous verdicts.

## Keeping the two direct measurements visible

At 54.4 eV let Pθ and Sθ be differential production of 2p and 2s, Q the integrated direct 2p cross section, Hθ = Pθ/Q, and λθ the magnetic projection-zero fraction of Pθ. Keep the [merged interval](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.py) of 1.917–3.030 a₀² for Q alone. The open gap 2.343–2.550 has no direct support. Both original signed comparisons remain available. No confidence level attaches to the merge.

There is a useful check on interpreting the separate fits. At 60° the [Williams absolute count](../../quantum/electron_current/collision_light/response/angular_exchange/data/williams1981_counts.csv) requires P60 ≥ 0.0119 − 0.0021. The [normalized count](../../quantum/electron_current/collision_light/response/material_channels/data/williams1981_ratios.csv) requires H60 ≤ 0.00381 + 0.00035. The detector uses the same numerator. Therefore

\[
 Q \ge 0.0098 / 0.00416 = 2.355769\ldots\ a_0^2.
\]

This already exceeds the James upper endpoint 2.3429998. It applies to any model using those two Williams intervals and this detector identity. The difference is only 0.55% of the James edge. The reductions share the Williams calibration, and the bound is sensitive to rounding. **This supplies no independent evidence against James.** The [direct interval trials](../../build/two-source/preference.json) show the expected failure for James and a feasible Williams fit. The scientific decision stays unchanged. A future alternative normalization must propagate through all dependent differential readings.

## What changes in one collision

Following [Hajduch’s proposal](../../foundations/five_dimensional_model/five_dimensional_process_model.md), a region stores complex amplitudes for open orbital and spin channels. It receives the incident ground-state electron flux. Two real spatial sources exchange amplitude with those channels through the same region. Path segments transmit phases. The detector combines partial waves coherently within each event, counts magnetic populations and coherence with the original spin weights, then averages count pairs across mutually exclusive events. Every energy and target uses the same probabilities.

The [new rule](../../rip_queue/two_source.py) acts on J = 1 through 16. The original background through J = 112, positive-energy exits and high-wave completion remain. For each J and spin, b is the ground incident column of the inherited scattering matrix S. Start with one scalar and one angular [source](../../rip_queue/echo_store.py). Both use the same radial pattern, a single radius from 1.5, 2.5, 3.5, 4.5, 6 or 8 Bohr, or a normalized sum or difference of neighbors. R is the radius or adjacent midpoint. Independently select equal or unequal electron positions or their normalized sum or difference. The angular source uses the normalized dipole d or its perpendicular (0, d₂, −d₁) in the stored zero-based convention. Rotate the two real inputs by 0 or ±π/4, then use the archived emission map to obtain the generally overlapping complex vectors o₁ and o₂.

With L = R or πR, use φᵢ = L p(Kᵢ) + δᵢ and p² = 2K + (K/c)² in atomic units. K₁ is incident kinetic energy. K₂ is either the same energy or the energy left after the target’s 1s to 2p excitation. Each δ is 0 or π/2. For strength κ and Pᵢ = oᵢ†oᵢ the simultaneous operation is

\[
 A=\sum_{i=1}^{2}\frac{\kappa\cot\phi_i}{16+\kappa P_i}o_i o_i^\dagger,
 \qquad V=(I-iA)(I+iA)^{-1},\qquad b'=Vb .
\]

The ground channel participates. Hermitian A makes V unitary. At zero strength use the identity. Ignore a mode of power ≤ 10⁻²⁰. At an exactly zero sine the dense solver projects out the resonant span before solving for the regular part of (I+iA)⁻¹b. For symmetric S, full reciprocity of VS follows if oᵢ†S = −oᵢᵀ. The archives verify the incident column and the imaginary part of the source inner product to 2.64 × 10⁻¹³ on the nominal targets. The full relation was tested on synthetic matrices. Other incident columns remain unverified.

This is a stationary hypothesis. It replaces the prior outer excited return as well as changing the sources. The experiment cannot assign the improvement to one of these changes alone. The radial grid, dispersion, thresholds, spin selection, propagation length and strength law are assumptions. No physical distribution of event types or time-dependent material evolution has been derived.

## The new family in isolation

The [calibration](../../rip_queue/two_train.py) tests 1,536 source pairs times 48 choices of kinetic energy, path, phases and spin. Each strength minimizes side-specific RMS on the fixed 25 excitation readings at 100 eV on 34 orbitals, using zero plus 96 logarithmic strengths from 2⁻¹⁶ through 2⁸ and 12 local refinements. Of 73,728 trials, 36,906 remain after retaining one copy of zero strength. These bounds cover stored candidates. They do not exhaust continuous strengths.

* [No single candidate](../../build/two-source/screen.json) passes the five angles even on either parent alone. Across all six target descriptions 452 pass both 10° counts and the best worst-case score is 47/64. Fifty-four candidates reverse the previous weighted five-angle inequality on both parents.
* A five-event mixture passes the five angles on both parents and their one-p and two-p extensions. On 34 and 36 the minimum attainable λ15 with the previous four one-sided H requirements falls to 0.19363 and 0.19246, below 0.220. The example itself predicts 0.21589 and 0.21659. It keeps all 25 training counts on both targets but only 33/64 nominal readings on each.
* [Restricted searches](../../build/two-source/angles.json) fail if all paths are straight, all are arcs, both energies are always incident, or rotation is forbidden. Using only split energies works for these five angles. So does using just one angular orientation at a time, or only shared spin or only triplet choices. The separate successes need different mixtures.

The problem moves to absolute production. On 34, require H20 ≥ 0.413, H60 ≤ 0.00416, H70 ≤ 0.00259, H100 ≤ 0.000956 and S40/P40 ≤ 0.464. Then the 10° sum is at most 7.349246 against a lower edge of 7.35. This small miss is sensitive to rounding. Replacing the sum condition by its measured lower limit and solving for the ratio instead gives S40/P40 ≥ 0.464366. A much stronger result uses all ten priority S/P ratios and nine priority H ratios. They are jointly feasible on each parent separately.

| 10° observation in a₀²/sr | Printed interval | Reference | 34 upper bound | 36 upper bound |
|---|---:|---:|---:|---:|
| S + P | 7.35–8.49 | 7.408 | 6.21055 | 6.34274 |
| P | 6.83–8.25 | 6.970 | 5.83149 | 6.00196 |

Each [upper bound](../../build/two-source/bounds.json) comes from adding nonnegative multiples of required angular margins to the requested numerator and dividing by its positive denominator. The largest resulting value over all columns bounds every passing mixture. The [integer regression](../../rip_queue/test_two_results.py) verifies the four bounds rounded outward to three decimal places directly from counts. The disputed integral plays no part.

## What the apparent recovery costs

Add the [33,924 packets](hydrogen-packets.md) and [159 old paths](interval-research.md) to the 36,906 new entries. The old paths have 91 original groups with fixed internal quadrature probabilities. Allowing every path its own probability gives 70,989 columns. In a separate calculation the old paths are partitioned into 57 centered paths and 51 matched shorter and longer pairs, with free total mass for each. The latter family also releases the original relationships between different distances.

The [third-shell calibration](../../quantum/electron_current/collision_light/response/material_channels/README.md) multiplies the centers and both two-bar edges of all 20 readings by one s on both parents. PECS passes all 20 at s = 1. The published average 25% systematic motivates the sensitivity range 0.75–1.25. It supplies no probability distribution. This quantity is distinct from Q.

| Requirements with original path groups | Conditions | Minimum required s, approximately |
|---|---:|---:|
| 64 reference-passing readings on each of six nominal descriptions plus 20 third-shell readings on each parent | 424 | 1.161615 |
| Add 100 eV training and reference controls, 50 and 54 eV controls | 578 | 1.174190 |
| Add Fletcher to the preceding 578 | 610 | 1.178233 |
| Add 16.5 and 30 eV to the 578 instead | 662 | 1.356139 |
| Include both additions | 694 | 1.358115 |
| Same 694 with outer figure readings | 694 | 1.292086 |

[Joint bounds](../../build/two-source/joint.json) omit Q when deriving exclusions. The count column includes Q wherever the full test uses it. The outer calculation preserves the original reference enrollment and uses four pixels for the signed panel, three for the other 16.5 eV counts and the Michigan outer caps. At s = 1.214117 the [grouped example](../../build/two-source/replay.json) passes the 610 block with Q restored. It keeps 67/84 of the low-energy conditions, giving 677/694.

When every old path is independently weighted, the nominal lower bound falls to 1.166191. A dense replay at s = 1.208095 passes 694/694. With equal probability in each matched pair and arbitrary pair totals the bound is still 1.350962. To quantify the required asymmetry, sum the absolute differences of shorter and longer probabilities across all 51 pairs. Its [minimum](../../build/two-source/geometry.json) over the calibration range is at least **2.6848% of all events**, or **0.7744%** with outer figure readings. The linear calculation represents each pair by an equal split and two possible excesses, charging one unit per unit of excess. These are lower bounds with Q omitted. A preference for shorter paths in every pair needs s ≥ 1.257447 on the primary readings. The [outer reading](../../build/two-source/direction.json) permits that direction.

### One shared probability

Let p be the conditional probability of choosing the longer distance within every noncentral pair. All pair totals, centered paths and other mechanisms still have free probabilities. The [interval search](../../rip_queue/two_threshold.py) allows each pair to choose any probability in a proposed interval by mixing its endpoints. Failure of this larger family excludes every shared p there. A separate [verification](../../build/two-source/verify.json) checks that the excluded intervals cover the entire range starting at zero. The upper examples each use one identical p across pairs and retain Q.

| Direct interval | Excluded through p | Feasible p | Example s | Priority counts on 34 and 36 at ±10 meV | At ±25 meV |
|---|---:|---:|---:|---:|---:|
| Merged | 0.9453125 | 0.953125 | 1.24999705 | 54, 56 | 42, 41 |
| Williams | 0.96484375 | 0.96875 | 1.24999926 | 55, 52 | 39, 39 |

Both [dense replays](../../build/two-source/confirm.json) keep all 694 nominal conditions. Each uses 56 positive path entries. In the Williams example just 27.31% of all events use the paired paths. The longer and shorter paths have 26.46% and 0.85% of the total mass respectively. A longer-path preference is a fitted requirement in this restricted family. There is no independent physical calibration of it.

| Atom | Q, merged example | Support | Q, Williams example | H20, Williams example | S140/P140, Williams example |
|---|---:|---|---:|---:|---:|
| 34 | 2.54824 | gap | 2.56233 | 0.415706 | 2.37713 |
| 34 + p | 2.55381 | Williams | 2.56803 | 0.418978 | 2.18641 |
| 34 + 2p | 2.53554 | gap | 2.55002 | 0.413003 | 2.12560 |
| 36 | 2.61075 | Williams | 2.62549 | 0.419335 | 2.06961 |
| 36 + p | 2.59689 | Williams | 2.61216 | 0.416762 | 2.07446 |
| 36 + 2p | 2.59402 | Williams | 2.60849 | 0.415726 | 2.19566 |

At s = 1 the Williams example keeps only 13/20 and 15/20 third-shell readings. Both examples keep 25/25 training and 28/28 at 50 eV on all three original atoms. On 34 and 36 each keeps 17/21 signed phase and population readings at 16.5 eV, as does Wang. Both retain all 32 spin conditions covering Fletcher’s five reversed-field and combined settings on three targets plus the 3.2 eV bracket on 34. The Williams example gives a bracket contrast of 0.258997 and 36-orbital 147 eV contrasts of 0.117452647 and 0.117452655 for the two baseline reductions. The separate 12-orbital control keeps only 49/64 nominal angular readings. All 106 rows including both 100° detector reductions remain in the signed reports.

## Why the energy test fails

At each hypothetical half-separation, average count numerators and denominators separately with weights 1, 2, 1 for lower, center and upper energy. Keep third-shell data at nominal energy. This probes sensitivity to an assumed distribution. The actual density across beam energies remains unknown. **No newly observed discrepancy is claimed.**

Even with independent old probabilities, removing the disputed Q constraints and reoptimizing, the 694 block plus the ±25 meV conditions requires s ≥ 1.438956. Including ±10 meV as well raises the bound to 1.439470. With the original groups and both folds, no nonnegative s works. The [signed changes](../../build/two-source/drift.json) localize the problem in the Williams example. Entries are residuals in units of the scored width.

| Reading | Reference | 34 nominal → ±25 meV | 36 nominal → ±25 meV |
|---|---:|---:|---:|
| 10° excitation | −0.898 | −0.875 → −1.605 | −0.530 → −1.253 |
| 20° 2s, method 2 | −0.941 | +0.515 → +1.691 | +0.999 → +2.189 |
| λ15 | +0.981 | +0.881 → +1.152 | +0.992 → +1.260 |
| H20 | −0.875 | −0.662 → −2.760 | −0.208 → −2.318 |
| H70 | +0.400 | +0.999 → +4.642 | +0.744 → +4.303 |
| S140/P140 | −0.280 | +0.828 → −1.307 | −0.402 → −1.783 |

For ratio R = N/D and folded denominator D′, event i contributes exactly wᵢ(ΔNᵢ − R ΔDᵢ)/D′ to the change. On 34, H20 falls by 0.016790, with −0.030966 from the numerator and +0.014177 from the changed denominator. Event 52906 alone contributes −0.008951. The same event accounts for +0.000835 of the +0.001093 change in H70. Event 42253 contributes −0.24247 to the −0.53384 change in S140/P140.

Both are two-source events with incident momentum on both modes, a π/4 rotation and an arc. Their radii are 4 and 4.5 Bohr. At p(K) = 2 their second phases reach 8π and 9π. The cotangent has a pole at **54.419875 eV** from the adopted dispersion. The observable scattering matrix stays bounded. This energy follows from the model grid and is not an identified hydrogen level.

A [controlled substitution](../../build/two-source/pole.json) holds only those events’ propagation phases at 54.4 eV. It recomputes the entire off-center background, source vectors and detector. At ±25 meV both targets start at 39/64. Freezing event 52906 alone gives 48 and 44, event 42253 alone gives 42 and 40, and freezing both gives **51 and 49**. The 140° ratios return to 2.214 and 2.049. The 20° 2s counts remain high at 0.14443 and 0.15298 against 0.133. The earlier packet with 1s transfer accounts for +0.01792 of the +0.02000 and +0.02022 changes there on 34 and 36. Freezing a phase is a diagnostic only.

Removing every active new column with an incident cotangent pole at momentum 2 leaves 24,684 new entries. With all older entries and independent probabilities, the nominal lower bound on s rises to 1.248829. A stored-count trial still passes at 1.25. Adding the ±25 meV test then excludes **all** s ≥ 0 even after dropping Q. Simply deleting the offending entries cannot restore stability.

## Next experiments

1. **Test whether the phase crossing follows the chosen radius.** Replace the point arc by a finite radial source with a width fixed by the inherited radial basis. Propagate its coherent amplitude before forming counts. Keep at least two independently refined radial descriptions and record how the phase, total flux, H20, H70 and 140° ratio change near 54.419875 eV. Recalibrate only on the original 100 eV training data. Apply the same control to the 1s transfer responsible for 20° 2s.
2. **Constrain path probabilities independently.** Derive a probability current at the two boundaries or retain the symmetric case as the physical control. Test whether the derivation can generate the required conditional preference across energies without using the observed counts to choose it. Keep the older paths’ [coordinate dependence](interval-research.md#is-the-representation-part-of-the-law) visible.
3. **Preserve a new data test.** The [Michigan study](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.63.052715) includes a 40 eV angular panel. The numerical readings with uncertainties are still needed for the [existing blind forecasts](december-transfer.md). Do not use the already fitted panels for blind validation.

The [host collection](../../build/two-source/reports.txt) concerns the older 1,038-condition fits. At 23:39 UTC 28/36 reports were available. At 54.3943 eV both parent fits retain 64/64. Adding one p orbital reduces the cell and mixed fits to 61 and 60 on 34, and 62 and 57 on 36. Six Brain and two D1 offset reports remained outstanding. D2 had finished all twelve.

[Reproduction and numerical checks](../../build/two-source/README.md) include all fitted events and the independent dense solves. The two-source study adds no simulator pass. Both preparations retain 52 open priority targets and two merged decisions across 261 cases.
