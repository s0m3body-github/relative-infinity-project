# Five hydrogen angles constrain the returning wave

14 December 2026 · [Measurement decision](interval-research.md) · [Frozen predecessors](hydrogen-coherence.md) · [Inputs, signed replays and certificates](../../build/packet-test/README.md)

**The new interaction can supply the missing forward light. It sends too much of that light into one magnetic state.** With the 54.4 eV angular intensities constrained at 20°, 60°, 70° and 100°, the magnetic fraction at 15° must exceed **0.24914** on the 34-orbital atom and **0.24085** on the 36-orbital atom. Williams measured **0.188 ± 0.032**. Each bound covers every nonnegative probability mixture of the two new libraries, even allowing different mixtures on the two atoms. The five-angle test needs no absolute cross-section measurement, third-shell calibration, beam model or enlarged atom.

This is a rejection of a finite set of calibrated returns. Angular amplitudes, energies, the background collision and the calibration method remain physical assumptions. The result leaves other Hajduch mechanisms open. All data used here have now informed model development.

## The smallest useful detector test

Write Pθ for differential 2p production, Q for the same model's integrated 2p production and Hθ = Pθ/Q. The photon measurement λ15 is the fraction of P15 in the magnetic state with projection zero. The measured H values constrain the angular distribution. They do not set Q in absolute units. The [original population reading](../../quantum/electron_current/collision_light/response/angular_exchange/data/williams1981_photon.csv) and [normalized readings](../../quantum/electron_current/collision_light/response/material_channels/data/williams1981_ratios.csv) use the printed two-standard-deviation widths once. The 70° quantity here is normalized intensity. The historical misprint concerns a different quantity.

| 54.4 eV reading | Measured range | Calibrated reference | Signed reference residual in printed widths |
|---|---:|---:|---:|
| λ15 | 0.156–0.220 | PECS 0.2194 | +0.981 |
| H20, sr⁻¹ | 0.413–0.429 | Kingston 0.414 | −0.875 |
| H60, sr⁻¹ | 0.00346–0.00416 | Kingston 0.00389 | +0.229 |
| H70, sr⁻¹ | 0.00199–0.00259 | Kingston 0.00241 | +0.400 |
| H100, sr⁻¹ | 0.000848–0.000956 | Kingston 0.000897 | −0.093 |

These are separate reference curves. The [15° reference](../../quantum/electron_current/collision_light/response/angular_exchange/README.md#what-williams-actually-reported) clears the edge by 0.0006, less than one pixel in its source figure. Treat its priority status as dependent on the central trace. The experimental limit 0.220 is printed. The minimum model residuals at 15° exceed +1.91 and +1.65 printed widths respectively. No reference value enters those bounds.

### A check without an optimizer

Use only H20 ≥ 0.413 and the upper edges of H60, H70 and H100. Let the four margins be P20 − 0.413 Q, 0.00416 Q − P60, 0.00259 Q − P70 and 0.000956 Q − P100. Each is nonnegative for a passing mixture. Let M15 be the projection-zero contribution. For every candidate column the [integer check](../../rip_queue/test_packet_forward.py) verifies

\[
   f P_{15}-M_{15}+\sum_i w_i m_i <0.
\]

| Atom | f | w20 | w60 | w70 | w100 |
|---|---:|---:|---:|---:|---:|
| 34 | 0.24914 | 1.4950695754 | 26.6630494342 | 21.9466835039 | 98.6976365489 |
| 36 | 0.24085 | 1.9642169220 | 33.0003871885 | 37.3239746665 | 95.5732210626 |

Averaging preserves the strict inequality. Because P15 is positive, λ15 must exceed f. The [converse calculation](../../rip_queue/packet_forward.py) fixes the upper edge of λ15 and bounds H20. Its numerical optima agree with the integer upper bounds to the shown precision. Removed conditions here are diagnostic projections only.

| Upper limits enforced | Largest H20 on 34 | Largest H20 on 36 |
|---|---:|---:|
| H60, H70 and H100 | 0.443841 | 0.440768 |
| λ15, H60 and H100 | 0.406961 | 0.413496 |
| λ15, H60, H70 and H100 | 0.392566 | 0.402742 |

Four readings already exclude 34. On 36 the four-reading upper bound is above 0.413. Including H70 puts both below the required minimum. The [full numerical report](../../build/packet-test/forward.json) includes the attaining mixtures at numerical precision, the one-sided limits and exact weighted bounds. Its column indices start with the new libraries. Other joint reports prepend the older 159 launches.

## A finite local interaction

In the [physical proposal](../../foundations/five_dimensional_model/five_dimensional_process_model.md) a region has an internal record and exchanges changes with its neighbors. Here the record is a finite complex amplitude in each open orbital and spin channel, with incoming ground-state electron flux. A launch excites a mode of the region. Neighboring path segments transmit phase. At the far end a specified mode can reverse sign. At the near end a fraction of the amplitude leaves on each return. The stationary sum describes repeated passages. The detector first combines coherent contributions within a channel, then counts magnetic populations and coherence with the original spin weights. Distinct event types are sampled incoherently. The collision background, radial ports and momentum dispersion are inherited inputs. Nothing in this stationary calculation derives them from a deeper common law.

For each active partial wave and spin let S be the background scattering matrix, b its incident ground column and o the complex amplitude emitted by a real spatial source. The [outer return](../../rip_queue/packet_return.py) leaves the ground state alone. On excited exits the length L is the selected port radius or π times it, with phase φᵢ = Lpᵢ + δ and δ = 0 or π/2. For exit kinetic energy K in atomic units use p² = 2K + (K/c)². With D = diag exp(iφ), the far operation Z = DMD uses M = I or I − 2uu†. The axis u is the normalized excited part of o, optionally multiplied by the angular sign (−1)^((ℓ_atom+ℓ−J)/2).

Choose one load group per sector, per pair of angular momenta, or per such pair and equal orbital energy. For a group G the dimensionless load is g = κ Σᵢ∈G |oᵢ|²/8. Diagonal R and T have entries r = 1/(1+g) and t = √(1−r²). On active channels

\[
  U_{\rm exc}=R-TZ(I-RZ)^{-1}T,\qquad U=\mathrm{diag}(1,U_{\rm exc}).
\]

Zero load bypasses the path. Total launch power ≤ 10⁻²⁰ also bypasses it. The near scattering block with rows (R, −T), (T, R) and the far operation preserve flux. With the transpose on the reverse side the full map is USUᵀ, symmetric and unitary for symmetric unitary S. Its ground column is Ub. A rephasing or an isometric split into identical labels carries b and o together, with unchanged momentum, sign and load group. The reflected mode moves with the embedding. The orthogonal empty mode stays empty. This fixes the [earlier reconstruction dependence](interval-research.md#is-the-representation-part-of-the-law). A new orbital with a different energy is a physical convergence test.

The [second hypothesis](../../rip_queue/packet_supply.py) lets the ground channel supply amplitude. Use the same κ, L, δ and source, now including 1s. Before the excited return apply

\[
 g=\kappa o^\dagger o/8,\quad a=g/(2+g),\quad
 V=I-\frac{2a\cos\phi_0}{a\cos\phi_0-i\sin\phi_0}
          \frac{oo^\dagger}{o^\dagger o}.
\]

The eigenvalue on o has unit magnitude. The full operation UVSUᵀ is reciprocal **conditional on** o†S = −oᵀ in the chosen real-source convention. The actual archives check only o†b = −o₀, within 2.5 × 10⁻¹³ on the six 54.4 eV descriptions. Full reciprocity and arbitrary isometric embedding were tested on constructed matrices. All incident columns of the physical atom remain unverified.

## Calibration and individual outcomes

The [calibration](../../rip_queue/packet_study.py) keeps 320 real spatial patterns, three load groups, two paths, two phase choices, three reflection choices and three spin selections. Each library has 34,560 trials. Each strength minimizes the side-specific RMS in the 25 original 100 eV excitation readings on 34 orbitals, using zero plus 96 log-spaced strengths from 2⁻¹⁶ through 2⁸ and 12 local refinements. This search does not enclose all continuous strengths. Positive-energy channels are retained. The change acts at J = 1 through 16 with the inherited partial waves through J = 112 and the original high-wave completion. The detector retains the absolute and normalized observables separately.

| Diagnostic | Excited exits only | With 1s transfer |
|---|---:|---:|
| Stored trials after collapsing the zero-strength duplicates within each library | 17,098 | 16,826 |
| Positive against the [previous 29-constraint obstruction](interval-research.md#why-reweighting-cannot-fix-the-data-together) | 75 | 344 |
| Both 10° excitation and 2p counts on all six descriptions | 0 | 107 |
| Both H20 and the 140° 2s/2p ratio on all six descriptions | 0 | 0 |

A positive result against the old weighted obstruction is a necessary opening for a new mixture. It guarantees no individual measurement. On 34 orbitals the first library reaches at most 6.815895 and 6.431806 a₀²/sr for the two 10° counts. The lower edges are 7.35 and 6.83. The reference gives 7.408 and 6.970. Ground transfer changes this conclusion. Neither library escapes the five-angle test even when the two are mixed.

An independent dense solve initially lost accuracy at exact resonance and very small coupling. The [revised solve](../../rip_queue/packet_return.py) keeps the reflected amplitude as a separate unknown and evaluates the small phase difference with expm1. The [batched implementation](../../rip_queue/packet_batch.py) uses a separate [analytic elimination](../../rip_queue/packet_kernel.cpp). The maximum change in total probability in the six nominal calculations was below 2.6 × 10⁻¹⁵. This bounds numerical flux error only.

## Can the older launches rescue the new ones?

Use the [previous 159 distinct launches](interval-research.md) alongside the 33,924 stored new entries. Keep one probability distribution across all targets and energies. The two parents are 34 and 36 orbitals. Each also has one-p and two-p extensions. Enrollment uses the 64 reference-passing readings among the 106 rows on each target at 54.4 eV. The 20 [third-shell measurements](../../quantum/electron_current/collision_light/response/material_channels/README.md) are scored on the two parents. PECS passes all 20 at the original scale. Use two plotted statistical bars and multiply all centers and both bars by the same s. The authors report an average 25% calibration uncertainty. The study treats 0.75–1.25 as a sensitivity range, with no associated coverage probability.

**Preserving the original path probabilities rules out the combined family at every s ≥ 0.** The 45 and 57 original settings reduce to 91 distinct groups with fixed internal quadrature weights. Each group can receive any probability, as can each new entry. A weighted sum of 28 required margins is at most −0.00000671513 on every one of the resulting 34,015 columns. Its coefficient of s is below −0.0000177148. The sum would have to be nonnegative for a pass. Four third-shell terms enter this proof, the upper edges on 34 for 3p at 20° and 30° and the 3s total, and the lower edge on 36 for 3p at 10°. The disputed absolute 2p integral has zero weight. The units of this weighted sum are arbitrary.

Next, give every old flight offset its own fitted probability. This deliberately relaxes the physical link within each path. The table shows the minimum common s as more constraints are restored. Counts of conditions include repeated observations and correlated reductions.

| Requirements, cumulative | Conditions | Minimum s |
|---|---:|---:|
| Six nominal 54.4 eV descriptions and third shell on both parents | 424 | 1.175269 |
| Add the 25 original 100 eV training counts and reference-passing controls on each parent | 500 | 1.212708 |
| Add both complete 50 eV panels | 556 | 1.212708 |
| Add the 54 eV controls | 578 | 1.220453 |
| Add the 16.5 eV controls | 638 | 1.299636 |
| Add the 30 eV controls | 662 | 1.331576 |
| Omit the disputed integral on all six descriptions from that last test | 656 | 1.331576 |

The [merged direct interval](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) remains 1.917–3.030 a₀² with the unsupported gap explicitly labeled. Dropping this input is a robustness check. No extra width is transferred to angular data. The other energies constrain the common probabilities, which in turn constrain third-shell light at 54.4 eV. The calibration multiplier never changes a 16.5 or 30 eV reading.

### Which lower-energy readings matter?

With the 54.4, 100, 50 and 54 eV conditions and the disputed integral omitted, keep 0.75 ≤ s ≤ 1.25. Independently optimize each low-energy reading while withholding all others at 16.5 and 30 eV. These are retrospective bounds. The extremizers can differ.

| Additional observable | Original edge | Closest possible on 34 | Closest possible on 36 | Reference |
|---|---:|---:|---:|---:|
| 16.5 eV, λ60 | ≥ 0.799895 | ≤ 0.797085 | ≤ 0.817245 | Wang 0.810880 |
| 30 eV, 156° summed excitation in a₀²/sr | ≤ 0.01334943 | ≥ 0.01309945 | ≥ 0.01344730 | PECS 0.01233145 |

The 34 population and 36 excitation separately require s ≥ 1.256848 and 1.259659 to six decimals. Only the first bound needs the population. Only the second needs the Michigan reading. A single target does not give both exclusions. The [population and coherence curves](../../quantum/electron_current/collision_light/response/separated_pair/phase.py) and [resolved intensities](../../quantum/electron_current/collision_light/response/pair_contact/figure.py) come from scans. The [Michigan table](../../quantum/electron_current/collision_light/response/distorted_return/data/grafe30.csv) supplies separate extraction limits.

Allow the original four pixels on the signed population and coherence data, three pixels on resolved counts and the stored outer Michigan caps. Keep the primary list of reference-passing points. The two individual misses can then overlap their respective outer intervals of λ60 ≥ 0.796757 and excitation ≤ 0.01373475. **Together those two conditions still require s ≥ 1.2512395.** The small excess is sensitive to additional systematics. All reference-passing low-energy rows with their outer caps require s ≥ 1.2787979. Adding all 32 spin conditions raises the bound to 1.2906360. These bounds retain the other energies' original criteria. They cover the documented extraction choices at 16.5 and 30 eV only.

The [Fletcher calculation](../../rip_queue/packet_spin.py) keeps both reductions at 57, 77, 107, 147 and 197 eV on all three original atoms, plus the 3.2 eV bracket on 34. It forms (S − T)/(S + 3T) after summing the spin counts. Adding these conditions alone to the higher-energy block gives s ≈ 1.229166. The separate 36-orbital 147 eV ionization baseline changes the spin counts by up to 5.78 × 10⁻⁸ and leaves this minimum unchanged at the precision shown.

## Replay of one apparent success

A [32-event example](../../build/packet-test/replay.json) with independent offsets and s = 1.20 fits all 424 nominal conditions. The older paths carry 49.36% of the probability, the new excited returns 3.43% and ground-supplying returns 47.21%. All six descriptions entered this fit. The original signed scores stay available for the full 106 rows, including both 100° detector reductions and the earlier 20° 2s pass. The independent [dense replay](../../rip_queue/packet_replay.py) agreed with the batched count pairs to 2.64 × 10⁻¹¹ and third-shell values to 1.33 × 10⁻¹³ in absolute numerical units.

| Target | Original → merged out of 64 | H20 | 140° 2s/2p | Q in a₀² | Direct support |
|---|---:|---:|---:|---:|---|
| 34 | 63 → 64 | 0.413165 | 2.16589 | 2.50871 | gap |
| 34 + p | 63 → 64 | 0.418068 | 2.28240 | 2.51680 | gap |
| 34 + 2p | 63 → 64 | 0.413163 | 2.10775 | 2.50333 | gap |
| 36 | 64 → 64 | 0.425034 | 2.37579 | 2.59489 | Williams |
| 36 + p | 64 → 64 | 0.424371 | 2.39304 | 2.58826 | Williams |
| 36 + 2p | 64 → 64 | 0.420227 | 2.28974 | 2.57767 | Williams |
| 12 control | 52 → 52 | 0.417004 | 2.76892 | 2.58471 | Williams |

At nominal s = 1 the third shell keeps only 15/20 on each parent. Frozen on the other beams the mixture keeps 28/28 at 50 eV on all three targets. On 34 and 36 it retains 25 and 24 training counts out of 25, only 13 and 14 of the 23 reference-passing 100 eV rows, 10/11 at 54 eV, 26/30 at 16.5 eV and 11/12 at 30 eV. The signed phase and population panel alone gives 14/21 and 13/21, against 17/21 for Wang. Reversed-field spin at 107 eV misses by −2.82 and −7.19 of the scored widths. The 34-orbital 57 eV bracket gives a contrast of 0.227904. Every transfer uses the original detector.

The [energy sensitivity](../../rip_queue/packet_beam.py) averages numerator and denominator separately with relative weights 1, 2, 1 at the two offsets and center. At ±10 meV the example keeps 57 and 53 of the 64 merged priority readings. At ±25 meV it keeps 43 on both. Even reoptimizing all 34,083 probabilities with the disputed integral omitted cannot satisfy the nominal angular and third-shell requirements plus the ±25 meV angular conditions at **any** common s ≥ 0. The angular conditions without the third shell have a feasible mixture. This is a stability test. The actual beam profile is unknown.

The earlier, frozen 1,038-condition fits have separate [host records](../../build/packet-test/reports.txt). At 23:12 UTC 26 of 36 reports were available, five from Brain, nine from D1 and all twelve from D2. Both parent fits keep 64/64 at 54.3943 eV. On 36 plus one p orbital the cell fit falls to 62 and the mixed fit to 57. At 54.408 eV on the 36 parent the two fits keep 58 and 59. These runs test the previous law.

## What to try next

1. **Change the magnetic coupling first.** Test two independently specified real spatial source modes in the interaction region, one radial and one with angular dependence fixed by the incident orbital state. Derive their relative phase from propagation, preserving rotation symmetry and total flux. A free correction at the detector would consume the comparison. The first calculation for every new launch is the five-angle weighted sum above on both targets. A successor needs at least one column capable of overcoming each negative sum.
2. **Check the 1s cost and the positive-energy exits.** Keep the same 100 eV calibration and check elastic scattering and Fletcher spin when ground flux changes. Evaluate the 28 grouped inequalities before any fit. Preserve common probabilities across outgoing energies. Test the additional p orbitals and the energy folds before spending time on an expanded mixture search.
3. **Reserve a genuinely new transfer.** The 40 eV Michigan angular counts with widths are still needed for the [existing blind forecasts](december-transfer.md). Do not use a trial already selected on that panel as its own forecast.

## Reproduction and limits

The [local index](../../build/packet-test/README.md) gives input locations, run order and the full test commands. [Exact verification](../../rip_queue/packet_exact.py) converts each binary64 input to an integer over 2²⁵⁶, rejecting any inexact conversion. The calculation uses integer products, exact common scale coefficients and upward rounding after normalizing the original quadrature weights by their exact sum. A strictly negative upper bound for every event excludes any nonnegative mixture. For positive scale coefficient c and maximum column value m < 0, feasibility requires s ≥ −m/c. The independent numerical searches supply near-boundary trials. The arithmetic certificates apply to stored counts and endpoints. They do not bound truncation of the atom, modeling assumptions, errors in the training data or physical systematics outside the stated intervals.

Twenty packet tests, 79 focused simulator tests and 960 full simulator tests passed. Both 261-case replays retain 52 open priority targets, with no unreviewed protocols. This research adds no pass to the simulator.
