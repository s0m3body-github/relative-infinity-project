# Why two hydrogen calculations disagree at 54.4 eV

15 December 2026 · [Earlier finite pulse study](hydrogen-causal-return.md) · [Measured absolute scales](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) · [Input records, programs and reproduction](../../build/target-bridge/README.md)

**The earlier comparison changed two things at once.** The 36-orbital family has a larger set of radial functions for s, p and d. The 34-orbital family also allows f excitations. Holding the seven f functions fixed while enlarging the radial basis reduces the discrepancy in the background 2p yield from 0.06374 to 0.00165 a₀². The same calculation still misses the normalized 20° measurement by more than thirteen printed widths on each of these two targets.

**The choice of angular channels changes which measured band the return appears to support.** With the disputed totals withheld, every admissible stationary mixture falls inside Williams on both targets without f and between the measurements on both targets with f. The three frozen pulses meet all 64 priority bands on the new 45-orbital target only under the merged decision. All three fail on the 29-orbital control. Keep the two measurements and the gap flag.

The observable Q is the cross section for direct 1s → 2p excitation integrated over the outgoing electron direction. Pθ and Sθ denote the differential 2p and 2s counts. For each detector form Hθ = Pθ/Q and Rθ = Sθ/Pθ after summing the counts. Keep interference between partial waves within each event, weight singlet and triplet contributions by ¼ and ¾, and then average mutually exclusive events. No calibration uses the desired Q.

## A crossed test with four complete background calculations

The [initial protocol](../../build/target-bridge/protocol.md) specifies J = 6 and the six partial waves J = 4 through 9. The [full background extension](../../build/target-bridge/extension.md) covers all 113 partial waves on each new target. L and H are new calculations. A and B repeat the two earlier parents after adding two p functions to each. In the table, f refers to the angular momentum of a target orbital. J is the total orbital angular momentum of the two electrons. All four descriptions are approximations to the same hydrogen atom.

| Key | s, p, d, f functions | Total | Q in a₀² | Original absolute support | Merged priority passes out of 64 |
|---|---|---:|---:|---|---:|
| L | 10, 11, 8, 0 | 29 | 2.357247 | Gap | 40 |
| A | 10, 11, 8, 7 | 36 | 2.288641 | James | 41 |
| B | 13, 14, 11, 0 | 38 | 2.352380 | Gap | 41 |
| H | 13, 14, 11, 7 | 45 | 2.286991 | James | 38 |

The [target generator](../../quantum/electron_current/collision_light/radial.py) seeds the low states through the third shell. Other radial functions use the existing Laguerre scale and taper. The bound-state support stays at 40 a₀, the other support at 28 a₀ and the collision radius at 120 a₀. The subspaces are nested before diagonalization. Individual continuum eigenstates can move under enlargement. Every energetically allowed channel is retained, including positive-energy target states. Exchange runs through J = 32, with the original high-wave completion through J = 112 and the Born remainder. The largest stored defect for a new background sector is below 1.05 × 10⁻¹³. Changing the projection order from 320 to 224 moves any of the four totals by less than 1.08 × 10⁻¹¹ a₀². This checks quadrature at a given basis. It gives no error bound on the choice of basis.

The [complete signed results](../../build/target-bridge/totals.json) include all 106 rows and their calibrated references. These representative values use the printed width once. A positive residual means that the prediction is high.

| Observable | Measured | Reference (signed) | A (signed) | H (signed) |
|---|---:|---:|---:|---:|
| 20° 2s method 2, a₀²/sr | 0.116 ± 0.017 | 0.100 (−0.94) | 0.10142 (−0.86) | 0.10246 (−0.80) |
| H20, sr⁻¹ | 0.421 ± 0.008 | 0.414 (−0.88) | 0.31097 (−13.75) | 0.31016 (−13.86) |
| R90 | 1.60 ± 0.11 | 1.59 (−0.09) | 1.16338 (−3.97) | 1.14276 (−4.16) |
| R100 | 1.78 ± 0.24 | 1.73 (−0.21) | 1.20614 (−2.39) | 1.24473 (−2.23) |
| Williams Q, a₀² | 2.79 ± 0.24 | 2.8526 (+0.26) | 2.28864 (−2.09) | 2.28699 (−2.10) |

The two possible paths between A and B change f at different radial sizes. Average the two radial changes, (B − L + H − A)/2, and the two changes on removal of f, (L − A + B − H)/2. They add exactly to B − A. The interaction (H − B) − (A − L) records how much the f effect changes with radial size. Each term is also available separately.

| Contribution to Q, a₀² | B − A | Radial change | Removing f | Interaction |
|---|---:|---:|---:|---:|
| J = 6, scattering column before projection | +0.010198 | −0.000179 | +0.010377 | +0.000046 |
| J = 4–9, projected detector | +0.045155 | −0.001955 | +0.047110 | +0.001129 |
| All J and remainder | +0.063739 | −0.003258 | +0.066997 | +0.003217 |

At fixed f = 0 the radial change is −0.004867 a₀². At fixed f = 7 it is −0.001650 a₀². At fixed radial size, adding f reduces Q by 0.068606 and 0.065389 a₀² respectively. This explains why adding p functions alone did little to align the calculations.

## What changes in J = 6

The [unprojected channel record](../../build/target-bridge/compare.json) uses the unit incident spin column before the added return. For J = 6 on B there are 56 open exits. H adds 24, including 20 with positive target energy. The table gives changes H − B in outgoing probability per unit incident column. It separates the two 2p exits with outgoing electron angular momenta 5 and 7.

| Exit | Singlet change | Triplet change |
|---|---:|---:|
| 1s | +0.00170556 | +0.00063988 |
| 2s | +0.00008442 | +0.00001482 |
| 2p, ℓ = 5 | −0.00244274 | −0.00045352 |
| 2p, ℓ = 7 | −0.00013821 | −0.00003779 |
| Positive-energy d | −0.00332750 | −0.00097041 |
| Positive-energy f | +0.00539347 | +0.00095152 |
| Other f | +0.00004489 | +0.00002723 |

The full account also retains the other s, p and d channels. The two 2p losses are concentrated in ℓ = 5. More probability returns to 1s. Several other exits lose probability at the same time. Comparing two solutions cannot assign a particular outgoing f electron to a particular donor.

Brain independently solved H at J = 6 using iterative GMRES and no pair probes. The largest difference from the direct calculation across the visible complex amplitudes and first-order terms is below 3.06 × 10⁻¹¹. The integrated contributions before projection agree within 1.7 × 10⁻¹² a₀². Adding four g functions to A moves this contribution from 0.2340901 to 0.2327103 a₀². That change exceeds the radial shift at fixed f. A common f count does not settle angular convergence.

### One angular function accounts for most of the shift

The [f series](../../build/target-bridge/series.json) varies the number of f functions from zero through ten on both radial bases. The [g comparison](../../build/target-bridge/g.json) then holds seven f functions fixed. Each cell below is the unprojected J = 6 contribution in a₀² before adding the return.

| f functions | g functions | Smaller radial basis | Larger radial basis |
|---:|---:|---:|---:|
| 0 | 0 | 0.24449040 | 0.24428826 |
| 1 | 0 | 0.23362390 | 0.23318973 |
| 4 | 0 | 0.23345363 | 0.23337787 |
| 7 | 0 | 0.23409010 | 0.23393370 |
| 10 | 0 | 0.23346527 | 0.23333318 |
| 7 | 1 | 0.23195186 | 0.23189678 |
| 7 | 4 | 0.23271029 | 0.23237633 |

With just one f function its energy is +0.25 hartree on each basis. That single positive-energy state already reduces Q by more than the seven-function result. The increments change sign four and six times respectively. With just one g function its energy is +0.30 hartree. Again the first change exceeds the four-function shift on each basis. An explanation requiring a new bound state alone fails these controls. Adding a function changes the whole coupled solution, including the other continuum states. The table supplies no truncation error for the infinite atom.

## What changes in the fitted returns

Starting from [Hajduch’s proposal](../../foundations/five_dimensional_model/five_dimensional_process_model.md), each region holds the complex amplitudes of its collision channels and one or two initially empty paths. A [local unitary exchange](hydrogen-causal-return.md#the-local-operation) sends amplitude to the detector and back to the next encounter. The detector accumulates counts throughout the drive and the late return. Only the incident paths of the sixteen tested point operations have resolved delays. The excited modes keep their carrier phase. Treating them as instantaneous during the pulse is an assumption. Reuse the five distributions fixed before this study, all event strengths calibrated on the original 25 inputs at 100 eV, and the original common third-shell scale. The older orbital spaces, spin, energy and detector controls remain in the earlier archive.

### Changing six partial waves

For the [controlled substitutions](../../build/target-bridge/angles.md) keep every other sector fixed and switch f separately in each of J = 4 through 9. For fixed event and spin, the outgoing amplitude is affine in the six binary switches. Angular counts are quadratic. The delayed calculation obeys the same identity at each time because the incident propagation times are fixed and each J evolves independently. A constant, six single changes and fifteen pairs therefore determine the 64 count tables. Interpolate counts before division. Four further direct choices, including all six changes, agree within 2.05 × 10⁻¹² in counts. Keep [all A results](../../build/target-bridge/switch-A.json) and [all B results](../../build/target-bridge/switch-B.json).

| Frozen example | A after removing f in all six, passes | A choices with 64 passes | B after adding f in all six, passes | B choices with 64 passes |
|---|---:|---:|---:|---:|
| Stationary | 60 | 2 | 60 | 1 |
| Finite subset | 62 | 4 | 56 | 2 |
| 20 meV | 61 | 2 | 58 | 1 |
| 50 meV | 61 | 3 | 60 | 1 |
| 250 meV | 61 | 2 | 60 | 2 |

Each original panel passes all 64. On A the stationary Q rises from 2.511203 to 2.561767 a₀², reaching Williams. R90 goes from 1.70339 to 1.76846 and R100 from 1.54792 to 1.52266. All five lose both ratios. On B the stationary Q falls from 2.585025 to 2.535003 a₀². All five lose the absolute 140° 2p count and the normalized 20°, 100° and 140° readings. The earlier 20° 2s method 2 count still passes in each six-wave substitution. The changed set is an artificial mixture of partial waves and serves only as a diagnostic.

### Can different weights hide that change?

Retain 182,069 stationary entries and one common distribution. The original 1,718 conditions use the 694 nominal tests, four count folds and two additional central energies on all six original targets. The folds and extra energies reuse the printed bands for numerical stability. They do not measure new collisions. The third-shell calibration s still lies in [0.75, 1.25].

Omit every direct Q band, retaining normalized angular readings. For every distribution meeting the other 1,696 conditions, the [integer checks](../../build/target-bridge/bounds.json) require the six-wave removal on A to increase Q by at least 0.04840977 a₀² and the addition on B to decrease Q by at least 0.04797408 a₀². Even with the merged Q bands restored, the A diagnostic admits a refit on 1,782 conditions. The B diagnostic is infeasible even with all direct Q constraints omitted.

In fact H20 ≥ 0.413 sr⁻¹ on the changed B alone suffices as the extra condition. The [profile](../../build/target-bridge/profile-36-p2-toggle.json) maximizes this one ratio under different original inputs. The first three rows omit direct Q. The last also withholds the 23 absolute angular counts per panel. The experimental suite itself always keeps those counts.

| Original conditions before withholding | Upper bound on changed B H20, sr⁻¹ |
|---|---:|
| 694 nominal | 0.42095654 |
| 950 with folds | 0.41551080 |
| 1,718 with both offsets | 0.41231196 |
| 1,718 with absolute angular counts also withheld | 0.41905392 |

[Adding both backward limits](../../build/target-bridge/angles-36-p2-toggle.json) H100 ≤ 0.000956 and H140 ≤ 0.000511 lowers the 1,718-condition ceiling to 0.41117725. The single-limit shortfall is about 0.000688 sr⁻¹. Both the nearby energies and the absolute angular counts matter to the exclusion. The calibration choices and numerical stability conditions limit its physical interpretation.

The [bound calculation](../../rip_queue/bridge_bounds.py) writes each lower or upper limit as a linear count margin with a positive denominator. A nonnegative weighted sum of required margins plus a proposed violation has a strictly negative maximum over all columns and both endpoints of the shared scale. An [integer replay](../../rip_queue/causal_integer.py) checks the selected ratio and difference bounds using the stored binary counts exactly. The result is conditional on the finite library, independently of optimization tolerances.

### Restoring all partial waves changes the conclusion

The [complete test](../../build/target-bridge/full.md) keeps the return on J = 1 through 16 and uses the new target throughout J = 0 through 112. For each of the ten extra return sectors per target, the new incident solution agrees with the separate background to within 3.06 × 10⁻¹¹ in complex amplitude. The change in integrated background is below 4.2 × 10⁻¹² a₀². The maximum flux error in the five transfers is below 1.5 × 10⁻¹³ and the direct and time-domain stationary detector counts agree within 7 × 10⁻¹³.

| Frozen distribution | L passes | L Q | H passes | H Q | H normalized 20°, sr⁻¹ |
|---|---:|---:|---:|---:|---:|
| Stationary | 61 | 2.582371 | 63 | 2.516616 | 0.412831 |
| Finite subset | 62 | 2.587148 | 59 | 2.521244 | 0.412708 |
| 20 meV | 61 | 2.582780 | 64 | 2.516588 | 0.413082 |
| 50 meV | 60 | 2.585975 | 64 | 2.519542 | 0.413078 |
| 250 meV | 61 | 2.583024 | 64 | 2.516345 | 0.413062 |

The denominator is 64 with the merged integral. All five [L predictions](../../build/target-bridge/full-L.json) reach the Williams band but overshoot P140 and undershoot R100. Four also exceed H140. The 50 meV example additionally loses R140. All five [H predictions](../../build/target-bridge/full-H.json) fall in the gap between the absolute bands. The stationary example misses only H20. The finite subset also loses the first 140° 2s count and R90, R120 and R140. All ten preserve the 20° 2s method 2 count. In the 20 meV example, completing the other 107 sectors moves H20 from 0.409060 to 0.413082. This is enough to reverse the six-wave exclusion.

| Reading | Observation | Standard reference (signed) | 20 meV L (signed) | 20 meV H (signed) |
|---|---:|---:|---:|---:|
| 20° 2s method 2 | 0.116 ± 0.017 | 0.100 (−0.94) | 0.12222 (+0.37) | 0.12251 (+0.38) |
| P140 | 0.00103 ± 0.00028 | 0.000957 (−0.26) | 0.001323 (+1.05) | 0.001278 (+0.89) |
| R90 | 1.60 ± 0.11 | 1.59 (−0.09) | 1.63498 (+0.32) | 1.70024 (+0.91) |
| R100 | 1.78 ± 0.24 | 1.73 (−0.21) | 1.46470 (−1.31) | 1.73092 (−0.20) |
| H20 | 0.421 ± 0.008 | 0.414 (−0.88) | 0.417431 (−0.45) | 0.413082 (−0.99) |
| H100 | 0.000902 ± 0.000054 | 0.000897 (−0.09) | 0.000953 (+0.94) | 0.000907 (+0.09) |
| H140 | 0.000429 ± 0.000082 | 0.000459 (+0.37) | 0.000512 (+1.02) | 0.000508 (+0.96) |
| Williams Q | 2.79 ± 0.24 | 2.8526 (+0.26) | 2.58278 (−0.86) | 2.51659 (−1.14) |

The two absolute differential readings are in a₀²/sr, H in sr⁻¹ and Q in a₀². The original signed Williams comparison remains visible in the final row. Relative to the James central value of 2.1300 a₀², the same two predictions are high by 0.4528 and 0.3866 a₀², both outside its 10% allowance.

**Why H20 recovers.** The lower limit requires P20 − 0.413 Q ≥ 0. At 20 meV, completing the other waves raises P20 by 0.002518 a₀²/sr and reduces Q by 0.018593 a₀². The second change contributes 0.007679 a₀²/sr to the margin. Together they take it from −0.009990 to +0.000207 a₀²/sr. Holding Q at the six-wave value would give H20 = 0.410053. Holding P20 there would give 0.412082. Neither alone reaches 0.413. The [count check](../../rip_queue/test_bridge_results.py) finds this for all three pulses, with 74–76% of the margin improvement coming from Q. This arithmetic isolates the two contributions to the detector ratio. It makes no claim that the beam can vary them independently.

### What the duration controls

Different pulse calculations had different fitted probabilities. In a [matched replay](../../build/target-bridge/widths.json), keep each set of probabilities and its third-shell scale fixed across all four duration assumptions. The stationary limit retains the frequency-dependent phase at the incident energy. Each cell gives the original passes out of 1,718 followed by H passes out of 64.

| Weights fitted at | Stationary | 20 meV | 50 meV | 250 meV |
|---|---:|---:|---:|---:|
| 20 meV | 1711 / 64 | 1718 / 64 | 1702 / 62 | 1661 / 63 |
| 50 meV | 1697 / 64 | 1704 / 64 | 1718 / 64 | 1667 / 63 |
| 250 meV | 1653 / 57 | 1647 / 58 | 1628 / 57 | 1718 / 64 |

On H alone the first two distributions work in the stationary limit. The wide example needs its duration to restore seven readings relative to that limit. The 250 meV weights evaluated at 50 meV even lose the previously passing 20° 2s count. Across all twelve trials L keeps 56 to 61. The fitted widths describe the hypothesized source pulses. They have no independent status as measured beam widths.

## What holds for every admissible stationary mixture

The [complete L](../../build/target-bridge/effect-L.json) and [complete H](../../build/target-bridge/effect-H.json) integer bounds use only the earlier 1,696 conditions with direct Q omitted. Neither new target has to pass. At each radial size removal of f increases Q for **every** common distribution in that set. With f held fixed, the radial shift can have either sign.

| Difference in a₀² | Lower limit | Upper limit |
|---|---:|---:|
| L − A, remove f at smaller radial size | +0.06876291 | +0.07329388 |
| B − H, remove f at larger radial size | +0.06605218 | +0.07249943 |
| B − L, enlarge radial basis without f | −0.00391509 | +0.00830523 |
| H − A, enlarge radial basis with f | −0.00158952 | +0.01095633 |

The [sensitivity tests](../../build/target-bridge/robust.json) relax one assumption at a time. Both signs persist without the offsets and also when withholding the absolute angular counts. In all four rows the direct Q bands are omitted.

| Conditions retained | Minimum L − A | Minimum B − H |
|---|---:|---:|
| Nominal, 688 | 0.05931553 | 0.06083773 |
| With folds, 940 | 0.06590041 | 0.06385160 |
| With both extra energies, 1,696 | 0.06876291 | 0.06605218 |
| With extra energies but without absolute angular counts, 1,190 | 0.05724507 | 0.05540967 |

Under the 1,696 conditions, the [earlier exact bounds](../../build/causal-return/integer.json) give 2.49380844 ≤ Q_A ≤ 2.53190792. Add the L − A and H − A bounds separately and round outwards. This gives **2.562571 ≤ Q_L ≤ 2.605202** and **2.492218 ≤ Q_H ≤ 2.542865**. L must lie inside Williams and H must lie in the gap. A is itself in the gap. B is above 2.56115 by the earlier B − A bound and below 2.61351 by B − L. The grouping follows the retained angular channels. These are simultaneous enclosures for the finite stationary library under the stated constraints. They do not measure hydrogen or assign odds to either experiment.

A [refit on L](../../build/target-bridge/joint-L.json) meets 1,782 conditions with 51 entries. A [single refit on both](../../build/target-bridge/joint-LH.json) meets **1,846 of 1,846** with 53 entries. It gives Q of 2.581382, 2.510359, 2.583267 and 2.514552 a₀² on L, A, B and H. This is also a witness for H alone. Both fits use the maximum allowed third-shell factor of 1.25. The 53-entry fit used the two new targets in choosing its probabilities. Its score counts correlated constraints, including numerical stability checks. It earns no new experimental passes.

## Does independent evidence resolve the experimental conflict?

**Keep the merged interval and both original scores.** [Bray and Stelbovics (1992)](https://doi.org/10.1103/PhysRevA.46.6995) distinguish a 52-channel calculation with 10s, 9p, 8d from 70 channels with 13s, 12p, 11d and 80 channels with 10s, 9p, 8d, 7f. Their discussion of Figs. 4–5 at 54.4 eV cautions about convergence of the 2p spin asymmetry. Their Table II reports 2p integrals of 2.32, 2.26 and 2.27 a₀² for 70CC, 80CC and the independent R-matrix calculation. Our targets use two additional p functions and a different numerical treatment. Agreement in direction of the 70CC to 80CC change is a comparison between calculations.

There is a separate internal inconsistency in the table. The [printed 52CC total for 2p](../../build/target-bridge/bray-tableII.png) is `2.32[-1]`, or 0.232 a₀². Check the [four amplitudes](../../build/target-bridge/bray-rows.png) on the same [original page](../../build/hydrogen-collision-response/bray92.pdf#page=13). Use only J = 3 and 4, both spins and the outgoing ℓ = J − 1 channel. With the [project conversion](../../quantum/electron_current/collision_light/response/benchmark.py) and the paper’s momentum normalization in Eq. 44, the inelastic probability is 4π² kᵢ k𝒇 |T|². Each term in the integrated sum is nonnegative. Thus

$$
Q_{2p} \ge 4\pi^3 \frac{k_f}{k_i}
\sum_{J=3,4}\sum_{S=0,1}
(2J+1)\frac{2S+1}{4}\left|T^{JS}_{2p,-}\right|^2.
$$

Reduce the magnitude of every real and imaginary component by half a printed unit, replace π by 3.14159 and use k𝒇/kᵢ > 0.89. Even allowing an 11 eV excitation at 54 eV suffices for that momentum inequality. The [exact rational check](../../build/target-bridge/source.json) yields **Q > 0.353677 a₀²** from these four entries alone. The rounded total permits at most 0.2325. This establishes that the entries cannot all hold in the stated convention. A mistaken exponent is plausible. Keep the printed value flagged and leave any replacement unspecified.

The 2.26(9) estimate in the adjacent column is credited to van Wyngaarden and Walters. It supplies no new absolute detector record. The [James et al. comparison and calibration](https://ntrs.nasa.gov/api/citations/19980111017/downloads/19980111017.pdf#page=12) and the [earlier audit of Williams and the Long reductions](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) still leave no decisive independent calibration. The [later polarization measurements](https://mural.maynoothuniversity.ie/id/eprint/9790/1/MC-Direct-Measurement-2004.pdf#page=1) constrain the light’s polarization. The [helium-normalized scattering data](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.61.012701) combine the 2s and 2p yields. Neither directly measures the separate 2p integral. Retain the closed interval approximately 1.917–3.030 a₀² and flag 2.343–2.550 between the original bands. The endpoints and their distinct uncertainty conventions stay in the original decision. There is no inferred confidence level for the merged interval.

## Next discriminating calculation

1. Hold the five earlier distributions and the separate 53-entry fit fixed. Extend g at fixed seven f functions on both radial bases. Start with J = 4 through 9 for cost and stability, then repeat all 113 waves and the sixteen returns before scoring. Preserve positive-energy exits. Compare the ℓ = J − 1 2p amplitude and the two spin contributions. The six-wave reversal above makes a complete calculation essential.
2. Check H20, P140, R90, R100, H140 and the 20° 2s method 2 count before changing a weight. The narrowest H20 clearance among the three pulses is only 0.000062 sr⁻¹. A controlled numerical shift of that size changes the pass decision. Repeat the two offset energies on the same targets if the central results survive.
3. Derive which local incoming states can supply the fitted probabilities and third-shell scale. The present fits borrow the earlier calibrated scattering background and detector, assume the empty return paths, and permit many independently weighted events. They do not yet derive a common matter and gravity law. The empirical register remains unchanged.
