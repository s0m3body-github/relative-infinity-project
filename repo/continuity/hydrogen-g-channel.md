# Testing the returning hydrogen wave against two excitation shells

15 December 2026 · [Earlier angular comparison](hydrogen-target-bridge.md) · [Local operation and calibration](hydrogen-causal-return.md#the-local-operation) · [Archive and replay](../../build/g-channel/README.md)

**The 49-orbital target exposes a conflict at 40°.** One common stationary distribution passes 2,053 of 2,054 correlated checks. Its sole miss is the ratio of 2s to 2p counts at 40° on that target. The other checks require a ratio above 0.46860729, even after withholding both disputed absolute totals. The printed upper limit is 0.464. The standard reference gives 0.408.

**This is a numerical stability result.** The measurements at nominal energy can be fitted. Adding the earlier count averages still permits a fit. The conflict appears when requiring the same distribution to work at two nearby numerical energy settings as well. Keep the 40° measurement and the existing absolute decision. [Full test and localization](#the-full-exclusion-and-one-failing-prediction) · [Interactive comparison of 3s calculations](../../build/g-channel/profiles.html)

## Two separate questions at 54.4 eV

1. Does a common distribution of returns on hydrogen survive another target angular momentum? The [first protocol](../../build/g-channel/protocol.md) keeps the radial sizes and seven f functions of the earlier A and H calculations. A4 and H4 append four g functions. This changes the available states of the target atom, including the positive-energy continuum. The incident electron, energy, detector and calibration stay fixed.
2. Do those returns also describe excitation into the third shell? The [second protocol](../../build/g-channel/third.md) extends the same 17 angular and three integrated 3s, 3p and 3d observations from the original 34 and 36 parents to both pairs. This is a separate detector prediction on each approximation to the atom. The observations are shared.

Following [Hajduch's proposal](../../foundations/five_dimensional_model/five_dimensional_process_model.md), a region holds channel amplitudes and the contents of initially empty return paths. A local exchange sends part to open exits and the remainder into the next encounter. The retained model uses quantum amplitudes, unitary exchange, one or two paths, a fixed incident phase, and the original electron collision calculation as the background. These are assumptions. The detector first adds amplitudes coherently within each event. It sums intensities for unobserved spins with weights ¼ and ¾, across times, and then across mutually exclusive events. Rates and ratios are formed after the count sums. No dynamics yet derives the distribution of events. A common fit across target descriptions tests numerical stability.

The former 25 inputs at 100 eV still set the individual strengths. The original 1,718 conditions include 694 nominal tests, 256 tests on folded counts and 768 tests at two nearby incident energies. Repeated settings share measured bands. The 1,846-condition extension adds 64 readings on each of L and H. A is already in the original panel as 34 plus two p functions. Third-shell tests at A and H give 1,886 conditions. Adding the two g targets gives 2,014 before their third-shell readings and 2,054 with them. A fit to 2,054 conditions would still use fewer independent observations. The excitation, spin, energy and angular controls in the older studies remain in force. The three stored pulses resolve the incident delay on the earlier timed operations only. The other modes keep their carrier response.

Keep the [absolute decision](../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md). Q denotes the angle-integrated direct 1s → 2p cross section. The working interval is 1.917–3.030 a₀² rounded. Mark the open gap 2.343–2.550 as supported by neither measurement, and keep both original scores. The third-shell calibration has a different final state and shares experimental procedures with the angular work. It cannot resolve the disagreement between James and Williams. Neither a new theoretical calculation nor an adjustable distribution supplies an independent absolute calibration.

The targeted recheck found a [JPL abstract](https://ntrs.nasa.gov/citations/20060036461) describing the same threshold-to-1.8-keV light measurement as the [James study](https://doi.org/10.1103/PhysRevA.55.1069). It gives no independent 54.4 eV direct yield. The [earlier optical work](https://pmc.ncbi.nlm.nih.gov/articles/PMC6696584/) still requires interpolation, a normalization and a cascade correction. The Mahan comparison squares in Figure 5 of the 2006 paper are at different energies from the 54.4 eV 3s point and address another shell. None gives a basis for choosing one of the disputed direct measurements.

## Where the third-shell check fails

[Williams et al. (2006), pp. 721–722 and Figs. 1 and 5](https://doi.org/10.1088/0953-4075/39/3/023) separate decay components in Balmer light and tie them to a separately measured 3p total from Lyman β. Their calibration includes inelastic and elastic scattering and relative gas flow. They quote 25% **average** calibration uncertainty with contributions of 10%, 12% and 3%. The plotted bars describe counting statistics. No joint covariance for the plotted data is assumed here. The inherited test multiplies the plotted observations and both bars by the same s in [0.75, 1.25]. For observation m with plotted tips l and u it accepts a prediction y when

    s (2l − m) ≤ y ≤ s (2u − m).

This choice of a shared bounded multiplier is a sensitivity experiment. It does not give the probability that a calibration error of this size occurred. Keep the nominal score at s = 1. Signs use the appropriate side of the plotted bar and y/s − m. Both printed calculations, PECS and CCC, pass all 20 nominal bands. On integrated 3s they give 0.03591 and 0.03658 a₀², or −0.065 and +0.148 plotted widths. The older 19.6 and 16.5 eV controls keep their own energies. [All readings and parent checks](../../build/g-channel/parents.json) · [Source PDF](../../build/hydrogen-material-channels/williams2006-n3.pdf#page=10)

The printed 3s total is 0.0361101 with tips 0.0329769 and 0.0393083 a₀². The upper edge after doubling the bar is 0.0425065. At s = 1.25 it is 0.0531331. [Native PDF vectors](../../build/g-channel/marks-base.json) give 0.0424944 before scaling. The change of 0.0000121 arises from rounding during conversion to SVG. It leaves all six failures below intact. Moving just the native upper tip by 0.142–0.283 PDF points would bring each of those six predictions to its own limit. Five distances are less than half the 0.373 point line thickness. This is a sensitivity check on reading the drawing by eye. The centers of the vector strokes are encoded. Keep the archived limits unchanged.

| Target and operation | Integrated 3s in a₀² | Nominal passes / 20 | Passes at 1.25 / 20 | Minimum s for these 20 |
|---|---:|---:|---:|---:|
| A, background | 0.034387 | 20 | — | 0.9722 |
| H, background | 0.035011 | 20 | — | 0.9636 |
| A, six prior distributions | 0.05115–0.05131 | 15 | 20 | 1.2033–1.2071 |
| H, six prior distributions | 0.05396–0.05480 | 13–14 | 19 | 1.2695–1.2892 |
| A, new 50-entry distribution | 0.050340 | 15 | 20 | 1.1843 |
| H, new 50-entry distribution | 0.053076 | 15 | 20 | 1.2486 |

The six older forecasts are the stationary, finite-subset, 20, 50 and 250 meV examples from the earlier 1,718-condition study and the 53-entry stationary example from the crossed targets. On H every one has exactly one third-shell failure at s = 1.25. It is the integrated 3s yield, high by 2.21–2.42 plotted widths relative to the center. All six permit a common s if the calibration ceiling is relaxed. The 3p integral gives the upper limit on s. [A](../../build/g-channel/base-A.json) · [H](../../build/g-channel/base-H.json)

## Which readings require so much calibration?

The [search protocol](../../build/g-channel/search.md) allows a different nonnegative probability for each of the 182,069 stationary entries. Probabilities sum to one. Each ratio has a positive denominator, so its acceptable range is a pair of linear inequalities on the weighted counts. Minimize s with the same probabilities across experiments. For each reported minimum the archive includes a numerical trial and nonnegative weights on the inequalities. Summing those inequalities puts an upper bound on the margin of every library column at a given s. A strictly negative maximum excludes every mixture. This gives a necessary lower bound on s without trusting the optimizer.

| Retained checks, before adding g | Count with the extra 40 | Lower limit on s, rounded | With all direct Q constraints omitted |
|---|---:|---:|---:|
| Nominal | 862 | 1.144986 | 1.144986 |
| Plus count folds | 1,118 | 1.204386 | 1.204386 |
| Plus both offset energies | 1,886 | 1.223669 | 1.223669 |
| Also omit absolute second-shell angular counts on these panels | 1,310 | 1.107505 | Included in omission |

The 50-entry distribution at s = 1.25 is a strict feasible example. It was [frozen separately](../../build/g-channel/follow.md) before scoring the modified detectors. The solution uses the merged decision, with both A and H in the gap. It was selected after seeing the third-shell data. The [integer audit](../../build/g-channel/integer-base.json) checks its normalized weights and all 1,886 conditions. A second audit without direct Q uses 52 signed inequalities. On all 182,069 columns, exact integer arithmetic on the stored binary inputs proves s > 1.22366934. The optimization estimate is 1.22366935 rounded. [Search and signed scores](../../build/g-channel/scale-base.json)

Only four **upper** third-shell endpoints enter that certificate. Keep the other 48 one-sided inequalities fixed and reprice [all fifteen nonempty subsets](../../build/g-channel/core.json) of the four. The reduced tests yield necessary bounds for the larger system. Each row represents a different optimization.

| Third-shell endpoints retained | Required multiplier, rounded |
|---|---:|
| Integrated 3s on H | 0.79785 |
| Integrated 3d on 36 | 1.16860 |
| 20° 3p on 34 | 1.08475 |
| 30° 3p on 34 | 1.15111 |
| Integrated 3d on 36 and 30° 3p on 34 | 1.21840 |
| All four | 1.22367 |

Thus the isolated 3s failure of the older distributions is a poor guide to which calibrations matter after refitting. Even if each of the four measurements were allowed a separate multiplier, at least one must reach the common lower limit. Increasing any multiplier helps its upper inequality. No lower third-shell endpoint enters this argument. The signs give no reason to reject a particular datum.

For a separate [withheld calculation](../../build/g-channel/blind-base.json), remove every direct Q and every third-shell condition from the earlier 1,718. No H data enter these 1,656 controls. The 3s minima are 0.039421 on A and 0.040295 on H. The trial minimizing H gives 0.039813 on A. Both pass the original 3s integral at nominal calibration. That same trial fails three angular 3p readings and both integrated 3p and 3d on each target. On H alone the nominal subset of 648 controls permits 0.034176. These are numerical extrema on the existing library. The history of its construction already includes the measured system.

## A calibration-independent difference in the 3s prediction

For spin σ and total orbital angular momentum J, call the projected background amplitude b and the change z. The detector accumulates |b|², 2 Re(b* z), |z|² and any released incoherent intensity, with factor π(2J + 1)/k² for incident wavenumber k. For the 3s final state the outgoing electron has orbital angular momentum J. Integrating over directions separates different J. Sum both spin columns, all J through 112 and the Born remainder. The [A record](../../build/g-channel/terms-base-A.json) and [H record](../../build/g-channel/terms-base-H.json) close this account against a separate integrated calculation for all seven distributions.

| Contribution to the 50-entry forecast, a₀² | A | H |
|---|---:|---:|
| Background including remainder | 0.034387 | 0.035011 |
| Interference | −0.000685 | −0.000724 |
| Squared return | +0.016638 | +0.018788 |
| Incoherent release | 0 | 0 |
| Integrated 3s | 0.050340 | 0.053076 |

At J = 5 and 6 on H the squared return term contributes 0.004586 and 0.004530 a₀². The measured total cannot distinguish these sectors. [Figure 6 of Williams et al.](https://doi.org/10.1088/0953-4075/39/3/023) supplies calculated PECS and CCC percentages. Read the thin solid curve and centers of the first series of hollow squares, checking the horizontal tick positions and the two 3s peaks. The paper labels this angular momentum L. Retain the fraction beyond J = 15 in the normalization. These curves are theoretical benchmarks. A common absolute calibration cancels from each profile. The published CCC radial box and orbital sequence differ from ours. Adding g functions here does not reproduce that basis.

[![3s partial-wave predictions on H](../../build/g-channel/partial.svg)](../../build/g-channel/profiles.html)

[Choose a distribution and target](../../build/g-channel/profiles.html) · [Numeric series](../../build/g-channel/partial.json)

The fraction of 3s from J = 4 through 9 is 14.23% in PECS, 13.61% in CCC, 15.21% in the A background and 14.95% in the H background. The seven distributions put 39.20–40.11% there on A and 41.01–42.07% on H. Compare the **ratio of the two summed intensities** for a common distribution. [Minimizing this ratio on H](../../build/g-channel/share.json) gives the following lower bounds, rounded down, on the stored library. Each calculation omits every direct Q constraint.

| Constraints used | Number | Minimum share on H |
|---|---:|---:|
| Earlier panel without third-shell readings | 1,656 | 16.264% |
| Restore the two older third-shell panels | 1,696 | 35.801% |
| Include the crossed and extended panels | 1,862 | 37.478% |

This identifies a specific cost of satisfying the older third-shell constraints while preserving the angular, spin and energy controls. The large shift is already required before fitting the H third-shell readings. Agreement with the published percentages would be a useful check on a proposed mechanism. The percentages alone cannot reject one.

## Computing the enlarged atom

| Target | s, p, d, f, g functions | Orbitals |
|---|---|---:|
| A | 10, 11, 8, 7, 0 | 36 |
| A4 | 10, 11, 8, 7, 4 | 40 |
| H | 13, 14, 11, 7, 0 | 45 |
| H4 | 13, 14, 11, 7, 4 | 49 |

These are nested target spaces before diagonalization. A and the original 36 parent have different orbital lists. All four use the same seeded third shell, mesh, 120 a₀ collision radius, positive-energy open channels, exchange through J = 32, outer solution through J = 112 and Born completion. The added local response acts in J = 1 through 16. The [six-wave diagnostic](../../build/g-channel/protocol.md) changes J = 4 through 9 and holds 107 sectors fixed. Only the complete substitutions test a single atom.

The large interior solve uses the [same outgoing matrix](../../rip_queue/g_inner.py) written as R + U F Uᵀ. R is real symmetric. U selects every row or column with a nonzero imaginary entry and F retains their complete imaginary contribution, including off-diagonal entries. Factor R once for both parts of the sources and the selected unit columns. Eliminate the complex feedback on this smaller set, using the ordinary transpose. This requires an invertible real interior. An unsuccessful real solve raises an error. It changes no physical term.

At J = 6 the [independent iterative runs](../../build/target-bridge/g.json) and direct runs with g agree within 4.43 × 10⁻¹² a₀² on the unprojected 2p contributions. The largest amplitude discrepancy is below 3.31 × 10⁻¹⁰ on the compared columns, visible exits on A4 and every open exit on H4. Repeating the older complex solve without g using the real factorization reproduces the outgoing probe columns within 9.84 × 10⁻¹¹. Two [duplicate calculations](../../build/g-channel/cross.json) on different hosts agree within 4.04 × 10⁻¹¹ on H4 at J = 11 and 12. The two projection orders and the comparison of batched and individual events check numerical implementation. No bound on basis truncation or experimental bias follows.

## What the g channels change

The [complete A4](../../build/g-channel/full-A.json) and [complete H4](../../build/g-channel/full-H.json) records retain 106 detector readings and their signed comparisons in each case. The [A4 follow-up](../../build/g-channel/seventh-full-A.json) and [H4 follow-up](../../build/g-channel/seventh-full-H.json) use the new distribution. The maximum stored sector defect across the enlarged targets is below 9.56 × 10⁻¹². The two Q projection orders agree within 9.5 × 10⁻¹² a₀². The independent integrated third-shell checks differ by less than 1.33 × 10⁻¹¹ a₀².

| Background | Q before, a₀² | Q changing J = 4–9 | Q with all g sectors | Complete change | 3s with all g sectors |
|---|---:|---:|---:|---:|---:|
| A → A4 | 2.288641 | 2.281824 | 2.278540 | −0.010101 | 0.033924 |
| H → H4 | 2.286991 | 2.279401 | 2.275559 | −0.011432 | 0.034570 |

At J = 6 there are 68 → 83 open exits on A and 80 → 95 on H. All 15 added exits in each calculation have positive target energy. On A the outgoing 2p probability for orbital momentum 5 changes by −0.00031051 singlet and −0.00004168 triplet. For momentum 7 the changes are −0.00009086 and −0.00000464. On H the respective pairs are −0.00036353 and −0.00005621, then −0.00006793 and −0.00000326. All four columns lose more through the lower orbital momentum. The two added target spaces redistribute other exits too. Where a particular outgoing electron came from cannot be inferred by subtraction.

The table gives second-shell priority passes out of 64 under the merged rule. The middle columns use [A with six substitutions](../../build/g-channel/middle-A.json) and [H with six substitutions](../../build/g-channel/middle-H.json).

| Frozen distribution | A | Six on A | A4 | H | Six on H | H4 |
|---|---:|---:|---:|---:|---:|---:|
| Stationary | 64 | 58 | 59 | 63 | 56 | 57 |
| Finite subset | 64 | 58 | 59 | 59 | 55 | 56 |
| 20 meV | 64 | 58 | 57 | 64 | 57 | 57 |
| 50 meV | 64 | 61 | 61 | 64 | 61 | 60 |
| 250 meV | 64 | 58 | 58 | 64 | 57 | 57 |
| Earlier 53 entries | 64 | 57 | 56 | 64 | 56 | 55 |
| New 50 entries | 64 | 57 | 56 | 64 | 56 | 55 |

In all fourteen six-wave substitutions the normalized 20° 2p intensity fails. **Every complete calculation restores it.** All fourteen complete transfers miss the summed 10° count low, the 15° magnetic population high and the 90° ratio high. H4 also misses the 40° ratio high in every transfer. Every prior distribution still overpredicts integrated 3s on H4. The new distribution keeps all 20 third-shell checks at s = 1.25 on both enlarged atoms. All fourteen Q predictions lie in the gap. Restoring the original Williams score costs one pass on each. No frozen example passed both enlarged targets, so the prespecified further energy test on a surviving frozen example did not trigger.

For the 50-entry distribution the following signed residuals use the printed second-shell widths once. P and S are differential 2p and 2s counts in a₀²/sr. Hθ denotes Pθ/Q in sr⁻¹. Rθ denotes Sθ/Pθ. The Q row shows Williams on its own scale.

| Observable | Measured | Standard reference (signed) | A4 (signed) | H4 (signed) |
|---|---:|---:|---:|---:|
| Sum at 10° | 7.92 ± 0.57 | 7.408 (−0.90) | 7.32552 (−1.04) | 7.34101 (−1.02) |
| Magnetic fraction at 15° | 0.188 ± 0.032 | 0.2194 (+0.98) | 0.220757 (+1.02) | 0.221646 (+1.05) |
| S20, method 2 | 0.116 ± 0.017 | 0.100 (−0.94) | 0.118472 (+0.15) | 0.120285 (+0.25) |
| H20 | 0.421 ± 0.008 | 0.414 (−0.88) | 0.413675 (−0.92) | 0.413766 (−0.90) |
| R40 | 0.422 ± 0.042 | 0.408 (−0.33) | 0.46069 (+0.92) | 0.47880 (+1.35) |
| R90 | 1.60 ± 0.11 | 1.59 (−0.09) | 1.83047 (+2.10) | 1.78363 (+1.67) |
| R100 | 1.78 ± 0.24 | 1.73 (−0.21) | 1.70193 (−0.33) | 1.78371 (+0.02) |
| H100 | 0.000902 ± 0.000054 | 0.000897 (−0.09) | 0.0009206 (+0.35) | 0.0009021 (+0.00) |
| P140 | 0.00103 ± 0.00028 | 0.000957 (−0.26) | 0.001251 (+0.79) | 0.001254 (+0.80) |
| H140 | 0.000429 ± 0.000082 | 0.000459 (+0.37) | 0.0005003 (+0.87) | 0.0005011 (+0.88) |
| Q in a₀² | 2.79 ± 0.24 | 2.8526 (+0.26) | 2.501197 (−1.20) | 2.503296 (−1.19) |

## Bounds that do not depend on the seven distributions

[Reprice the complete stationary library](../../build/g-channel/effect.json) under the original 1,696 constraints alone. Omit all direct Q constraints. For each endpoint optimize a single distribution, held common across targets. Different endpoints need not occur at the same distribution. Round the extrema outwards and use integer sums on the stored binary readings to rule out violations.

| Comparison in a₀² | Lower limit | Upper limit |
|---|---:|---:|
| Q(A4) − Q(A) | −0.01489083 | −0.00855327 |
| Q(H4) − Q(H) | −0.01908933 | −0.00790094 |
| Q(A4) | 2.48397744 | 2.52184755 |
| Q(H4) | 2.48488023 | 2.52515502 |

Adding g lowers Q for every admissible stationary mixture on both targets. Both enlarged predictions remain in the gap for every such mixture. The change is smaller than the earlier f effect. The [one-function tests](hydrogen-target-bridge.md#one-angular-function-accounts-for-most-of-the-shift) give a reason to avoid extrapolating either increment to the exact atom.

In the same 1,696-condition calculation, including the third-shell readings on 34 and 36 but none on H or H4, the integrated 3s lower bounds on H and H4 are 0.0487960 and 0.0482915 a₀². Both exceed the nominal edge 0.0425065. When all third-shell readings are withheld, [the H4 minimum](../../build/g-channel/blind-full.json) drops to 0.039819 and the A4 minimum is 0.039265. The associated predicted J = 4–9 shares for the 50-entry distribution on A4 and H4 are 39.22% and 41.22%. Background shares are 14.24% and 14.01%. The sector discrepancy survives the enlargement. The share bounds above were calculated on H.

### Can refitting repair the shared angular failures?

Yes, in isolation. Add just the three shared failures on each of A4 and H4 to the 1,696 conditions. A [50-entry diagnostic](../../build/g-channel/angles.json) satisfies all 1,702 after exact normalization. This is a new fit. It gives 64/64 on A4, 63/64 on H4 and 60/64 on L. The 40° ratio on H4 is 0.47304 against a maximum of 0.464. L loses P140, R100, R140 and H140. The diagnostic also misses the 3s integral on H and H4. Without the six additional angular checks, the R90 minima are 1.33457 and 1.43563 on A4 and H4 respectively. No individual R90 obstruction explains the failure of every frozen distribution.

## The full exclusion and one failing prediction

With all four new detector panels and all six third-shell panels in place, the result depends on the numerical controls. The merged and omitted-Q problems give the same feasibility decisions. The following rows use the merged decision unless specified. Each successful row has its own distribution. [All 21 searches](../../build/g-channel/scale-full.json) · [Calibration and feasibility checks](../../build/g-channel/integer-full.json)

| Controls retained | Conditions | Result in the original range |
|---|---:|---|
| Nominal | 1,030 | Feasible, minimum s ≈ 1.152663 |
| Also require the four earlier count folds | 1,286 | Feasible, minimum s ≈ 1.225827 |
| Also require both earlier offset energies | 2,054 | Excluded |
| Omit all direct Q constraints from that set | 2,028 | Excluded |
| Also omit the absolute second-shell angular counts on these panels | 1,430 | Feasible, minimum s ≈ 1.115121 |
| Keep all second-shell conditions and only the two older third-shell panels | 1,974 | Excluded |
| Omit all direct Q constraints from that last set | 1,948 | Excluded |

The two [offset energies](hydrogen-causal-return.md) are 54.3943 and 54.3944 eV on the six earlier targets. No new offset was computed on A4 or H4. The offset conditions reuse measured bands as a sensitivity test. They change which common distributions remain available. **The exclusion is conditional on imposing numerical stability.** At nominal energy and with the four earlier count folds, fits still exist. The exclusion concerns the stationary library with fixed entries and one common distribution. The seven frozen transfers separately test three particular finite pulses and four stationary examples.

### Localizing the failure without dropping an observation

Hold out one computational repetition at a time and keep the remaining conditions unchanged. In the first three tests below the omitted target's measured readings still enter on other descriptions of hydrogen. The [trial records](../../build/g-channel/isolate.json) give the signed scores on every omitted panel. Each trial uses s = 1.25.

| Computation held out | Conditions satisfied | Events | Failures on the omitted computation |
|---|---:|---:|---|
| H4 | 1,970 | 52 | 15° magnetic population and R40 |
| A4 | 1,970 | 51 | 10° sum, P90 and R90 |
| L | 1,990 | 54 | P140, R60, R100, R140 and H140 |
| Only R40 on H4 | 2,053 | 52 | R40 high |

For the last trial the 40° ratios are 0.43972 on A, 0.45379 on A4, 0.46385 on H and **0.47205** on H4. The observation is 0.422 ± 0.042, with the calibrated reference at 0.408. The H4 forecast is +1.19 printed widths. The same 40° measurement passes at every other enrolled setting. The count uses the merged Q decision throughout. The 2,054-condition infeasibility and the strictly feasible 2,053-condition trial together establish that **the maximum simultaneous count is exactly 2,053**. Other choices of which condition to miss may exist.

Omit every direct Q band too. The 2,027 remaining conditions still force R40 on H4 above 0.46860729. This is at least 0.004607 above the original upper limit, about 0.110 of one printed width beyond it. The [conditional ratio bound](../../build/g-channel/ratio.json) tests a hypothetical violation by multiplying by the positive 2p count. The other inequalities include the 3p upper endpoints at 20° and 30° on 34, the 3s upper endpoint on H, the angular repetitions on L and the two earlier offset energies. There is no new reason to question the measured 40° ratio. Its different predictions for the same apparatus are a constraint on the model.

The original 52-entry trial puts integrated 3s on H at 0.05313243. This just passes the archived scaled edge 0.05313314 and exceeds the native PDF edge 0.05311801. A [separate stricter trial](../../build/g-channel/native.json) imposes the smaller upper edge on all six third-shell panels while retaining all original conditions except R40 on H4. It satisfies those 2,053 conditions, gives at most 0.05311740 on the six 3s totals, and predicts R40 = 0.472034 on H4. Strengthening an upper limit cannot remove the original exclusion. The maximum count survives this tip correction even though the first trial changes status.

### How far outside the original calibration?

Continue the optimization past 1.25 for diagnosis only. Use all columns without direct Q for the necessary lower bound. Restore the merged Q constraints for a strict example just above it. Both endpoints below are checked with integer arithmetic on the stored data. The example's weights are divided by their exact sum. [Trials, inequalities and margins](../../build/g-channel/relax.json)

| Third-shell panels in the enlarged problem | Necessary s greater than | Strict trial at s | Trial size |
|---|---:|---:|---:|
| Original 34 and 36 | 1.25262472 | 1.252635 | 54 |
| All six | 1.25543280 | 1.255443 | 56 |

The full fit would need about **25.54%** common calibration increase. The excess over the stipulated 25% ceiling is about 0.54 percentage points. The all-six lower bound uses the 20° and 30° 3p counts on 34 and integrated 3s on H. Restoring only the two older third-shell panels still leaves an exclusion. The relaxed solutions do not count as passes. Given the authors' average systematic estimate, this small excess has limited force as evidence against a physical mechanism. The robust statement concerns a particular rule, calibration range, finite library and specified sensitivity tests.

## Where the 40° excess enters

Freeze the 52-event trial that passes the other 2,053 checks. Write the signed excess as E = S40 − 0.464 P40 in a₀²/sr. For an event, spin and magnetic component with old and new amplitudes a and b, assign Re[(a + b)* Δaⱼ] to each change Δaⱼ, where the star denotes complex conjugation. The changes sum to b − a. Their assigned intensities therefore sum exactly to |b|² − |a|². Apply the same speed, spin and magnetic weights as the detector, then average the events. This symmetric assignment includes interference. It is an accounting convention and does not identify a unique path for an electron. [All 113 sectors and spin terms](../../build/g-channel/forty.json)

| Change at fixed probabilities | ΔS40 | ΔP40 | ΔE from background | ΔE from return |
|---|---:|---:|---:|---:|
| A → A4 | +0.00072234 | +0.00018889 | +0.00039977 | +0.00023493 |
| H → H4 | +0.00040794 | +0.00009215 | +0.00041370 | −0.00004851 |

H starts only 0.00000678 below E = 0. The return partly cancels the adverse background change. H4 finishes 0.00035841 above zero. On A the net change is larger, but its original margin is enough to remain inside the band. On H the three largest positive contributions to ΔE come from J = 6, 7 and 5, in that order. The J = 6 singlet contribution is +0.00014662 and the triplet contribution +0.00004562. At J = 5 they oppose one another.

For diagnosis only, start at H4 and substitute H in selected sectors. Compute the single changes to the counts and every pairwise interference term before division. Higher products vanish because an amplitude is affine in these switches and the detector records squared magnitudes. Reconstructing H and the earlier six-wave hybrid agrees with direct calculations within 4.1 × 10⁻¹⁵ a₀²/sr.

| Sectors reverted | Choices checked | Lowest R40 | Sectors at minimum | Choices inside R40 |
|---|---:|---:|---|---:|
| One | 113 | 0.467730 | 6 | 0 |
| Two | 6,328 | 0.465535 | 6, 7 | 0 |
| Three | 234,136 | 0.463920 | 5, 6, 7 | 1 |

A separate direct reconstruction of the unique triple gives 0.46391968 and 64/64 second-shell checks. It puts Q in the gap and misses integrated 3s high by just 0.00000021 a₀² beyond the scaled edge. This difference is smaller than the change from reading the PDF coordinates directly. Keep the miss. The hybrid mixes different descriptions of the atom and is ineligible as a physical solution.

## Priorities for the next physical test

1. **Test convergence at J = 5, 6 and 7 first.** Keep the 52-event distribution fixed. Vary the number of g radial functions on both targets near 54.4 eV and the two earlier offset energies. Resolve the 2s and 2p counts at 40° by spin, including interference. Check the complete atom through J = 112 before crediting an improvement. The unique triple identifies where to spend computation. It gives no license to delete sectors.
2. **Trace the link to the third shell.** At J = 5 and 6, test how the local exchange returning flux to 2p also excites 3s. A successor should derive its energy and channel dependence from one local interaction, conserve current and preserve the original 100 eV training data. Check the 20° and 30° 3p readings and integrated 3d early. Treat the calculated partial waves as a diagnostic and score the measured angular counts and totals directly.
3. **Retain the experimental decision.** A new absolute scale would need independent optical, energy, molecular and cascade corrections. Neither the old nor the enlarged stationary fit can choose between the two 2p measurements. A better calibration covariance for the third-shell counts could change the sensitivity test without altering the observed central values.

The project measurement suite and open register remain unchanged. The two preparations each cover 261 cases and retain 52 open targets including three unscored targets, and two merged entries. None of the numerical fits is promoted into the simulator.
