# What the completed hydrogen calculations constrain

**14 December 2026.** A collision rule can give the right backward signal and still put too little light into the forward directions. On 39 fixed backgrounds even arbitrary changes to the first four angular waves cannot reconcile a set of 20°–120° readings at 54.4 eV. This result uses Williams’s integrated 2p cross section. A second test drops that integral and excludes changes confined to the first three waves. Both tests omit 10° and 140° entirely.

[Measurements, computed waves and signed results](hydrogen-approach-grid.json) · [Queue receipts and saved examples](hydrogen-withheld-audit.json) · [Original laws, observations and controls](hydrogen-approach.md) · [Earlier forward limit](hydrogen-backward-ladder.md#12-december-2026-a-forward-constraint-on-every-low-wave-repair)

## What needs to change inside the collision

In [Hajduch’s proposal](../../foundations/five_dimensional_model/hajduch_in_plain_words.md) a region has finite capacity for physical changes. Here the proposed degrees of freedom are the joint electron amplitudes near a proton. The interaction can move amplitude between radial regions and orbital states as the electrons approach and separate. The detector counts scattered electrons, light from excited hydrogen and ionization for different incident spins. The experiments assume the quantum amplitude and detector rules. They test proposed local interactions within that description. They do not derive those rules from finite capacity.

The angular waves labelled by J add as complex amplitudes before the detector squares them. Changing one of them changes the pattern at many angles together. A local interaction should predict the responses in several J sectors from the same spatial law. Separate conservation of total angular momentum can be kept.

Let Pθ denote the differential 2p cross section in a₀²/sr, Q its integral in a₀² and hθ = Pθ/Q. The calibrated references pass the cuts used here individually. At 20°, h20 = 0.421 ± 0.008 per sr and Kingston gives 0.414. Williams gives Q = 2.79 ± 0.24 and the corresponding reference gives 2.8526. Hence P20 must reach 0.413 × 2.55 = 1.05315. The direct absolute 20° datum has a different reference outcome, 0.861 below 0.93. Its measured interval is excluded from all three proofs.

| Arbitrarily variable waves | Remaining angular cuts | Necessary P20 from those cuts | Required P20 | Allowed baseline amplitude error |
|---|---|---:|---:|---:|
| J = 0–2 | 13 from 20°–90° | < 1.020 | ≥ 1.05315 | 10⁻⁶ |
| J = 0–2 | 11 from 20°–120° | < 0.970 | ≥ 0.97293269 | 10⁻⁵ |
| J = 0–3 | 15 from 20°–120° | < 1.052 | ≥ 1.05315 | 10⁻⁷ |

The middle line uses P60 ≥ 0.0098 and h60 ≤ 0.00416 in place of the integral. The references give 0.0123 and 0.00389. Eliminate Q to get P20 ≥ 0.413 × 0.0098 / 0.00416. The last line adds two necessary consequences of Williams’s normalization, P60 ≤ 0.00416 × 3.03 and P80 ≥ 0.00135 × 2.55. They reuse Q. The external James optical scale remains a separate test.

For each of 12, 34 and 36 orbitals, fix either the bare background or one of the twelve independently trained interactions below. Hold the higher waves and Born completion fixed. Give every allowed 2s and 2p outgoing component in both spins in the stated J range an independent complex change, even allowing more flux than the incoming electron supplies. This includes changes that undo any original interaction in those waves. The last line therefore holds with J ≥ 4 fixed. Its gap is small and depends on the nominal detector and calibration.

The [integer weights](../../rip_queue/approach_bounds.py) identify zero-based rows of the archived Williams panel. Multiply each passing inequality by the positive count denominator. Its left side must be nonnegative and is a Hermitian quadratic form in the constant 1 and the free complex changes. A semidefinite search suggested positive weights. The [independent verifier](../../rip_queue/return_bounds.py) recomputes the sum with rational arithmetic from the stored binary amplitudes and angular columns. It inflates the diagonal to cover the stated error in each complex baseline amplitude and the rounding of the integer matrix. Positive leading minors of the negated matrix prove a strictly negative sum, which contradicts a simultaneous pass. The independent detector differed by less than 7 × 10⁻¹⁶ on the baseline readings.

These bounds apply to the stored monochromatic calculation, including its angular basis and speed factors. They bound neither errors of the atomic truncation nor the actual beam distribution. No general exclusion through J = 4 was obtained. A failed search for such an exclusion leaves feasibility open.

## A physical change trained only at 100 eV

D1 and D2 completed 358 sectors, including 18 checks between beam energies. The [twelve packet interactions](hydrogen-approach.md#a-separate-test-with-one-fitted-strength) each have one real strength acting during approach and separation in J = 3–12. Each was fitted once to the same 25 excitation readings on 34 orbitals. All 34 atom and beam combinations are available. The largest numerical probability imbalance was below 1.4 × 10⁻¹³.

The best training RMS was 0.69423 plotted widths for the core dipole at strength 0.04603789, compared with 0.72204 bare. It retains all 25 counts on both main targets. The two main targets are numerical representations of the same observations.

| Energy (eV) | Bare on 34 | Core dipole on 34 | Bare on 36 | Core dipole on 36 |
|---|---:|---:|---:|---:|
| 16.5 | 27/30 | 27/30 | 26/30 | 26/30 |
| 30 | 12/12 | 11/12 | 11/12 | 10/12 |
| 50 | 28/28 | 27/28 | 28/28 | 28/28 |
| 54 | 8/11 | 7/11 | 9/11 | 9/11 |
| 54.4 | 38/64 | 38/64 | 41/64 | 39/64 |

Each denominator counts readings passed by their calibrated references. At 30 eV the 12° reading is lost on both. At 50 eV on 34 orbitals, 107° moves to 0.00475324, +1.00362 acceptance widths, above 0.00474933. The reference gives 0.00454481. The small target loses 82° at 50 eV. At 54.4 eV the 140° 2s/2p ratio falls from 1.537 to 1.464 on 34 and from 1.426 to 1.358 on 36. Even the best ratio among the twelve reaches just 1.605 and 1.488. Every rule retains 20/20 third-shell readings on 34 and 19/20 on 36.

Fletcher’s ionization asymmetry improves at 57, 77, 107 and 197 eV on both main targets and worsens at 147. Both the original and modified interactions retain the five reversed-field and five combined-field comparisons at two errors. The reductions share observations. The 12-orbital control moves further from the readings at all five settings.

At 57 eV the reversed and combined results are 0.233 ± 0.013 and 0.236 ± 0.021. The standard gives 0.229. On 34 orbitals the prediction moves from 0.25151 to 0.24009 and on 36 from 0.24548 to 0.23311. Counting every positive-energy channel through J = 112 and pooling at 55.4, 57 and 58.6 eV with incident weights 1, 2, 1 gives 0.23936 on 34. This is a sample consistent with a 3.2 eV width scale. The full width at half maximum alone does not determine the distribution.

## What survives a spread in incident energy

The [earlier fitted responses 37 and 38](hydrogen-approach.md#two-examples-with-the-same-angular-shape-across-energies) use separate spin gains and a peak placed at 54.4 eV after inspecting the data. Each retained 168 selected entries at six nominal energies. Trial 37 retains the full 25 original 100 eV readings and 38 loses one. Both miss the independent James scale. For example, trial 37 gives Q = 2.69612 and 2.78086 against James’s 2.130 ± 0.213. The 12-orbital and g-extended controls remain adverse. In the 18 peak checks the minimum probability left for other channels was +0.00806 and +0.00790 respectively. The [two earlier sharp poles](hydrogen-approach.md#how-an-apparent-resonance-fails-between-data-points) still require more probability than is available.

The 2,260 new beam sectors recompute the raw scattering waves through J = 112 and the Born completion away from the central energy. Comparing 224 and 320 projection points changes Q by less than 1.103 × 10⁻¹¹ a₀². Pool the count numerators and denominators separately, including the cone and polarization readouts. For a three-point beam at 54.4 eV with weights 1, 2, 1 the selected passes out of 64 are

| Offset on either side (meV) | 37 on 34 | 37 on 36 | 38 on 34 | 38 on 36 |
|---:|---:|---:|---:|---:|
| 10 | 64 | 64 | 64 | 64 |
| 25 | 63 | 63 | 63 | 63 |
| 50 | 59 | 59 | 58 | 59 |
| 100 | 58 | 56 | 58 | 57 |
| 200 | 57 | 52 | 57 | 53 |

The first losses are **20° and 120°**. At ±25 meV trial 37 gives h20 = 0.412848 on 34, just below 0.413. On 36 it gives 2s/2p at 120° of 1.759797 against 2.02 ± 0.26, with reference 1.96. In contrast the 140° ratio lies between 1.92116 and 2.10873 at every sampled energy on both targets for both trials. Every nonnegative mixture on these eleven energies keeps it inside 1.92–2.42 because the ratio is an average weighted by the positive 2p counts.

For an arbitrary distribution on these nodes write d for signed offset in meV and q(d) = P20(d) − 0.413 Q(d) on 34 orbitals. A necessary condition is mean q ≥ 0. The [exact check on the saved counts](../../rip_queue/approach_audit.py) verifies q(d) ≤ c + a d − b d² at every node, with equality at zero and ±200 and b positive. With mean d = 0 the RMS offset is at most √(c/b), **9.11 meV for 37 and 9.16 meV for 38**, rounded up. Putting c/(2 b × 200²) of the incident weight at each extreme and the remainder at zero attains the exact bound and passes 64/64 on each target. Allowing a free mean gives a standard deviation at most √(c/b + (a/2b)²), under 12.65 and 12.74 meV respectively.

These are discrete mathematical bounds. Williams reports adjustable [incident resolution](hydrogen-approach.md#beam-resolution-is-a-material-uncertainty) of 0.02–0.25 eV. That range specifies neither the actual distribution for each reading nor its standard deviation. Intermediate energies and an independent physical beam calibration remain open.

## The full search with 140° withheld

The [original queue protocol](hydrogen-backward-ladder.md) used five families of interactions in J = 0–2, two target selections, two energy laws, two coefficient limits and four training panels. All panels use the historical 100 eV and 50 eV controls. None used a 54.4 eV reading at 140° for fitting. Four original result files were empty and their scoring jobs failed. Repeating those four searches and their reductions with the same revision, inputs and seeds completed all 160 configurations. The [archive](hydrogen-withheld-audit.json) maps old IDs to replacements. Each group’s input hashes, receipts, scrambles, training scores and winner were checked.

The 768 searches evaluated **10,211,033,088 proposals** before local refinement. Of the 10,048 stored finalists, zero met the original requirement that every training reading be within its accepted interval. The smallest achieved maximum residuals were 4.257 widths for yields, 2.707 for polarization, 4.410 for the joint panel and 1.315 for other energies only. The cutoff is 1. These are finite search results. The proposals share models and inputs, so their count gives no probability for a physical theory.

Two retrospective comparisons help diagnose the problem. Both inspect the previously held results to select examples, so neither earns a prediction pass.

1. Restrict each training panel to observations passed by their calibrated references. This keeps 1,269 finalists, all from polarization. Of these, 44 retain the backward ratio on both main representations, and 17 retain all four reference-passing 140° entries of the original 69-row panel. Five of those 17, using four distinct strength vectors, also retain all five backward entries and 28/28 at 50 eV on all four larger targets, plus 25/25 at 100 eV on both main targets. The five miss the 10° and 100° sums low on every larger target. Even their highest 100° sum is 0.004664 against a lower edge of 0.00542 and a reference of 0.00553. The 12-orbital control loses the 140° ratio. All five also lose priority readings at 16.5 eV.
2. Start again with all 10,048 finalists, irrespective of panel. Keep all 28 counts at 50 eV on four targets and all 25 at 100 eV on the main two. This leaves 6,943. Require both 2s reductions, the 2p yield and the ratio at 140° on all four. This leaves **77** parameter and energy-law combinations with 58 distinct strength vectors. Of these, 72 also pass the backward sum, whose reference 0.002387 falls below 0.00262. The normalized 2p profile is an additional panel outside this selection. Several entries use the same counts.

Across all 308 evaluations of those 77 combinations on 34, 36, angular and radial targets, the highest score is 25/38 reference-passing Williams readings. Every 10° sum is below 6.876 against a lower edge of 7.35 and a reference of 7.408. Every 30° 2p prediction is below 0.112675 against a lower edge of 0.136 and a reference of 0.139. At 100° the 2s/2p ratio falls below 1.54 in 292 evaluations and exceeds 2.02 in 16. The reference gives 1.73. These are repeated calculations of the same observations.

A simple shape comparison removes any angle-independent multiplicative gain for each orbital. Write Rθ = 2s/2p. The printed intervals allow

    1.04 / 0.296 ≤ R70 / R30 ≤ 1.26 / 0.182.

The lower bound is 3.51351. Kingston gives 1.22 / 0.223 = 5.471. The 308 selected calculations give **2.086–3.365**. The 70° input is the orbital ratio, separate from the magnetic population misprint. A change in the overall light calibration cannot repair this angular dependence. This statement concerns the selected calculations. The separate quadratic bounds above apply to continuous ranges of amplitudes.

## Next physics test

Keep 37 as a target for what a successful detector pattern could look like. The next physical calculation should vary the radial range and spin dependence of one reciprocal interaction across several angular sectors including J ≥ 4. Use the same rule for incoming and outgoing amplitudes. Keep explicit accounts for elastic scattering, higher excitations and ionization in each spin and J. The [previous supply limit](hydrogen-radial.md) already constrains a pure exchange between the two visible states. The present results add where the light must go.

Fit strengths only to the 25 historical 100 eV counts, then freeze them. Check the forward normalized yield, the 30°–70° ratio change and both 100° reductions before inspecting 140°. Require the 50 eV controls, other energies, both absolute scales and Fletcher’s spin readings to be reported together, including losses. Test a family of beam distributions on the same rules. An actual measured profile would distinguish a failure of a sharply energy-dependent law from a failure of the assumed preparation. These data have already influenced the model choices. A genuinely new test needs independent readings.

## Reproduction

Use the [numerical environment and sector collection instructions](hydrogen-approach.md#reproduction-and-live-work). The combined sector directories are under `build/brain-compute/approach-b544bcd/final`. For the queue study the report lists the IDs and SHA-256 digests of the evidence files in `build/brain-compute/results`, including the scoring jobs. An authorized client can retrieve missing evidence with `python3 -m rip_queue.client fetch RUN_ID`. The two JSON reports alone suffice for the regression tests below, including independent verification of the three bounds.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=build/brain-compute/approach-b544bcd/final
py=build/hydrogen-collision-response/env/bin/python
"$py" -Bm unittest rip_queue.test_approach_audit rip_queue.test_return_bounds
"$py" -Bm rip_queue.approach_replay "$dir/live" "$dir/interior.json"
"$py" -Bm rip_queue.approach_score "$dir/live" "$dir/../transfer-guard.json" "$dir/inverse.json"
"$py" -Bm rip_queue.approach_beam "$dir/beam" "$dir/beam.json"
"$py" -Bm rip_queue.approach_audit "$dir" "$dir/grid-replay.json"
"$py" -Bm rip_queue.withheld_audit repo/continuity/hydrogen-withheld-audit.json "$dir/held-replay.json"
```

[Finite-beam and interior replay](../../rip_queue/approach_audit.py) · [Queue replay](../../rip_queue/withheld_audit.py) · [Regression tests](../../rip_queue/test_approach_audit.py)

All 40 focused numerical tests and 956 simulator tests passed. The D1/D2 beam file hashes match the collected inputs. Their signed scores differ from local replay by less than 7.6 × 10⁻¹³ acceptance widths. A repeat of the full queue analysis reproduced the selected jobs, classifications and counts. Floating-point differences were below 1.14 × 10⁻¹¹ in the scores and 2.9 × 10⁻¹⁴ in the pooled predictions.

The ideal and stage-survival checks retain the known measurement failures. Both parity registers still have 55 open priority targets across 260 cases, with 164 cases passed by the calibrated reference. No active physical law or acceptance interval changed.
