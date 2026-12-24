# What the outgoing electron can explain

When an electron hits hydrogen, the displaced atomic electron can stay bound or escape. The tested rule gives the outgoing electron one more local encounter with the atom. The encounter takes place at one Bohr radius of separation. Each outgoing wave propagates in the spherical electrostatic field of its own exit orbital. Twenty-five excitation measurements at 100 eV fix a single strength. We then apply it unchanged to the two incoming spin arrangements, other incident energies and other target spaces. The incident collision already uses standard electron scattering physics. [Specified law and frozen protocol](protocol.md) · [Earlier free-wave test](../separated_pair/README.md)

The energy-dependent encounter compares the protected Williams and 50 eV readings and freezes an absolute cross-section forecast for the independent Michigan data. [Physical rule, controls and measurements](encounter-energy.md)

## A new measured spin comparison

Fletcher's detector counts hydrogen ions with the electron and atom spins prepared parallel or antiparallel. Parallel spins populate the triplet. Antiparallel spins give an equal mixture of singlet and triplet. If the total ionization cross sections in those channels are S and T, the measured contrast is (S − T)/(S + 3T). For each spin the primary finite rule sums π(2J + 1)|Sⱼ|²/kᵢ² over every open positive-energy target state through J = 112. The detector sums cross sections before taking the ratio. [Experimental source, Table V](https://digitalcommons.unl.edu/physicsgay/12/) · [Independent central-energy CCO comparison, Table II](https://doi.org/10.1103/PhysRevA.41.5916) · [Positive-state ionization calculation](https://doi.org/10.1103/PhysRevLett.70.746)

| Incident energy | Fletcher, reversed field | Hajduch, 34 orbitals | Published CCO | Hajduch minus measurement | CCO minus measurement |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 57 eV | 0.233 ± 0.013 | 0.24518 | 0.229 | +0.01218 | −0.004 |
| 77 eV | 0.184 ± 0.031 | 0.19318 | 0.188 | +0.00918 | +0.004 |
| 107 eV | 0.143 ± 0.011 | 0.14745 | 0.149 | +0.00445 | +0.006 |
| 147 eV | 0.118 ± 0.012 | 0.11493 | 0.118 | −0.00307 | 0.000 |
| 197 eV | 0.071 ± 0.014 | 0.08858 | 0.094 | +0.01758 | +0.023 |

Both predictions pass all five settings at two reported uncertainties. Both miss 197 eV at one. The 34-orbital incident collision before the extra encounter also passes all five, so this panel alone gives little leverage on the new exchange. At 57 eV, counting only target states below half the excess energy gives 0.20507, below the reversed-field two-error edge of 0.207. Keeping the full positive-energy count matters to that verdict. [Frozen source rows including the separate combined-field reduction](data/fletcher-spin.csv) · [57 eV spin flux and detector controls](data/ion-34-57.json)

Fletcher's combined-field reduction includes polarization and systematic uncertainties. For example, at 57 eV it is 0.236 ± 0.021. At 77 eV it is 0.185 with errors −0.023 and +0.024. The combined and reversed columns reuse events. The 107 eV reversed value carries the paper's unweighted-average footnote. The published central-energy calculation and the finite primary prediction both evaluate at the nominal energies. The 3.2 eV beam FWHM specifies neither the wings nor the complete energy distribution. [Source columns and footnotes](https://digitalcommons.unl.edu/physicsgay/12/)

All three independently specified target spaces cover the five reversed-field readings at two errors. The 12- and 34-orbital targets cover four at one error. The 36-orbital target covers all five. At 197 eV the predictions are 0.06862, 0.08858 and 0.08250 for 12, 34 and 36 orbitals. This comparison varies only the representation of the target atom and uses the same fitted strength. The registered primary prediction remains 0.08858. [Three target sizes and scores](replay.json) · [197 eV, 36-orbital calculation](data/ion-36-197.json)

The two half-maximum energy settings around 57 eV give 0.24858 at 55.4 eV and 0.23823 at 58.6 eV. A beam with relative incident weights 1, 2 and 1 at the three sampled energies gives 0.24431 after summing the spin yields. Any nonnegative mixture of these three settings lies between 0.23823 and 0.24858. Continuous beam profiles with unspecified wings require more input. [Lower-energy detector](data/ion-34-55.4.json) · [Upper-energy detector](data/ion-34-58.6.json)

The fitted strength is 0.54902537. Across its numerical minimizer interval of 0.54790893–0.55014098, the primary 57 eV prediction stays in [0.24468, 0.24568]. At 197 eV it stays in [0.08828, 0.08888], above the one-error upper endpoint of 0.085. The bound follows from projecting a unitary rotation onto the outgoing channels. For each spin, the norm of the derivative of the full outgoing amplitude bounds the change in the square root of the counted cross section. The interval quantifies the numerical precision of minimizing the specified 25-input objective. Experimental uncertainty in those inputs is a separate question. [Derivation in code](accuracy.py) · [Five numerical enclosures](data/accuracy.json)

## A surviving counterexample

At 54.4 eV and 100°, the primary rule predicts **0.00430798 Bohr²/sr** for summed 2s and 2p excitation. Williams measured **0.00601 ± 0.00059**, with a printed two-standard-deviation width. The published coupled-channel optical result is **0.00553**. Replacing the refined grid by the primary grid changes the calculated count by less than 2 × 10⁻¹¹. The earlier transferred strength gives 0.00431021. Even separate strengths for each spin anywhere in [−1, 1] give an upper enclosure of **0.00451953**, below the measured lower edge of **0.00542**. The calibrated 2s/2p split is 1.20188 against 1.78 ± 0.24, with Kingston's reference at 1.73. [Williams](https://doi.org/10.1088/0022-3700/14/7/014) · [Original widths and reference conventions](../angular_exchange/README.md) · [All-strength bounds](data/bounds.json)

The 70- and 80-channel calculations of Bray and Stelbovics independently tabulate the complex amplitudes for J = 0 through 4 at this energy. We replaced precisely those waves while holding the finite higher waves and Born subtraction fixed. On the primary target the 100° sums are 0.003950 and 0.003763. Allowing half the final printed unit for each real and imaginary component gives upper bounds of 0.004063 and 0.003872. The corresponding bounds on the orbital ratio are 1.217 and 1.299. Substituting these five published partial waves leaves both readings short. This is a numerical diagnostic involving mixed amplitudes. The independent physical comparison remains the published whole-detector result. [Table II](https://doi.org/10.1103/PhysRevA.46.6995) · [Transcription](data/bray1992-table2.csv) · [Cumulative, individual-wave and orbital substitutions on both targets](data/matrix-diagnostic.json)

The primary rule retains all 28 reserved 50 eV settings and all six older elastic-to-excited ratios. At 16.5 eV it recovers the real coherence at 100° and 120° under the original one-bar comparison. It loses other settings, including the 80° real coherence. Overall it recovers 14 of 21 inside one bar and 21 of 21 inside two. Wang gives 17 and 21 respectively. The 20° and 60° populations alone exclude independent spin strengths at the nominal bars. Widening the plotted edges for digitization leaves some candidate cells for that pair. The full set of Wang-passing readings still excludes every cell, even with those widened edges. [Williams, Figs. 6 and 7](https://www.publish.csiro.au/ph/pdf/p98023#page=10) · [Both strength calibrations and target-size controls](data/historical-scores.json)

### Where the 100° sum leaves the measured band

With the original 100 eV strength frozen, the finite detector gives the following 54.4 eV summed cross sections in Bohr²/sr. Each column includes the full Born amplitude and the indicated partial-wave corrections. Magnetic multiplicities and the two spin weights enter after summing amplitudes. Both complete sums reproduce the archived detector reading.

| Target | Through J = 4 | Through J = 16 | Through J = 32 | Through J = 112 |
| --- | ---: | ---: | ---: | ---: |
| 34 orbitals | 0.00625271 | 0.00442454 | 0.00430125 | 0.00430798 |
| 36 orbitals | 0.00652199 | 0.00457968 | 0.00446544 | 0.00447215 |

On both targets, adding J = 5–16 moves the calculation below Williams’s printed lower edge of 0.00542. The interference of this group with J = 0–4 contributes −0.00241678 and −0.00257386 Bohr²/sr respectively. On the primary target the diagonal intensities add to 0.00787453 and all interference terms add to −0.00356655. The apparatus measures the combined intensity. The relative complex amplitudes entering these two groups now give a specific place to compare independently calculated collision fields. Keep the 100 eV calibration and the higher waves when testing a change. [Spin-resolved amplitudes and cross terms](data/williams-bands.json) · [Queue recipe and cold-replay provenance](../../../../../repo/continuity/brain-compute.md)

### What the solver and phase tests exclude

The subsequent coupled 2s–2p exit also misses the 100° sum over its entire independent-spin strength square. On the primary target it gives 0.0972553 at 20° for the previously passing method-2 2s control. [Coupled law and controls](coupled-protocol.md) · [Both targets, refinements and measured panels](../../../../../repo/continuity/brain-parity-experiments.md)

The production solver switches to GMRES at J = 5. All 24 comparisons with a direct solve completed independently for both spin states. The largest difference in a complex amplitude was 2.07 × 10⁻¹⁰ on 34 orbitals and 1.12 × 10⁻¹¹ on 36 orbitals (rounded up). Both solvers used the same collision matrix. The 100 eV strength stayed fixed at 0.54902537054. For each of the twelve audited angular momenta, the detector can take either the archived pair of spin columns or the recomputed direct pair. We evaluated all 4,096 combinations per target with the other 101 sectors fixed. [Input hashes](../../../../../rip_queue/datasets/williams-solver-results.sha256) · [Coherent detector reduction](../../../../../rip_queue/williams_reduction.py)

| Target | Direct 100° sum (Bohr²/sr) | Direct minus archived sum | Largest absolute shift across all choices | Increase needed to reach the measured band |
| --- | ---: | ---: | ---: | ---: |
| 34 orbitals | 0.00430797872761 | +2.365 × 10⁻¹³ | 4.324 × 10⁻¹³ | 0.00111202 |
| 36 orbitals | 0.00447214941653 | +2.592 × 10⁻¹³ | 7.856 × 10⁻¹³ | 0.00094785 |

The direct 2s/2p ratios are 1.20188345 and 1.09989381. All sector choices leave both far below the measured lower edge of 1.54. The measured sensitivity covers these solver substitutions at the specified discretization. An independent construction of the collision matrix would test an additional source of error. [Full precision and run identities](data/williams-detector-audit.json)

Rotating the J = 5–16 correction by one common phase fits both 100° readings on the primary target only between −47.14° and −43.91°. Throughout that interval the predicted 20° 2s count (Williams method 2) falls to 0.06405–0.06504 Bohr²/sr. Williams measured 0.116 ± 0.017. The original prediction of 0.10129 and the optical reference of 0.100 both pass. On the second target every phase that fits 100° also loses this 20° reading. Each 55-entry angular panel contains 19 reference-passing rows individually incompatible with the phase selected at 100°, including the 70° and 80° sums. The measured rows share calibrations. [Phase inequalities](band_phase.py) · [20° witness on both targets](data/williams-detector-audit.json) · [Williams, Table 2](https://doi.org/10.1088/0022-3700/14/7/014)

A single calibrated momentum impulse at the Williams 100° setting has 32.70% of its atomic probability above the 34-orbital angular cutoff. Two 46-orbital incident calculations compare extending that cutoff with adding radial functions at the original cutoff. [Target response and detector tests](target-response.md)

## Numerical checks

The numerical radial solution reproduces the analytic square-well scattering matrix within 3.3 × 10⁻¹³ on three grids. Reading its phase at the outer boundary and from the volume integral agrees within 2 × 10⁻¹². The independent interior-wave check gives 4.1 × 10⁻⁹ on the primary mesh and less than 1.2 × 10⁻¹³ on either finer mesh. With zero field the sampled pair matrices reproduce the original free calculation within 3.5 × 10⁻¹⁸. The checks include both spin sectors and partial waves through J = 112. These numerical tolerances apply to the stated finite constructions. [Independent validation](data/wave-validation.json)

At the five primary energies, extending the finite angular sum from J = 96 to J = 112 changes the spin contrast by at most 0.0000134. The largest change when applying the 224-node angular Born completion is 0.000144. Its largest difference from the 144-node completion is 0.00000065. These are checks of the stated angular and detector choices. [Five-energy comparison](measurements.py) · [Largest finite angular change, 197 eV](data/ion-34-197.json) · [Largest Born correction, 77 eV](data/ion-34-77.json)

## Reproduction

Run from the project root. The study's collision environment contains SciPy and the sparse factorization libraries. Each calculation shares the local process budget. A sparse solve or a full numerical reduction takes one exclusive turn. The standard-library measurement and test commands use at most four concurrent active jobs across sessions.

```sh
study=quantum.electron_current.collision_light.response.distorted_return
py=build/hydrogen-collision-response/env/bin/python
work=build/hydrogen-distorted-return
python3 -S -m "$study.resume" 34 77 --list
python3 -S "$work/finish_controls.py"
"$py" -m "$study.ionization" 34 57 77 107 147 197
"$py" -m "$study.validation"
"$py" -m "$study.partial_waves"
"$py" -m "$study.accuracy"
"$py" -m "$study.recovery"
python3 -S -m unittest simulator.test_job_budget simulator.test_distorted_return simulator.test_separated_pair
python3 -S -m simulator check --case hydrogen-ionization-spin --json
```

The two missing 77 eV sectors peaked at 7.61 GiB resident on one solver thread. The container recorded zero OOM kills through final verification. [Local resource record](../../../../../build/hydrogen-distorted-return/completed-run.json)

The recovery retained 1,192 collision sectors. The serial restart supplied the other 729. The independent audit validated all 1,921 sectors in the 17 energy and target combinations and matched all 1,270 checksums in the outage inventory. The largest incident flux defect was 4.12 × 10⁻⁷. The 35 historical and 17 ionization eigensystems are fingerprinted in the current inventory. The compact archive contains the collision columns, measured detector outputs, source changes and verification records for use with this project. [Dated recovery history](recovery.md) · [Current inventory](../../../../../build/hydrogen-distorted-return/current-inventory.json) · [Verified checkpoints](../../../../../build/hydrogen-distorted-return/finished-checkpoints.tar.gz) · [Archive checksum](../../../../../build/hydrogen-distorted-return/finished-checkpoints.sha256)

All 930 unit tests passed, including the 123 in the focused run. Both preparations have 260 measured comparisons and reproduce all 258 preceding reports. The table and priority commands return status 1 for the recorded discrepancies. The older optical scales, molecular corrections, collision failures and calibration conventions are documented in the preceding study. [Full replay and unit-test counts](replay.json) · [Earlier studies and calibration](../separated_pair/README.md)

## Which part of the hydrogen law needs rethinking?

The incident calculation already solves a two-electron Coulomb problem with spin exchange and repeated scattering. The distorted-return model then applies an additional finite pair interaction to the outgoing excited waves. The later 7:1 encounter and the switches at selected total angular momenta are further, separately specified assumptions. The many successful detector checks establish where these choices matter. A local exchange law would have to say why any additional transfer occurs while the two electrons interact, how much is already included in the Coulomb calculation, and what physical quantity sets its strength. [Underlying collision](../../derivation.md#solving-the-collision) · [Added encounter and its assumptions](coupled-protocol.md) · [Angular-momentum diagnostics](../../../../../repo/continuity/suspension-experiments.md#which-partial-waves-produce-the-30-ev-discrepancy)

There is a test of the underlying collision before any added field or encounter. At 54.4 eV let R be the differential 2s yield divided by the differential 2p yield at the same electron scattering angle. Compare R at 90° with R at 30°. A common intensity factor cancels even if it depends on angle. An arbitrary constant relative scaling of the two orbital yields at this beam energy also cancels from R(90°)/R(30°). This particular pair was selected retrospectively. The executable reduction keeps all eleven original ratio readings and their signed residuals. [Williams’s electron–photon measurement](https://doi.org/10.1088/0022-3700/14/7/014) · [Printed ratios and Kingston predictions](../material_channels/data/williams1981_ratios.csv)

| Source | R at 30° | R at 90° | R(90°)/R(30°) |
| --- | ---: | ---: | ---: |
| Williams | 0.239 ± 0.057 | 1.60 ± 0.11 | 6.695, with endpoint envelope 5.034–9.396 |
| Kingston, printed in Williams | 0.223 | 1.59 | 7.130 |
| Unadjusted 34 orbitals | 0.26179 | 1.18109 | 4.512 |
| Unadjusted 36 orbitals | 0.27474 | 1.10978 | 4.039 |
| Unadjusted 46, radial | 0.26348 | 1.16844 | 4.435 |
| Unadjusted 46, angular | 0.26132 | 1.20709 | 4.619 |
| Hex base through J = 32 | 0.27085 | 1.12100 | 4.139 |
| Hex radial through J = 32 | 0.25910 | 1.09894 | 4.241 |
| Hex angular through J = 24 | 0.26878 | 1.21076 | 4.505 |
| Hex joint through J = 24 | 0.26309 | 1.20508 | 4.580 |

The envelope uses the rectangle of the two printed two-standard-deviation widths. Both denominators are positive. The covariance of the ratio measurements is unavailable, so the envelope carries no assigned joint confidence level. The four unadjusted targets all pass at 30° and underpredict 90°. The Hex comparisons reconstruct independent scattering amplitudes with the same bound-state and Born-tail conventions. On all four grids every tested cutoff from the set J = 16, 24 and 32 where available gives a shape below the lower endpoint. This is a finite-grid sensitivity test. Kingston’s calculation passes both individual ratios with its own normalization.

Williams’s later comparison identified increasing large-angle uncertainty and a possible spurious coincidence contribution beyond about 70°. Restricting the test to the reference-passing ratios through 70°, a common orbital scaling is feasible on the 34-orbital and angular-enlarged targets. The radial-enlarged bounds narrowly cross and the 36-orbital bounds are disjoint. The clean four-target exclusion uses the backward reading. An independent experiment by Frost and Weigold measured the shape using a common 10° normalization, which also cancels in a two-angle quotient. It remains a separate dataset. [Williams’s reappraisal, Fig. 3](https://www.publish.csiro.au/ph/pdf/p98023#page=7) · [Frost and Weigold](https://doi.org/10.1103/PhysRevLett.45.247)

**Next mechanism test.** Begin with one electron incident on ground-state hydrogen. Compare the unmodified collision with one candidate that evolves a correlated electron pair throughout their overlap. A candidate local state could carry energy occupation and relative phase, with the phase and the local coupling setting a signed exchange between neighbouring configurations. Equal debit and credit enforce conservation for the exchange. Rotational symmetry and electron interchange constrain how it enters the two-spin calculation. The outstanding physical assumptions are the local coupling, the range of the overlap, and what resource limits the simultaneous transfers. Obtain their scale from isolated hydrogen or another independent preparation before scoring the angular data. The reference calculation already includes coherent exchange. A Hajduch-specific addition needs an independently specified change to that dynamics and a detector consequence that distinguishes it. A common rescaling of the final yields is excluded under the assumptions above. A rate change acting during the collision can still alter relative phases and angular distributions. [Phase-sensitive local current and a measured example](../../../../energy_exchange/phase_current/README.md) · [Author’s physical proposal](../../../../../foundations/five_dimensional_model/five_dimensional_process_model.md)

Use the same evolved state to predict both orbital yields and the signed photon coherence, preserving the independent absolute measurements, the 16.5 eV phase readings and the previous 50–54.4 eV controls. Compare any gain with the conventional collision at matched resolution and check whether it survives the angular response of the apparatus. A genuinely new prediction requires an observation that was unavailable when the rule and its inputs were chosen.

Reproduce the shape comparison with `OPENBLAS_NUM_THREADS=1 build/hydrogen-collision-response/env/bin/python -m rip_queue.orbital_shape` once the published project sector files and Brain receipts are present. The two-run manifests and the two enlarged-target detector IDs are read by the reduction. [Reconstruction](../../../../../rip_queue/orbital_shape.py)
