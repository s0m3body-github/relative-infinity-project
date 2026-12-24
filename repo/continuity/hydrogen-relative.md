# Which channels can supply the missing hydrogen excitation?

**12 December 2026.** A collision can reproduce the selected 54.4 eV data while leaving the elastic wave unchanged. It can do so by redistributing probability between the two excited shells, higher states and ionization. The same change applied unchanged at 54 eV fails. A separate calculation limits a proposed local slowdown using the negative hydrogen ion.

[Signed observations, fits and bounds](hydrogen-relative.json) · [Earlier fixed-supply proof](hydrogen-radial.md) · [Two absolute scales](../../quantum/electron_current/collision_light/response/prompt_light/README.md#two-absolute-measurements-constrain-the-same-strength) · [Original local proposal](../../foundations/five_dimensional_model/hajduch_in_plain_words.md#what-a-place-must-remember)

## An angular constraint independent of a common gain

A beam electron can leave hydrogen in its 2p state. Write p(θ) for the corresponding differential cross section, Q for its integral and h = p/Q. [Williams Table 2](https://doi.org/10.1088/0022-3700/14/7/014) gives h(20°) = 0.421 ± 0.008 and h(60°) = 0.00381 ± 0.00035 per steradian at two printed standard deviations. Kingston gives 0.414 and 0.00389. Dividing the marginal intervals requires **99.28–123.99** for p(20°)/p(60°), rounded for display. Kingston gives 106.43. A shared gain cancels. An error that varies with angle could still matter.

The earlier 8,224 radial searches include 116 trials that pass all 316 original comparisons on two atoms when every held entry is restored. All 116 miss this ratio. Their ranges are 75.90–82.23 and 77.82–84.45. Another 166 pass the ratio on both but lose original entries. The original 54 priority readings did not include the nine normalized 2p measurements that Kingston passes. We add all nine and the Williams integral, bringing the 54.4 eV priority count to 64 per atom. The derived ratio has no additional weight. [Ratio transcription](../../quantum/electron_current/collision_light/response/material_channels/data/williams1981_ratios.csv) · [Count transcription](../../quantum/electron_current/collision_light/response/angular_exchange/data/williams1981_counts.csv)

The 60° differential 2p lower edge of 0.0098 implies p(20°) ≥ 0.97293269 Bohr²/sr and Q ≥ 2.355769 Bohr² using those h intervals. Even the latter exceeds the preferred James optical fit's upper allowance of 2.3430. This small conflict depends on the optical convention and printed rounding. Imposing Williams's separate Q ≥ 2.55 raises the 20° lower edge to 1.05315. We retain both scales in the record. These are simultaneous interval requirements. Several reductions share counts. There is no assumption of independent errors or joint statistical significance. Reference successes in this comparison use different conventional calculations.

## A finite inverse experiment

Use the earlier seeded Coulomb atoms and the same detector, including the fixed analytic Born completion, two 100° reductions and raw polarimeter. For each spin and J add complex corrections to the visible 2s and 2p outgoing S-matrix elements. Use identical corrections on the atoms included in a fit. The objective penalizes residuals outside 0.995 of each signed measurement width and adds 0.05 times the weighted correction vector as regularization. The squared length is the sum of |δS|² weighted by π(2J+1)/k² and the spin fractions 1/4 and 3/4. The retained trials need every specified width and every channel budget to pass. The search gives examples, with no global optimality claim. Even the integrated 2p count alone requires a squared change of at least (√2.55 − √Q_bare)² by the triangle inequality, about 0.00730 and 0.00368 Bohr² on 34 and 36 orbitals.

If the changed exits gain d in squared norm in one spin and J, the paying channels of total probability P are multiplied by √(1 − d/P). Negative d returns flux. The elastic amplitude in this account is the **full** S₀₀ = 1 + stored scattered amplitude. The first 3,200 trials use either the elastic column entry or the other unobserved flux inferred from unitarity. They vary target combinations, angular support, spin restrictions and whether Q is enforced. Of these 1,917 meet their respective, different training criteria. A common correction on 34, 36 and the g extension passes all 64 on each under the Williams convention. Its inferred pool becomes insufficient on 12 orbitals. This comparison alone cannot establish what pays.

A second 1,536 trials use the actual archived open channels on 34 and 36. They enforce Williams and hold elastic scattering fixed. Per spin and J the maximum permitted withdrawal is one of 1, 1/2, 1/4, 1/8, 1/16 or 1/32 of the chosen pool. The four search modes use both spins, only singlet, only triplet, or both with J = 0–2 held fixed. Maximum J is 8, 12, 16 or 24, with four starts. Higher waves remain present through J = 112. Selected paid columns were checked by constructing a symmetric unitary completion. For column (a,v) let b = ‖v‖ and choose a unitary U with first column v/b. Apply diag(1,U) on the left and its transpose on the right of the block [[a,b],[b,−a*]] extended by the identity. The completion is nonunique and imposes no local dynamics on the other incident columns. Replayed unitary defects are below 4 × 10⁻¹² and primary detector discrepancies below 2 × 10⁻¹⁰.

[Inverse search](../../rip_queue/excitation_inverse.py) · [Channel accounting](../../rip_queue/excitation_donors.py) · [Independent third-shell source and calibration](../../quantum/electron_current/collision_light/response/spectral_target/README.md)

## Measuring the cost of the excitation

All 397 qualifying two-atom fits were carried through the 17 angular and three integrated 3s, 3p and 3d readings from [Williams et al. (2006)](https://doi.org/10.1088/0953-4075/39/3/023). The nominal test uses two side-specific plotted statistical bars. The sensitivity column permits one shared calibration between 0.75 and 1.25 for both targets and all 20 observations, scaling the bars too.

| Channels paying | Pass 64 on both | Best repeated third-shell score | All at nominal scale | All with shared calibration |
|---|---:|---:|---:|---:|
| Third shell alone | 25 | 26/40 | 0 | 0 |
| All higher bound orbitals | 56 | 31/40 | 0 | 0 |
| All positive-energy channels | 139 | 39/40 | 0 | 139 |
| Higher bound and positive-energy channels together | 177 | 40/40 | 60 | 152 |

The 36-orbital bare 3d integral was already too high. Leaving it unchanged accounts for the ionization-only miss. A mixed payment can lower that count while protecting the other measured yields. The 60 nominal successes contain 57 distinct stored correction vectors. No conclusion that all other possible payments fail follows from the search. These are 84 selected entries on the same measurements repeated on two numerical atoms. Selection using the later experiment makes the resulting 84/84 retrospective.

## A spin test and the return to other beam energies

Freeze δS in the original spin and angular basis at the other energies. Recompute the available pool for each spin and J. Reject an overdrawn column before scoring. Compute the ionization asymmetry (S − T)/(S + 3T) from the singlet and triplet sums over **every** open positive-energy channel through J = 112. The [Fletcher data and error protocol](../../quantum/electron_current/collision_light/response/distorted_return/README.md) keep both field reductions at twice each reported uncertainty. These reductions share observations.

The smallest visible change in the 60 is triplet-only. It predicts 0.30736 on 34 orbitals at 57 eV, against 0.233 ± 0.013 reversed and 0.236 ± 0.021 combined. The reference gives 0.229. Every mixture of the sampled 55.4, 57 and 58.6 eV settings gives 0.29956–0.31247 for that correction. The 3.2 eV FWHM alone does not determine the distribution. No general exclusion for an arbitrary beam profile follows.

Fourteen trials, **13 distinct vectors**, pass both field reductions at all five nominal energies on both larger atoms. Nine also pass on 12 orbitals. Every one uses both spins. Eleven of the fourteen came from searches leaving J = 0–2 unchanged. All fourteen retain the 57 eV pass with 1:2:1 incident weights on the three samples on 34 orbitals, summing the spin yields before dividing. Their monochromatic 54.4 eV asymmetry forecasts span 0.24499–0.26142 over both targets with the angular completion. The 144- and 224-node values differ by less than 3 × 10⁻¹⁴. This is a numerical check. The Fletcher experiment is at different energies.

| Smallest visible change after including Fletcher | 34 | 36 |
|---|---:|---:|
| Integrated 2p in Bohr² | 2.60090 | 2.68435 |
| 20° / 60° differential 2p | 109.50 | 112.92 |
| 140° 2s / 2p, observed 1.92–2.42 | 1.9880 | 1.92125 |
| Net share of the pool through J = 12 | 10.89% | 11.29% |
| Maximum withdrawal in any participating block | 39.24% | 42.38% |
| 54 eV priority count | 9/11 | 9/11 |
| 50 eV priority count | 11/28 | 8/28 |
| 100 eV priority count | 15/23 | 15/23 |

This selected change has 120 real adjustable coordinates in J = 3–12. J = 3–9 supplies most of the gain and J = 12 returns probability. It keeps only 80/106 and 79/106 in the broader 54.4 eV panel, including large discrepancies in the printed 60° and 70° real coherences. It misses James by +2.21 and +2.60 of the stated 10% allowance. **None of the 60 transfers the full priority panel to both targets at 54, 50 or 100 eV.** At 16.5 eV all 60 overdraw a channel. Even at 54.4 eV none retains all 64 on the g extension or small atom. The 100 eV training data of the historical laws are unchanged. This inverse investigation uses 54.4 eV for selection and cannot earn independent predictive credit there.

[Transfer and selection](../../rip_queue/relative_transfer.py) · [Ion forecasts](../../rip_queue/relative_ionization.py) · [Fletcher replay](../../rip_queue/relative_fletcher.py)

## Can limited local processing slow relative motion enough?

Assume that a pair of neighbouring electron patterns has a common transfer capacity. The extra cost is associated with a changing separation. Common translation carries no extra cost. In atomic units, with a fixed proton, try the Hermitian kinetic form

    B_R = p_rel · f_R(u) p_rel
    p_rel = (p₁ − p₂)/2,   u = |r₁ − r₂|,   f_R = max(0,1 − u/R)²
    H = H_Coulomb + η B_R.

This implements a change of relative kinetic mobility. A negative η slows relative motion at fixed momentum. The taper, range, extension to bound pairs and relation between mobility and computational capacity are hypotheses. The extra term vanishes in a single-electron atom. The negative hydrogen ion H⁻ contains two electrons and tests that extension independently.

### Bound-state calculation

Use the [hydride threshold, fixed-proton energy bracket and spectral gap](../../quantum/electron_current/collision_light/response/distorted_return/pair-occupation.md). The measured threshold to F = 0 is 6082.99 ± 0.15 cm⁻¹. The corrected conventional result is 6083.06447 ± 0.00068 cm⁻¹. Allow twice each quoted uncertainty in the favorable direction. A downward energy shift may be at most (0.22689 + ε)/219474.63136 Hartree, an upward shift (0.37583 + ε)/219474.63136. This assumes any change in the recoil, radiation, finite-size and hyperfine corrections is within ε cm⁻¹. We report ε = 0, 1, 10 separately.

Use a singlet sum of symmetrized exp(−ar − bs − cu) with r,s the distances to the proton. Trial sizes are 16, 44, 72, 100, 128 and 142. A floating-point generalized eigenproblem proposes weights. Round to integers after multiplying by 10¹⁰. Recompute the quotient and B_R using 176-bit interval arithmetic. The triangle variables are r = x + y, s = x + z and u = y + z for x,y,z ≥ 0, with common volume factor proportional to rsu. Integrate the x polynomial to infinity and y + z up to R. Moments at equal y,z decay rates reduce to the beta integral. For unequal rates integrate along constant y + z by parts. The implementation checks the direction of every rounded bound. Direct numerical gradient quadrature supplies a separate check. D1 and D2 ran 120 size/radius pairs and four repeats.

The 142-term trial gives Eₜ ≈ −0.52775101101 Hartree and B₁ ≈ 0.00015589455 Hartree. Let e = Eₜ + 0.5277511, an upper bound on the trial energy excess over the Coulomb ground state. For η < 0 the variational principle requires |η| B_R[trial] ≤ e + allowed downward shift. At R = 1 the resulting bounds on |η| are 0.007203, 0.036430 and 0.299473 rounded up. These are necessary limits.

For η > 0 let A = H_Coulomb − E₀, g = 0.0277509 and C = 2 + 3/g. For any vector orthogonal to the Coulomb ground state, B_R ≤ T ≤ C A as quadratic forms. Indeed T is total kinetic energy and H_Coulomb ≥ T/2 − 2 by bounding each half-kinetic hydrogen Hamiltonian from below by −1 and dropping the positive repulsion. Use E₀ < −1/2 and the gap. A normalized loaded state meeting the upper shift allowance δ has ground amplitude at least √(1 − δ/g). The triangle inequality in the B_R seminorm gives a ground-state seminorm at least L = max(0, √B_R[trial] − √(Ce)). If A has expectation t in the loaded state its B_R seminorm is therefore at least max(0, √(1 − δ/g)L − √(Ct)). Minimizing the corresponding lower bound on t + ηB_R gives η(1 − δ/g)L²/(1 + ηC). An empty positive bound in the record is inconclusive.

### A continuous family of slowdowns

Test an **additive plane-wave first Born amplitude** of the new operator on the unmodified scattering background. Use ideal 1s and 2p orbitals, both exchange symmetries, the original speed factor and the atomic-unit amplitude normalization 1/(2π). The integral of f_R is 2πR³/15. On a product of an incident plane wave and 1s the kinetic form is that volume times (kᵢ² + 1)/4. On the final plane wave and any normalized superposition of 2p substates it is the volume times (k_f² + 1/4)/4. The orbitals have zero mean momentum by parity. Symmetrizing or antisymmetrizing increases each bound by at most a factor two. Cauchy–Schwarz then bounds the change in √p at any angle by

    |η| R³ √[(kᵢ² + 1)(k_f² + 1/4)] √(k_f/kᵢ) / 30.

Taking the supremum over normalized final superpositions bounds the whole magnetic vector. Combining the two incident spins with weights 1/4 and 3/4 preserves this bound.

Allow any nonnegative mixture of slowdowns with radii up to 8 Bohr and total weight below 1 to keep the kinetic form positive. At R < 0.25 use the bound for unit weight at 0.25. For the other intervals the trial B_R increases with R. The total weighted cost across **all** intervals is at most e plus the downward allowance, using the same trial throughout. Multiply this budget once by the largest ratio of the right-end scattering coefficient to the left-end lower bound on B_R. Add the short-range allowance. The resulting bounds on the amplitude change are 0.004332, 0.013518 and **0.096190** respectively. Even the most favorable of the four unmodified atoms needs **more than 0.1210** at 20° to meet the gain-independent constraint with the 60° count. Thus this entire family fails under the stated assumptions. The result does not cover a fully distorted solve, extended response beyond eight Bohr, both signs mixed together or an interaction whose bound and scattering continuations differ.

[Moment calculation and bounds](../../rip_queue/relative_motion.py) · [Trial inventory](../../rip_queue/relative_sweep.py) · [Assembly and replay](../../rip_queue/relative_receipt.py)

## Next discriminating calculation

Test the same microscopic coupling during approach and separation, retaining the relative phases through intermediate states. Resolve J = 3–12 and both spins first. Compare against conventional continuum refinement on identical discretizations. The fitted amplitudes supply targets for the calculation. Do not copy their fitted coefficients into a claimed independent prediction. Retain the five spin contrasts and third-shell counts, calibrate any remaining freedom on the original 25 inputs at 100 eV, and reserve 50, 54 and 54.4 eV together. The two optical conventions remain separate.

## Reproduction

Both machines retain the [base archive and environment](hydrogen-radial.md#reproduction-on-d1-and-d2) and the additional archive at `/var/lib/rip/relative-cafd293/relative-replay.tar.gz` with SHA-256 `f3806d049164464ed3170fbbb76b1ae10caec810b0320d4b6193f4a6bfcdf493`. These jobs ran as isolated transient services under `rip.slice` outside the pooled queue, with 20–25 workers per machine and 36 GiB per service. Unpack the base and then the additional archive into the same empty directory beneath build. From that root with the documented scientific environment run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Bm unittest rip_queue.test_excitation_inverse rip_queue.test_excitation_donors rip_queue.test_relative_motion rip_queue.test_relative_receipt
python -Bm rip_queue.relative_receipt
```

The receipt audits inventories, scores all 4,736 fitted inputs from their columns, checks all 397 third-shell replays and recomputes transfer for the 60 selected trials. For the original 8,224-trial shape audit run `PYTHONPATH=. python -B build/brain-compute/radial-2683de1/shape_audit.py`. The optional modules `excitation_donors prepare`, `third_debit`, `relative_ionization` and `relative_fletcher` under `rip_queue` rebuild the supplied prepared inputs from the larger original sector archives.

To repeat optimization use a fresh output directory and set shard to 0 or 1. The two runs use disjoint trial seeds in each search. Selected numerical minima may vary with the linear algebra library. Keep each third-shell log with its exact parent hash.

```sh
input=build/brain-compute/radial-2683de1/inputs.json
out=build/relative-new
mkdir -p "$out"
python -Bm rip_queue.excitation_inverse "$input" "$out/inverse-$shard.jsonl" "$shard" --workers 24 --repeats 4 --steps 180
python -Bm rip_queue.relative_sweep "$out/relative-$shard.jsonl" "$shard"
python -Bm rip_queue.excitation_donors "$input" "$out/donors-$shard.jsonl" "$shard" --workers 25 --repeats 4 --steps 240
python -Bm rip_queue.third_sweep "$out/donors-$shard.jsonl" "$out/third-$shard.jsonl"
```

Local checks passed 45 focused numerical tests, 123 hydrogen simulator tests and the 956-test simulator suite. The ideal and stage-survival measurement and parity reports were byte-identical to their pre-study versions, including 55 open priority targets in each register. Both remote copies passed all 16 new tests. Independent full replay of the saved records on each host gave identical classifications and a maximum absolute numerical difference below 4.8 × 10⁻¹⁴ from the local receipt. Floating-point replay files can differ in their last digits.
