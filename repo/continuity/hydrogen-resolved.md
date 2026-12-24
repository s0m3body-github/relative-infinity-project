# What changes if hydrogen keeps the outgoing channels separate?

**14 December 2026.** Keeping the orbital channels separate removes the old forward-light obstruction in a finite collision model. A fitted distribution of 22 kinds of encounters keeps the 20° and 140° light, the two 140° yields, their ratio, the 60° magnetic fraction, the 25° polarization and several other readings together on two hydrogen calculations through the ±50 meV check. It also keeps the independent elastic and spin controls. At 70° it gives too much 2p light and too small a 2s/2p ratio. **Hydrogen parity remains open.**

A different distribution fits all 64 priority readings on both calculations at the central energy and keeps the elastic and spin controls. It mixes the two phase prescriptions, uses the angular data in choosing the weights and loses the backward ratio already at ±10 meV. The measurements constrain what a successful physical law must do. They have not selected a microscopic law or established Hajduch’s underlying mechanism.

[Previous two paths](hydrogen-kinetic.md) · [Measurements, uncertainties and calibrated reference scores](hydrogen-approach-grid.json) · [Single rules and forward limits](hydrogen-resolved-panel.json) · [Joint fits and exclusions](hydrogen-resolved-joint.json) · [Spin and elastic fits](hydrogen-resolved-spin.json) · [Independent replay](hydrogen-resolved-verify.json) · [70° tests](hydrogen-resolved-middle.json) · [Phase changes](hydrogen-resolved-phase.json) · [Earlier controls and direct replay](hydrogen-resolved-audit.json)

## The physical proposal

In [Hajduch’s account](../../foundations/five_dimensional_model/hajduch_in_plain_words.md) a process occupies space. Neighboring regions exchange energy and a detector records a physical result. Here an encounter starts with an incoming electron and a ground-state hydrogen atom. An outgoing pattern can leave promptly or travel to a second region and return. A region holds one complex amplitude for each energetically open combination of the atom’s orbital and the departing electron’s orbital angular momentum ℓ at fixed total angular momentum J and spin. The far region can exchange kinetic and internal excitation energy while keeping their sum fixed.

The detector resolves angular populations, polarization, scattered electrons or ionization. The returning amplitudes interfere coherently within each outgoing state. The angular calculation preserves the two ℓ = J ± 1 components of a 2p exit until [projection onto the magnetic populations](../../rip_queue/return_bounds.py). The m = 0 and |m| = 1 amplitudes retain their relative phase and the two signs contribute equally to the population. Magnetic substates of a degenerate orbital have the same energy. We introduced no arbitrary m-dependent speeds. Independent encounters and the two initial spin populations contribute counts, with the original 1/4 and 3/4 weights where applicable. Form the ratios after summing the counts.

This is a fixed-energy response added to an archived scattering calculation. It inherits the orbitals, complex amplitudes, angular momentum algebra, spin populations, Born completion and detector. It assumes a dispersion, a coupling at the two ends and a distribution of events. It does not derive these from a common matter and gravity law. The local return is reciprocal in the stated basis. Only the ground-state incident column of the whole collision was tested. Reciprocity for the complete product of the original scattering matrix and this response remains unproved.

## Why the detector can now tell the phases apart

For [an open exit](../../rip_queue/resolved_paths.py) c with orbital energy εc in Hartree and incident energy E in Hartree, set

    Kc = E − (εc − εground)
    pc = √[Kc(2 + Kc/c₀²)]
    vc = pc/(1 + Kc/c₀²)
    φc = L pc.

Here c₀ = 137.035999206 in atomic units and one Hartree is 27.211386245981 eV. For fixed excitation the one-way derivative is L/vc and vc < c₀, as in the [earlier dispersion test](hydrogen-kinetic.md). Closed exits do not travel. The control replaces every pc in a J and spin sector by the mean weighted by the emitted channel powers. The control shares the same geometry and readout. The delay of the complete system also depends on the energy dependence of the ports and resonances.

Use the 320 [real launch shapes](../../rip_queue/echo_store.py) with six radii from 1.5 to 8 Bohr, individual or adjacent radial samples with either relative sign, four choices of electron position and five angular patterns. Let o be the archived outgoing response to that real port in a sector, W = Σ|oc|², and u = |o|/√W. For W ≤ 10⁻²⁰ leave the sector unchanged. Choose L = R or πR, where adjacent samples use the midpoint. The four far reflections are

* Isolated exits, with M = I.
* Exchange with M = I − 2uuᵀ.
* Angular exchange with the same reflection after multiplying each uc by (−1)^[(ℓ + Latom − J)/2].
* Phase matching with the positive u and the additional one-way port phase −arg oc.

The last phase is separate from the travel time. Choose sign σ = ±1. With D = diag exp(iφc), including any matching phase, the round trip is Z = σDMD. A complete swap between two paths could hide a redistribution of the phases at fixed sum. The diagonal and off-diagonal entries here can carry different sums of phases.

At the near end let g be W/8 on every exit or |oc|²/8 on each exit. For strength κ take R₀ = diag[1/(1 + κg)] and T = √(I − R₀²). Apply to both spins, singlet alone or triplet alone. For incoming column b, the internal outward amplitude l and recorded outgoing column b′ satisfy

    (I − R₀ Z) l = T b
    b′ = R₀ b − T Z l.

The near map on (b, Zl) has orthogonal blocks [R₀, −T] and [T, R₀]. As Z is unitary, subtracting the equal internal norms gives ‖b′‖² = ‖b‖². Symmetry follows from Z(I − R₀ Z)⁻¹ = (I − ZR₀)⁻¹Z. Zero coupling gives the original column. The fast solve uses the rank-one reflection and a = κg/(2 + κg) to avoid subtracting nearly equal prompt factors. The [direct calculation](../../rip_queue/resolved_audit.py) solves the dense internal system.

## Training and search

The index is 192 × shape number plus a zero-based law number. In order from slow to fast the choices are mean or separate momentum, sector or per-exit loading, R or πR, positive or negative reflection, the four far reflections above and the three spin options. J = 1–16 acquire the new interaction. All other sectors, the complete positive-energy accounting through J = 112 and the original high-wave completion remain. The two main 34- and 36-orbital calculations describe the same experiment. The 12-orbital approximation is an adverse control.

Each single rule fits just κ on the original first 25 excitation readings at 100 eV on 34 orbitals, using the same signed asymmetric widths, zero plus 96 logarithmic strengths from 2⁻¹⁶ to 2⁸ and twelve local refinements. The loss is the RMS in single published errors with the original two-error acceptance. This search does not certify a global minimum for every narrow resonance. The mixture weights were then fitted using the named comparison readings. The fits are retrospective. With 30,805 zero-strength fits the 61,440 entries contain 30,635 nonzero fits and a repeated bare control. The counts below are design counts, not independent samples.

| Phase prescription | Rules | h20 on both | S140/P140 on both | Both together | Both 140° S reductions, P and ratio through ±50 meV | Best smaller target score at center |
|---|---:|---:|---:|---:|---:|---:|
| Shared momentum | 30,720 | 0 | 26 | 0 | 12 | 45/64 |
| Separate momenta | 30,720 | 1 | 61 | 0 | 27 | 46/64 |

Here S and P are the directional 2s and 2p yields in a₀²/sr. Q is the angle-integrated 2p yield in a₀² and h = P/Q in sr⁻¹. Rule 22404 reaches h20 = 0.41475 / 0.41773 but has S140/P140 = 0.763 / 0.607. It keeps only 13 / 12 priority readings. The best controlled separate example 25465 keeps 45 / 46 through the three widths. The older two-path 34461 keeps 47 / 47. At the single-rule level this change gives no overall gain.

The [same subsets of angular bounds](hydrogen-kinetic-contrast.json) that previously limited h20 to 0.40648 / 0.40965 now give maxima 0.49101 / 0.48030 for mixtures of separate-momentum responses. The corresponding shared-momentum limits are 0.32436 / 0.33971. The required minimum is 0.413. These maxima impose only the indicated subset of other readings. The direct mixture tests below also enforce the upper limit on h20.

## Which successes survive the other instruments?

Fit a single probability vector across energies, detector rows, spin settings and targets for each question. For each reading with positive count denominator D, numerator N and accepted band [l,u], the two margins are N − lD and uD − N. A mixture is feasible if all its weighted margins are nonnegative. The [solver](../../rip_queue/dual_mixture.py) either returns checked weights or gives a nonnegative sum of margins whose maximum is negative on every included event. The archived edges, coefficients and maxima apply only to the calibrated library. Floating point checks use a 10⁻⁸ separation threshold after scaling. They do not prove anything for all strengths, other junctions or uncertain background waves.

The 54.4 eV panel has 64 of 106 readings inside the independently calibrated reference bands. Keep the 25 original 100 eV training counts, 13 priority elastic readings there, 28 reserved 50 eV readings and 11 priority 54 eV counts separately. Keep both Fletcher reductions at each of 57, 77, 107, 147 and 197 eV. The 3.2 eV width diagnostic uses the count pairs at 55.4, 57 and 58.6 eV on 34 orbitals, weights 1, 2, 1. The angular sensitivity tests also use weights 1, 2, 1 on the two displaced energies and center, with the center counted twice. They are hypothetical distributions. The two targets and reductions share observations.

* **27 separate-phase components** fit the full central panel, 100 eV training counts and 50 eV controls. All 13 protected elastic observations on each target fail. The reversed-field 107 eV errors are +6.21 / +4.42 reported errors. Replacing the separate momenta with the shared mean at these same strengths and weights leaves 34 / 31 central passes. Disconnecting exchange while preserving the flight and matching phases leaves 34 / 39. There is no separate-phase mixture that keeps the complete central panel with all the priority elastic observations even if no other controls are imposed.
* **29 components from both libraries** pass all 282 fitted conditions in the central comparison, including the elastic and spin controls. Three common-momentum components carry 3.008% of the weight. This is a useful diagnostic of model flexibility. No physical law for choosing between the two prescriptions was supplied. The reversed-field 107 eV error on 12 orbitals is +5.34. Adding the 54 eV counts or requiring the full angular panel at the center and ±10 meV already excludes the combined library, even before adding the elastic or spin checks.
* **22 separate-phase components** keep the 12 selected rows at the center and through ±50 meV with all 100, 50 and 54 eV controls specified above and both spin reductions on both main targets, including the 57 eV width check. Each of the 272 fitted conditions passes. All five spin settings also pass both reductions on 12 orbitals. This mixture is a useful target for deriving the exchange physics. It misses several middle angles and the third-shell readings. Its 57 eV width asymmetry is 0.25879, just inside the reversed-field allowance at +1.984 errors. The combined-field error is +1.085. The respective central reference errors at 57 eV are −0.308 and −0.333.

The 12 angular conditions are rows 96, 41, 42, 43, 68, 15, 8, 66, 54, 87, 105 and 104 of the original 54.4 eV table. No removal or reclassification of the other reference successes is implied. The following comparisons use the [independently rebuilt event counts](hydrogen-resolved-verify.json).

| Observation or control | 22 separate-phase components, 34 / 36 | 29 mixed components, 34 / 36 |
|---|---:|---:|
| 16.5 eV priority, out of 30 | 25 / 26 | 18 / 22 |
| 30 eV priority, out of 12 | 12 / 11 | 11 / 9 |
| 50 eV, out of 28 | 28 / 28 | 28 / 28 |
| 54 eV priority, out of 11 | 11 / 11 | 9 / 2 |
| 54.4 eV priority, out of 64 | 52 / 50 | 64 / 64 |
| ±10 meV, out of 64 | 50 / 51 | 52 / 54 |
| ±25 meV, out of 64 | 52 / 52 | 53 / 49 |
| ±50 meV, out of 64 | 51 / 48 | 44 / 46 |
| Third shell, out of 20 | 6 / 8 | 5 / 7 |
| 100 eV original training, out of 25 | 25 / 25 | 25 / 25 |
| 100 eV priority elastic, out of 13 | 13 / 13 | 13 / 13 |
| 12-orbital central score, out of 64 | 26 | 32 |

| Central reading | Accepted interval | Reference | 22 components, 34 / 36 | 29 components, 34 / 36 |
|---|---:|---:|---:|---:|
| h20 | 0.413–0.429 | 0.414 | 0.42640 / 0.41674 | 0.41775 / 0.41304 |
| S20, second reduction | 0.099–0.133 | 0.100 | 0.10767 / 0.10848 | 0.12893 / 0.12191 |
| 60° magnetic fraction | 0.860–0.984 | 0.9473 | 0.87184 / 0.87984 | 0.86003 / 0.86004 |
| 25° raw P1 | −0.048–0.100 | −0.04461 | −0.04524 / −0.03976 | −0.04799 / −0.04359 |
| h70 | 0.00199–0.00259 | 0.00241 | 0.003889 / 0.003334 | 0.002590 / 0.002432 |
| S70/P70 | 1.04–1.26 | 1.22 | 0.68636 / 0.56331 | 1.04006 / 1.04008 |
| S100 + P100 | 0.00542–0.00660 | 0.00553 | 0.006566 / 0.006221 | 0.006574 / 0.006379 |
| S100/P100 | 1.54–2.02 | 1.73 | 1.6354 / 1.5474 | 1.5980 / 1.5402 |
| S140, first reduction | 0.00131–0.00305 | 0.00143 | 0.002858 / 0.002627 | 0.002734 / 0.002778 |
| S140, second reduction | 0.00137–0.00311 | 0.00143 | 0.002858 / 0.002627 | 0.002734 / 0.002778 |
| P140 | 0.00075–0.00131 | 0.000957 | 0.001259 / 0.001221 | 0.001310 / 0.001310 |
| S140/P140 | 1.92–2.42 | 2.10 | 2.2692 / 2.1513 | 2.0878 / 2.1208 |
| h140 | 0.000347–0.000511 | 0.000459 | 0.000486 / 0.000472 | 0.000495 / 0.000499 |
| Q, Williams | 2.55–3.03 | 2.8526 | 2.5926 / 2.5856 | 2.6471 / 2.6271 |

For the 22 components the central S140/P140 errors are +0.397 / −0.075 accepted widths, against −0.280 for the reference. For h70 the corresponding errors are +5.330 / +3.480 against +0.400. For S70/P70 they are −4.215 / −5.334 against +0.636. Keep the separate James absolute scale of 2.130 ± 0.213. The 22 components give +2.172 / +2.139 and the 29 give +2.428 / +2.334 James errors. Neither explains both absolute scales. The full signed tables include both 100° detector reductions, the smaller target and the previously recorded failures.

## What breaks the agreement?

Across the four angular preparations the 22 components give S140/P140 from 2.0634 to 2.3926 and h20 from 0.41423 to 0.42754. For the 29 components the ±10 meV ratio falls to 1.8573 / 1.8757. The 29-component fit sits close to several band edges. Its largest absolute accepted-width residual among fitted conditions is 0.999925. Small changes in the underlying calculation can matter.

The [70° calculation](../../rip_queue/resolved_middle.py) adds S70/P70 and h70 to the 12 selected readings. Through ±25 meV, 23 separate-phase components fit these and the prior controls. At ±50 meV no fixed distribution passes all four preparations, even after allowing either phase prescription and dropping the other energies and spin. Keeping all controls, numerical bisection gives a minimum common factor on just the two 70° widths between 2.9550 and 2.9620 for separate phases and between 2.8183 and 2.8252 for the combined library. The original widths stay fixed in scoring. These factors describe the size of the model discrepancy.

The [phase test](../../rip_queue/resolved_phase.py) replays the 27-component fit twice. In the first replay only propagation momenta change and the rest of the collision stays at the central energy. In the second the actual backgrounds and ports vary, and only the indicated momenta are held at their central values. This artificial intervention distinguishes sources of sensitivity. It cannot itself be an energy-conserving replacement law. The entries below count passes from the second replay.

| Offset | Full response | Ground held | 2s and 2p held | Remaining exits held | All momenta held |
|---|---:|---:|---:|---:|---:|
| 10 meV | 55 / 55 | 55 / 55 | 56 / 57 | 54 / 54 | 64 / 59 |
| 25 meV | 44 / 46 | 46 / 45 | 49 / 52 | 44 / 45 | 62 / 60 |
| 50 meV | 39 / 51 | 52 / 54 | 42 / 53 | 40 / 43 | 61 / 59 |

The 50 meV ground-only intervention reduces RMS in accepted widths from 1.956 / 0.850 to 0.860 / 0.718. At 25 meV it is the second-shell intervention that reduces RMS from 1.314 / 1.639 to 0.853 / 0.759. The pattern involves relative phases among multiple channels. The next test should replace the ideal indefinitely repeated return with a finite distribution of travel lengths or a causal packet of finite duration. Any loss of coherence needs explicit accounting for the energy and probabilities carried away. Require the 70° pair alongside the 140° yields, spin and elastic controls before crediting that change.

### Frozen wider pair

The 54.3 and 54.5 eV packets became complete on both targets after the mixture choices above. With those choices fixed, the [±100 meV calculation](hydrogen-resolved-holdout.json) gives the following 1, 2, 1 count averages. This is a new numerical sensitivity test against the same measurements.

| Fixed event distribution | Priority passes, 34 / 36 | h20, 34 / 36 | S140/P140, 34 / 36 |
|---|---:|---:|---:|
| 22 separate-phase components | 38 / 44 | 0.42148 / 0.41454 | 1.066 / 1.215 |
| 29 mixed components | 36 / 48 | 0.40881 / 0.40676 | 0.578 / 1.334 |
| 23 components fitted through ±25 meV including the 70° pair | 37 / 47 | 0.41918 / 0.40878 | 0.551 / 1.437 |

All three give excessive P140 on both targets. The 22-component fit retains h20 and loses h140 on both. This separates the stable forward recovery from the more sensitive backward signal. The wider ±200 meV packets were incomplete at the 510/524 snapshot.

## Independent checks and reproduction

Brain ran shape residues 0 and 1 modulo 16 under its existing four-core limit. D1 took 2–8, D2 took 9–15. All 320 calibration files were collected, their input stamps checked, and the same files sent to Brain for 320 beam and 320 spin calculations. The first dense audit covers 145 component and control specifications. The second covers 41 unique components for the two spin-constrained mixtures. Both use the 34 nominal beam and target combinations plus the twelve off-center combinations through ±50 meV. The largest observed raw column norm defect was 3.53 × 10⁻¹². The maximum difference between the two detector integration orders 224 and 320 was 1.78 × 10⁻¹¹. The dense and fast angular count results differed by at most 5.22 × 10⁻¹¹ for those two replays and 1.40 × 10⁻¹⁰ in the wider component check. The independent elastic and spin differences for the two main mixtures were below 6.4 × 10⁻¹⁴. These are observed numerical differences, with no bound on model error.

Keep the [earlier 147 eV ionization discrepancy](hydrogen-dual.md#detector-cross-checks) on 36 orbitals. The bare table differs by 6.62426 × 10⁻⁸, above the 10⁻⁸ check. Use the original table plus the packet change for scoring and keep the replacement-packet sensitivity. The two main mixtures change by less than 7.8 × 10⁻⁹ in that asymmetry.

Use the [original inputs and off-center backgrounds](hydrogen-dual.md#reproduction) at the project root. The following commands replay the study locally with the shared process budget. The node digest covers the exact calibration and beam files. The wider calculation defaults to the archived decisions and checks the corresponding library digest. The commands below use the decisions reproduced in the same run because node files can differ across numerical libraries. The live collection and original outputs are under build/brain-compute/resolved-1214.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=build/hydrogen-collision-response/env/bin/python
dir=build/brain-compute/approach-b544bcd/final
extra=build/brain-compute/resolved-1214/extra
out=build/brain-compute/resolved-reproduction
mkdir -p "$out" "$extra"
for host in brain-d1 brain-d2; do
    rsync -aq --include='*.npz' --exclude='*' "$host:/var/lib/rip/pattern-4d14c8c/output/" "$extra/"
done
"$py" -Bm rip_queue.resolved_paths "$dir/live" "$extra" "$out/nodes" 4 {0..15}
for study in beam spin; do
    "$py" -Bm "rip_queue.resolved_$study" "$dir/live" "$extra" "$out/nodes" "$out/$study" 4
done
panel="$out/panel.json"
joint="$out/joint.json"
"$py" -Bm rip_queue.resolved_score "$out/nodes" "$out/beam" "$extra" "$panel"
"$py" -Bm rip_queue.resolved_transfer "$out/nodes" "$out/beam" "$extra" "$panel" "$joint"
"$py" -Bm rip_queue.resolved_audit "$out/nodes" "$out/beam" "$extra" "$panel" "$joint" "$out/audit.json"
"$py" -Bm rip_queue.resolved_phase "$out/nodes" "$out/beam" "$extra" "$joint" "$out/phase.json"
"$py" -Bm rip_queue.resolved_joint "$out/nodes" "$out/beam" "$extra" "$out/spin" "$joint" "$out/spin.json"
"$py" -Bm rip_queue.resolved_verify "$out/nodes" "$extra" "$out/audit.json" "$out/spin.json" "$out/verify.json"
"$py" -Bm rip_queue.resolved_middle "$out/nodes" "$out/beam" "$extra" "$out/spin" "$out/spin.json" "$out/middle.json"
"$py" -Bm rip_queue.resolved_holdout "$out/nodes" "$out/beam" "$extra" "$out/holdout.json" .1 --spin-path "$out/spin.json" --middle-path "$out/middle.json"
"$py" -Bm unittest rip_queue.test_resolved_{paths,score,transfer,phase,audit,spin,joint,verify,middle,receipts,holdout} rip_queue.test_kinetic_{paths,score,mixture,audit,light,contrast,swap} rip_queue.test_dual_{line,scan,trials,bounds,audit,mixture,transfer} rip_queue.test_echo_{store,search,trials,bounds,pair,subset,contrast,audit} rip_queue.test_pattern_{exchange,sectors,sweep,bounds,spin,mixture,pool,transfer,refine,audit,followup} rip_queue.test_approach{,_laws,_beam,_audit}
python3 -S -m unittest simulator.test_job_budget simulator.test_distorted_return simulator.test_separated_pair simulator.test_pair_contact simulator.test_angular_exchange simulator.test_collision_phase_energy
python3 -m unittest discover -s simulator -t .
for group in ideal stage-survival; do
    python3 -S -m simulator check --preparation "$group" --table > "$out/check-$group.table"
    python3 -S -m simulator parity --preparation "$group" --json > "$out/parity-$group.json"
done
```

All 130 numerical tests, 40 targeted hydrogen checks and 956 simulator tests passed. Both measurement tables and both parity reports match the earlier study byte for byte. Exit status 1 keeps the existing scored discrepancies. No simulator law was promoted.
