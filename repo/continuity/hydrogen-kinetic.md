# Does each returning hydrogen wave travel according to its own energy?

**14 December 2026.** A complete exchange between two paths gives a stable backward signal in a useful example. The forward signal remains too small. The detector sees only the sum of the two propagation phases in this example. Assigning the same effective wave number to both paths produces the same predictions. This comparison therefore cannot establish a separate physical speed on each path.

A different, fitted mixture reaches the forward and backward bands together and keeps all 11 priority counts at 54 eV. It fails other angles, the integrated light and a separate spin-width control. No single law or fixed mixture tested here reaches parity. The original measurements, reference calibrations and previous failures stay in the suite.

[Signed beam and target replays](hydrogen-kinetic-transfer.json) · [Trial counts, mixture weights and excluding inequalities](hydrogen-kinetic.json) · [Phase controls](hydrogen-kinetic-swap.json) · [Integrated light](hydrogen-kinetic-light.json) · [Forward limits](hydrogen-kinetic-contrast.json) · [Measurements and reference errors](hydrogen-approach-grid.json) · [Previous two paths](hydrogen-dual.md)

## A stable backward signal

At 54.4 eV a scattered electron can leave hydrogen in 2s or 2p. Call those angular yields S and P in a₀²/sr, the angle-integrated 2p yield Q in a₀², and the directional fraction h = P/Q in sr⁻¹. The two large orbital bases describe the same experiment. Agreement on both tests sensitivity to the target calculation. The 12-orbital control is a separate, smaller approximation.

**Example 34461** reaches the 140° 2s and 2p yields and their ratio on both main bases. All three remain within their original bands in the sensitivity checks at ±10, ±25 and ±50 meV. The normalized 140° light still misses on 34 orbitals, and on 12 orbitals the nominal ratio is 2.606. This is partial recovery of the backward signal. It does not settle the 140° discrepancy.

| Reading at 54.4 eV | Measured | Calibrated reference | 34461 on 34 / 36 | 25-component example on 34 / 36 |
|---|---:|---:|---:|---:|
| h at 20° | 0.421 ± 0.008 | 0.414 | 0.31387 / 0.32031 | 0.41375 / 0.41969 |
| S at 20°, method 2 | 0.116 ± 0.017 | 0.100 | 0.11570 / 0.11859 | 0.13281 / 0.13251 |
| h at 70° | 0.00229 ± 0.00030 | 0.00241 | 0.002886 / 0.002809 | 0.002533 / 0.002518 |
| S + P at 100° | 0.00601 ± 0.00059 | 0.00553 | 0.004543 / 0.004676 | 0.006335 / 0.006496 |
| S/P at 100° | 1.78 ± 0.24 | 1.73 | 1.970 / 1.688 | 1.628 / 1.542 |
| S at 140°, first reduction | 0.00218 ± 0.00087 | 0.00143 | 0.002562 / 0.002576 | 0.002719 / 0.003045 |
| S at 140°, second reduction | 0.00224 ± 0.00087 | 0.00143 | 0.002562 / 0.002576 | 0.002719 / 0.003045 |
| P at 140° | 0.00103 ± 0.00028 | 0.000957 | 0.001216 / 0.001128 | 0.001351 / 0.001393 |
| S/P at 140° | 2.17 ± 0.25 | 2.10 | 2.106 / 2.284 | 2.013 / 2.186 |
| h at 140° | 0.000429 ± 0.000082 | 0.000459 | 0.000535 / 0.000480 | 0.000583 / 0.000582 |
| Q, Williams | 2.79 ± 0.24 | 2.8526 | 2.2754 / 2.3495 | 2.3152 / 2.3926 |

The 34461 h20 errors are −13.39 and −12.59 accepted widths, against −0.875 for the calibrated reference. At 140° the ratio errors are −0.257 and +0.456, against −0.280 for the reference. The 25-component example gives −0.907 and −0.163 at h20 and −0.629 and +0.062 at S140/P140. The other absolute light scale, James 2.130 ± 0.213, gives +0.683 and +1.030 for 34461, +0.870 and +1.233 for the mixture. Keep the two absolute scales distinct.

## The proposed physical change

Start with [Hajduch's spatially distributed process](../../foundations/five_dimensional_model/hajduch_in_plain_words.md) and the [two-path junction](hydrogen-dual.md#what-is-stored-and-how-it-can-move). A region holds two amplitudes at a given incident energy, total angular momentum J and spin. Each may leave promptly or travel along a finite path, exchange with its neighbor and return. A coherent detector adds amplitudes before squaring within an outgoing channel. For independent collisions it adds intensities and the appropriate count denominators before division. Spin probabilities remain 1/4 singlet and 3/4 triplet. All open exits and the original partial waves through J = 112 stay in the calculation. Only J = 1–16 acquire the new interaction.

The new [propagation rule](../../rip_queue/kinetic_paths.py) assigns a kinetic energy K in atomic units to each path. For a fixed internal excitation Δ, set K = E − Δ. Thus K + Δ = E on either leg. A change of Δ at the junction is a reciprocal transfer between the carrier and the internal excitation. This is a fixed-total-energy model. The same junction accepts either direction and the outgoing column retains unit probability. There is no microscopic calculation here of how a finite region stores the excitation, its spatial density, or how the junction is built. The rules inherit the original target solution, spin, complex amplitudes and light readout.

For path length L the one-way propagation factor is exp(i L p), with

    p(K) = √[K(2 + K/c²)]
    v(K) = p(K)/(1 + K/c²)
    d(L p)/dE = L/v(K)      for fixed Δ and K > 0.

The derivative follows by differentiating p². For finite K, c²(1 + K/c²)² − p² = c², so v < c. The code uses c = 137.035999206 and one Hartree = 27.211386245981 eV. This is an assumed dispersion law inside the junction, coupled to the same archived external wave calculation. Its phase is continuous at the threshold where v tends to zero and the group delay diverges. No division by v occurs in the solver. Closed exits are excluded from the propagating packet. Every incident energy tested is above both fixed excitation thresholds. A time-domain continuation through opening or closing a path remains to be derived.

For the first six prescriptions use fixed excitation labels 1, 2, 3 with Δ = 0, 3/8, 4/9 Hartree. These are imposed internal thresholds. They do not force the outgoing wave to consist of just that orbital. The last two prescriptions use the actual orbital energies ε from the target. For each normalized port vector V from the [previous orthogonalization](../../rip_queue/dual_line.py), assign weights |Vⱼ|² to all open exit labels j. Compute Kⱼ = E − (εⱼ − ε₀). Use either p of the mean K or the mean p(Kⱼ). The latter is a phase average, distinct from averaging complex amplitudes after flight. Both are approximations that collapse many outgoing channels onto one number per path, J and spin. An inactive port has no direct coupling and is assigned the ground phase internally. The weights change with E. The fixed-Δ derivative alone cannot certify the group delay or causality of this whole energy-dependent scattering calculation.

The geometry, prompt amplitudes, spin choices and symmetric junction are those of the previous study. Keep the 900 ordered pairs, two length conventions R and πR, two reflection signs, six mixing angles and three spin selections. Replace the old eight speed choices with the eight prescriptions below. The ID is 576 × pair index + law index, both zero-based. The law loops over length, energy prescription, sign, mixing angle and spin, in that order. The same ID in a previous study can represent different physics.

## Calibration and search

Fit one nonnegative strength for each rule using only the 25 original 100 eV excitation readings on 34 orbitals. Use zero and the same 96 log-spaced strengths from 2⁻¹⁶ to 2⁸, then twelve refinements around the best grid point. Keep the [signed asymmetric score and original widths](hydrogen-dual.md#calibration-angular-transfer-and-loss-of-phase). The subsequent selection of interesting geometries and any mixture weights used the comparison data. All such examples are retrospective.

Each coupled row represents 54,000 choices. Count forward or backward agreement only on both main targets together. The final column is the highest lower 54.4 eV pass count across the two targets while keeping all 25 training and 28 reserved 50 eV results on each. There are 64 priority readings among 106, selected by the calibrated references.

| Path energies or projection | h20 | S140/P140 | Both | Best with controls |
|---|---:|---:|---:|---:|
| 1 and 1 | 66 | 482 | 1 | 46 |
| 2 and 2 | 3 | 247 | 0 | 46 |
| 1 then 2 | 9 | 227 | 0 | 46 |
| 2 then 1 | 3 | 214 | 0 | 45 |
| 2 then 3 | 1 | 251 | 0 | 46 |
| 3 then 2 | 9 | 271 | 0 | 47 |
| Mean kinetic energy | 0 | 117 | 0 | 45 |
| Mean momentum | 0 | 91 | 0 | 44 |

Of the 432,000 coupled choices, 376,348 retain both sets of controls. Only **341301**, the equal ground-energy control, reaches both headline angles. It loses the previously passing 20° 2s count and the 100° sum, keeps only 36/64 and 35/64, and loses h20 already at ±10 meV. The 86,400 independently calibrated disconnected choices give 26 forward and 441 backward successes and zero joint hits. Switching exchange off at the coupled strengths gives one different hit, 69548. Erasing phase after each passage gives no forward hits.

Choosing solely by the training score gives 5522 for coupled paths with RMS 0.63122 and 77384 for disconnected paths with RMS 0.63035. They keep respectively 21/28 and 21/28, and 22/28 and 23/28 at 50 eV. The 25 training readings alone do not pick the useful example.

For each of the 518,400 discrete rules, [enclose every nonnegative strength](../../rip_queue/kinetic_paths.py) on each target using the [previous 15 conditions and interval allowances](hydrogen-dual.md#allowing-any-strength-for-one-collision-law), now keeping the separate phase matrix for every J and spin. The 14 angular rows are 15, 8, 66, 19, 22, 25, 48, 54, 65, 67, 5, 6, 34 and 40. The final contrast is P20/P70 in [159.459, 215.578] from the common h calibration. Neither 10°, 140° nor an absolute Q is needed. The 34-orbital calculation visited 19,030,852 intervals, the 36-orbital one 19,259,582. Both reached depth 19 with zero unresolved intervals. The smallest exclusion gaps after padding were 1.86 × 10⁻⁸ and 5.17 × 10⁻¹⁰. These are numerical enclosures with explicit allowances and no directed-rounding guarantee. They cover this family of single rules. They say nothing about every possible dispersive law or uncertain physical backgrounds.

## What the exchange actually determines

For 34461 the two radii are 1.5 and 3.5 a₀ with one-way lengths πR. The first direction is the equal-radius dipole and the other the perpendicular unequal-radius direction. Use internal excitations 3 then 2, both spins, positive sign, a complete swap at the far junction and strength 0.05165990376218434. Selection first preserves the 100 and 50 eV controls and the 20° 2s count across both main targets and the three search widths. Then maximize the smallest pass count, breaking ties by the largest absolute signed error. Here 47/64 survive at every tested width, compared with 38/64 and 41/64 for the bare calculation at the central energy. An independent-path example 160976 also reaches a minimum of 47 but fails spin controls. The best partial exchange in the separate-energy group has minimum 46.

Let D contain exp(iφ₁) and exp(iφ₂) on the diagonal. Complete exchange has zero diagonal entries in the far reflection matrix M. The round trip DMD then contains only the product exp[i(φ₁ + φ₂)]. The full multiple-return solution depends on the paths through this matrix. Set p̄ = (L₁p₁ + L₂p₂)/(L₁ + L₂). Assigning p̄ to both paths preserves the sum at each energy. This gives a common effective dispersion with the same predictions. It may still vary with energy.

The [swap control](../../rip_queue/kinetic_swap.py) changes the two phases at 54.4 eV from (8.309809, 19.817877) to (8.438306, 19.689380) radians. Over both targets and seven incident energies, every count changes by less than 3.5 × 10⁻¹³. The first draft of this control used the within-pair law index to retrieve the global fitted strength and accidentally replayed zero strength. The archived replay uses the full pair and law index, checks against the independently stored original counts and requires a detectable change on disconnection. The other searches and detector calculations used the correct strengths.

| Change at fixed strength, 54.4 eV | S140/P140 on 34 / 36 | h20 on 34 / 36 |
|---|---:|---:|
| Original or equalized phase sum | 2.106 / 2.284 | 0.31387 / 0.32031 |
| Disconnect the paths | 1.869 / 1.719 | 0.31214 / 0.31883 |
| Erase phase after every trip | 1.104 / 1.080 | 0.30915 / 0.31602 |
| Both ground energies | 0.607 / 0.778 | 0.41468 / 0.42090 |
| Both second-shell energies | 0.242 / 0.254 | 0.28061 / 0.28896 |
| Reverse the two excitation labels | 2.159 / 2.114 | 0.31189 / 0.31854 |
| Partial exchange at π/4 | 2.062 / 1.929 | 0.31191 / 0.31859 |
| Partial exchange at π/4 and equalized phase sum | 1.925 / 1.804 | 0.31168 / 0.31838 |

Partial reflection leaves a nonzero diagonal, so the two individual round trips matter. These fixed-strength substitutions test sensitivity only. They are separate from fitting a new strength to each choice at 100 eV.

## Can independent collisions have different paths?

Use [the trained responses](../../rip_queue/kinetic_score.py) with one probability distribution across all energies, detector angles, widths and targets. Of 518,400 calibrations 257,847 have zero coupling. Represent that identical response once, leaving 260,554 entries, including any other degeneracies. Include the zero response also when restricting the allowed family. The six separate-energy prescriptions include 2 through 7 in zero-based order. They can include disconnected paths. The two projections are the last two prescriptions.

For beam sensitivity, use the actual partial waves and packets at each offset. Combine counts at E−δ, E and E+δ in proportions 1, 2, 1, then divide the combined numerator by the combined denominator. Fit with δ = 0, 10 and 25 meV. Freeze the choices and use δ = 50 meV only as an additional check. These three-point distributions are deliberate stress tests. No measurement of this beam's distribution is inferred.

The [mixture search](../../rip_queue/kinetic_mixture.py) uses the [original count inequalities](hydrogen-dual.md#random-choices-of-encounter). For every ratio N/D and band [l,u], require both N−lD and uD−N nonnegative. Probabilities are common and nonnegative. The solver rescales each margin by its mean absolute size and returns feasible weights or a weighted sum of the original margins. A strictly negative maximum of that sum over every individual entry excludes every mixture of this finite library. Each such maximum is recomputed directly. Margins have arbitrary scaling and are not statistical significance scores.

**The 25-component example** is `split-combined` in the archive. It uses only the six separate-energy prescriptions, with about 78% of the weight on the two orderings of the second and third shells. Require the 15 middle-angle conditions above, h20 and S140/P140 at the three search widths on both atoms, plus 28 reserved 50 eV and 25 training counts on both. All 208 two-sided tests pass. They share inputs. At 54 eV, outside those fitting conditions, all 11 priority readings also pass on both main bases and on 12 orbitals. This is a useful transfer diagnostic after substantial exploration of these data.

| Beam and test | 34461 on 34 / 36 | 25 components on 34 / 36 |
|---|---:|---:|
| 16.5 eV, out of 30 | 27 / 25 | 19 / 17 |
| 30 eV, out of 12 | 11 / 9 | 12 / 11 |
| 50 eV, out of 28 | 28 / 28 | 28 / 28 |
| 54 eV, out of 11 | 9 / 9 | 11 / 11 |
| 54.4 eV, out of 64 | 47 / 47 | 47 / 46 |
| 54.4 eV third shell, out of 20 | 19 / 18 | 16 / 15 |
| ±10 meV, out of 64 | 47 / 47 | 47 / 43 |
| ±25 meV, out of 64 | 47 / 47 | 46 / 47 |
| ±50 meV, out of 64 | 47 / 47 | 39 / 38 |
| 100 eV training, out of 25 | 25 / 25 | 25 / 25 |

The mixture reaches 1.92268 and 1.92315 at 140° at ±25 meV, close to the lower limit 1.92. At ±50 meV it gives 1.76364 and 1.82651 while h20 stays at 0.41750 and 0.42339. The 20° 2s count also exceeds its upper limit and the 100° ratio drops below its lower limit. Even at nominal energy the absolute 140° 2p yield exceeds the upper limit on both targets. A separate mixture fitted to the same 17 conditions only at nominal energy falls to 20/64 and 23/64 at ±25 meV.

For 34461 all five Fletcher energies in both field reductions on all three targets stay within two errors. The 25-component mixture passes these nominal settings on 34 and 36 orbitals but misses 57 eV on 12 orbitals in both reductions and 147 eV in the reversed field. For the independent 3.2 eV width check on 34 orbitals, add the singlet and triplet count pairs at 55.4, 57 and 58.6 eV with weights 1, 2, 1 before forming the asymmetry. Example 34461 gives 0.24687, signed errors +1.067 and +0.518. The mixture gives 0.19024, signed errors −3.289 and −2.179.

### Adding integrated light

The [light calculation](../../rip_queue/kinetic_light.py) adds the Williams Q band to the 17 conditions. A 16-component mixture passes the 18 bands on both targets at nominal energy. It keeps only 43/64 and 44/64 overall. Requiring all three search widths excludes even the full library. A sum of 23 one-sided margins has maximum −0.005212. None of its terms uses the 50 or 100 eV control rows. This excludes simultaneous robustness to the three assumed distributions. It does not show that the actual incident beam has any specific width.

The converse check also matters. Fourteen components can keep Q, h20, S140/P140, S20 and the 100° sum and ratio through ±25 meV and preserve the 50 and 100 eV controls. That mixture keeps only 30/64 and 32/64 at nominal energy. The two projections alone fail even the smaller set without Q. The archived four-edge exclusion uses only the ±25 meV readings. None of the mixture exclusions covers arbitrary mixtures of untrained strengths.

## Where the light goes

**The normalized light pattern alone is attainable.** Seven calibrated components can fit all eight h readings from 20° through 120° together with the Williams integral on both targets at nominal energy. Twelve can fit the eight h readings and all nine S/P ratios there. But the angular distribution and the division between magnetic populations have to agree at the same time. Adding the 40° and 60° fractions and the raw 25° P1 polarization to the eight h readings excludes the entire trained library under a common distribution across targets. Only ten one-sided inequalities are needed, detailed below.

A quantitative test uses the [maximum possible h20](../../rip_queue/kinetic_contrast.py) subject to just a subset of the remaining bands. Write p and q for P20 and Q of an individual component. Let m be its vector of signed count margins at the chosen limits. For any nonnegative multipliers y, a mixture that satisfies those limits obeys

    h20 ≤ max over components of (p + m·y)/q.

This follows by summing p + m·y over the same event probabilities and dividing by the positive total q. The search chooses y and rechecks the maximum over all 260,554 entries. The [archive](hydrogen-kinetic-contrast.json) gives the coefficients, near-saturating weights and both complete angular count tables for each bound. In all cases the corresponding feasible ratio agrees with the upper limit to 10⁻⁸ and the lowest scaled margin is above −10⁻¹⁵. The calculation uses floating point. The limits are conditional on this discrete library and the original bands.

| Other requirements at nominal 54.4 eV | Maximum h20 | Required lower limit |
|---|---:|---:|
| 13 one-sided requirements on 34 alone | 0.40648143 | 0.413 |
| 16 on 36 alone | 0.40964628 | 0.413 |
| Nine shared requirements, maximizing h20 on 34 | 0.41156370 | 0.413 |

The single-target bounds each use upper limits on h at 40°, 60°, 70°, 80°, 90°, 100° and 120°, lower limits on the magnetic fractions at 40° and 60° and on P1 at 25°. On 34 they also use the upper S/P limits at 40° and 80° and lower limit at 90°. On 36 add upper S/P limits at 30°, 40° and 80° and lower limits at 70°, 90° and 120°. Thus disagreement survives on each target even when it may choose its own probabilities. No 140° reading or separate absolute integral limit enters these bounds.

For the shorter joint test, take h upper limits on 34 at 40°, 60° and 70° and on 36 at 80°, 90°, 100° and 120°. Also require the 34-orbital magnetic fraction at 60° to reach 0.860 and the 36-orbital P1 at 25° to reach −0.048. The reference gives 0.9473 and −0.04461. Removing any one of these nine one-sided restrictions raises the maximum h20 above 0.413. Removing just the 60° h ceiling raises it to 0.45124. Removing the 60° magnetic fraction gives 0.42758. Removing the 25° polarization gives 0.41731. These are isolated sensitivity checks. They do not authorize moving a measured limit or establish that any measurement is in error.

### Next physical question

Can a moving pattern retain the separate magnetic components of each outgoing channel during travel? The two projection prescriptions compress every exit of a mode to one phase. The measured 60° population and 25° polarization are particularly useful for testing whether that compression discards something important. A successor could propagate each open orbital and magnetic component with its own energy, then recombine by a reciprocal probability-conserving junction. Require the original calibration, the forward bounds above, the individual 140° yields, the 100° sum and the 57 eV width check together. Keep 34461 and the equalized phase as controls. This is a proposed test. The present results do not identify a unique cause of the mismatch.

## Numerical checks and reproduction

Brain ran pair indices equal to 0 modulo 15 under its existing four-core slice limit. D1 took residues 1–7 and D2 took 8–14. All 900 calibration files and 900 continuous-strength files were collected and their input hashes checked. The [direct audit](../../rip_queue/kinetic_audit.py) rebuilt the phases and solved the two internal amplitudes across 51 distinct selected components, 34 nominal beam/target combinations and twelve additional off-center combinations. On the central and two fitted widths its largest angular count difference from the fast calculation was 1.78 × 10⁻¹¹. The largest observed direct column norm defect was 3.48 × 10⁻¹³. The detector integral changed by at most 2.11 × 10⁻¹¹ between orders 224 and 320. The maximum projected probability defect in training and controls was 7.48 × 10⁻¹².

The [previous 147 eV ionization baseline mismatch](hydrogen-dual.md#detector-cross-checks) remains on 36 orbitals. Use the original table plus the packet change as the main sensitivity calculation and retain the replacement-packet result. The two asymmetries differ by less than 8.2 × 10⁻⁹ across the selected cases. The original 10⁻⁸ bare probability check is still exceeded. The detector discrepancy is distinct from this sensitivity check.

Start at the project root using the [archived packets, beam backgrounds and extension collection](hydrogen-dual.md#reproduction). The wide replay uses all J = 1–16 packets on both sides at 10, 25 and 50 meV for each main target. The snapshot contains 471 of the 524 extension packets, including every needed pair. Wider pairs are outside this run. Keep all intermediate files beneath build. The local job budget limits solver concurrency.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=build/hydrogen-collision-response/env/bin/python
dir=build/brain-compute/approach-b544bcd/final
extra=build/brain-compute/kinetic-1214/extra
out=build/brain-compute/kinetic-reproduction
mkdir -p "$out/nodes" "$extra"
for host in brain-d1 brain-d2; do
    rsync -aq --include='*.npz' --exclude='*' "$host:/var/lib/rip/pattern-4d14c8c/output/" "$extra/"
done
for mode in fit bounds; do
    "$py" -Bm rip_queue.kinetic_paths "$dir/live" "$extra" "$out/nodes" "$mode" 4 {0..14}
done
"$py" -Bm rip_queue.kinetic_score "$out/nodes" "$extra" "$out/counts" 4
panel="$out/hydrogen-kinetic.json"
"$py" -Bm rip_queue.kinetic_mixture "$out/nodes" "$out/counts" "$extra" "$panel"
for study in audit light contrast swap; do
    "$py" -Bm "rip_queue.kinetic_$study" "$out/nodes" "$out/counts" "$extra" "$panel" "$out/hydrogen-kinetic-$study.json"
done
"$py" -Bm unittest rip_queue.test_kinetic_{paths,score,mixture,audit,light,contrast,swap} rip_queue.test_dual_{line,scan,trials,bounds,audit,mixture,transfer} rip_queue.test_echo_{store,search,trials,bounds,pair,subset,contrast,audit} rip_queue.test_pattern_{exchange,sectors,sweep,bounds,spin,mixture,pool,transfer,refine,audit,followup} rip_queue.test_approach{,_laws,_beam,_audit}
python3 -S -m unittest simulator.test_job_budget simulator.test_distorted_return simulator.test_separated_pair simulator.test_pair_contact simulator.test_angular_exchange simulator.test_collision_phase_energy
python3 -m unittest discover -s simulator -t .
for group in ideal stage-survival; do
    python3 -S -m simulator check --preparation "$group" --table > "$out/check-$group.table"
    python3 -S -m simulator parity --preparation "$group" --json > "$out/parity-$group.json"
done
```

All 109 numerical tests, 40 targeted tests and 956 simulator tests passed. The audit output is archived here as `hydrogen-kinetic-transfer.json`. The two measurement tables and two parity reports match the previous study byte for byte. Their exit code 1 retains the existing scored discrepancies. No simulator law was promoted.
