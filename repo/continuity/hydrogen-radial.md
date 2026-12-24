# Can one radial interaction predict hydrogen excitation?

**12 December 2026.** A reciprocal exchange between the outgoing 2s and 2p paths can fit all 158 selected angular and polarization readings on each of two numerical atoms at six energies. It fails the whole-beam prediction test. More decisively, the angle-integrated 2p measurement and the 20° 2s count together require more total excitation than these two paths can supply. This remains true for arbitrary rotations within each J and spin on the four tested targets. The project parity register is unchanged.

[Previous low-wave exclusion and detector protocol](hydrogen-backward-ladder.md#12-december-2026-a-forward-constraint-on-every-low-wave-repair) · [Data, signed reference residuals, unmodified waves and selected fits](hydrogen-radial.json) · [Screened field evidence](hydrogen-radial-screened.json) · [Coupled calculation](hydrogen-radial-coupled.json)

## A finite exchange at a given separation

In this trial a region contains the outgoing wave of a projectile and a hydrogen atom in either excited orbital. Their separation, projectile angular momentum and energy determine which radial regions can affect them. A local response can delay different components of the wave by different phases. When paths meet at the detector, their amplitudes add before the detector counts them. The 2s and 2p components can exchange probability. An electron counter measures their individual yields or sum. The light from 2p carries a separate record of the magnetic populations and their signed coherence.

The starting collision, channel speeds and angular basis come from the existing bare Coulomb calculation. The trial supplies a finite secondary interaction. Its local phases and the choice of coupled states are new hypotheses. No microscopic clock, loss of computational capacity or measured dwell time has been derived. Counting an existing electrostatic effect twice would be a physical error. We use its scale below as a test of possible extra responses.

In atomic units let k be the outgoing wave number for the particular exit and ℓ the projectile orbital angular momentum. For unit positive coefficient at radius R we used three alternatives.

| Radial rule | Phase contribution |
|---|---|
| Straight path in a ball | √max(0, 1 − ((ℓ + 1/2)/(kR))²) / k |
| Standing wave in a ball | (2k/R) ∫₀ᴿ r² jℓ(kr)² dr |
| Standing wave at a thin spherical layer | 2kR² jℓ(kR)² |

Here jℓ is the spherical Bessel function. The first is a semiclassical path estimate. The other two postulate a phase linear in the overlap with a free radial wave, even at large strengths. They do not solve the fully distorted scattering equation for a strong additional potential. We exponentiate the sum of phases. Each coefficient is shared across target sizes, beam energies, J and angles. The two spins and the exit branches can have distinct coefficients. The longest primary basis has 16 radii from 1 to 16 Bohr. There are also four-radius and eight-radius controls.

For each total J and spin, use the order (2s, 2p with ℓ = J+1, 2p with ℓ = J−1). Write a = √((J+1)/(2J+1)), b = √(J/(2J+1)). The model mixes 2s with the combination −a p₊ + b p₋ by angle β. The orthogonal combination b p₊ + a p₋ is unchanged by the basis rotation. At J = 0 omit the absent branch. With real orthogonal basis W the exit transformation is

```
U = W diag(exp(iφ)) Wᵀ
```

A mode samples each underlying radial kernel with weight W² for that component. We tried β = π/4, π/8 and −π/8. The unmixed calculation applies the phases in the original basis. Completing the transformation on the full collision matrix as U S Uᵀ with identity on all other states preserves flux and reciprocity whenever the input has them. Elastic and ionization columns for ground-state incidence are unchanged. The incident waves and Born subtraction through J = 112 are retained. The secondary interaction initially acts through J = 56, or J = 80 in the longer-range test.

[Radial kernels](../../rip_queue/radial_phase.py) · [Coupled channels](../../rip_queue/radial_mixing.py) · [Range controls](../../rip_queue/radial_extension.py) · [Truncation and angle tests](../../rip_queue/radial_reduction.py)

## What the fit buys

The calibration includes each reading whose archived standard reference passes on the original protocol. We kept both 100° detector reductions, all 21 signed phase measurements at 16.5 eV, the 28 readings at 50 eV, the two distinct 54 and 54.4 eV experiments and all 25 helium-normalized excitation readings at 100 eV in the scores. At 54.4 eV the 38 Williams and 16 raw polarimeter priority entries use the original printed Williams widths and two quoted polarimeter errors. The transfer from hydrogen to the deuterium polarimeter assumes fixed nuclei. At 100 eV, 13 of 23 priority entries are elastic controls unaffected by the new rule. The 100 eV calibration used by earlier studies stays frozen in those studies. This exploratory multienergy fit starts from the bare waves and uses the priority subset at 100 eV.

The 34- and 36-orbital targets each pass 132/158 before modification. The first search over uncoupled phases found zero successes in 432 joint fits. The best missed by 0.071 widths beyond the accepted edge. Allowing coupled exits yielded **42/432** joint fits, all with 96 coefficients. The selected one then passed 142/147 on the g extension, with two losses at 30 eV and three at 54.4 eV. Among the 42 the best result after viewing that control was 145/147. Extending the uncoupled basis to 24 Bohr also yielded 31/96 joint successes using 120 or 144 coefficients. These searches leave more than one explanation available.

The subsequent truncation experiment fixed the selected coupled thin-layer law with β = −π/8 and refitted from six through sixteen radii in steps of two. Three 14-radius trials and seven 16-radius trials met every training band. The 14-radius example uses **84 coefficients**. This is the smallest successful size in the tested grid. No minimality is proved.

| Energy and panel | Priority per target | 34 bare | 36 bare | 34 and 36 each after fitting | g extension after transfer | 12 control after transfer |
|---|---:|---:|---:|---:|---:|---:|
| 16.5 eV | 30 | 27 | 26 | 30 | 30 | 24 |
| 30 eV | 12 | 12 | 11 | 12 | 11 | unavailable |
| 50 eV | 28 | 28 | 28 | 28 | 28 | 23 |
| 54 eV | 11 | 8 | 9 | 11 | unavailable | 11 |
| 54.4 eV including raw polarimeter | 54 | 34 | 35 | 54 | 50 | 48 |
| 100 eV | 23 | 23 | 23 | 23 | 23 | 23 |

With the g extension subsequently included in the calibration, a separate 84-coefficient fit passes **463/463** comparisons. It retains 127/146 on the smaller 12-orbital control. Each larger target still passes only 52/69 Williams entries and 17/27 raw polarimeter entries overall. The repeated target calculations use the same underlying measurements. Some printed quantities also share counts. There are 158 distinct priority entries and 145 respond to the interaction.

| At 54.4 eV | 10° total | 100° total | 140° 2s | 140° 2p | 140° 2s/2p |
|---|---:|---:|---:|---:|---:|
| Measured intervals | 7.35–8.49 | 0.00542–0.00660 | 0.00131–0.00305 or 0.00137–0.00311 | 0.00075–0.00131 | 1.92–2.42 |
| Corresponding references | 7.408 | 0.00553 | 0.00143 | 0.000957 | 2.10 |
| 34, two-target calibration | 7.3614 | 0.005432 | 0.002126 | 0.001081 | 1.967 |
| 36, two-target calibration | 7.6000 | 0.005580 | 0.002108 | 0.001095 | 1.925 |
| g extension, two-target transfer | 7.3165 | 0.005363 | 0.002174 | 0.001088 | 1.998 |
| g extension, three-target calibration | 7.3614 | 0.005432 | 0.002342 | 0.000975 | 2.402 |

All absolute yields use Bohr²/sr. The printed reference ratio comes from a distinct calculation. Dividing the reference yields in the table would change the comparison.

## Prediction after withholding data

All measurements were public. These are exploratory tests. In each fit the residual is signed and divided by the appropriate upper or lower width. The solver minimizes squared excess outside 0.98 widths with a small squared coefficient penalty, (0.002 ‖x‖)². A trial qualifies if every training residual is at most one width in magnitude. For this analysis we ranked qualifying candidates by coefficient count, coefficient norm, maximum residual and RMS in that order. Where none qualified we ranked by maximum training residual and RMS. This ordering uses training data alone and was chosen during the exploratory work. The displayed joint fits reached their evaluation limits. Direct replay checks feasibility, without claiming optimizer convergence.

| Omitted from fitting on 34 and 36 | Qualified fits | Also recovered every omitted priority reading on both targets | Best omitted count after inspection |
|---|---:|---:|---:|
| 54.4 eV, diagonal | 156 | 0 | 73/108 |
| 54.4 eV, coupled | 237 | 0 | 81/108 |
| 54.4 eV, longer range | 94 | 0 | 71/108 |
| 54.4 eV, shorter coupled profiles | 48 | 0 | 78/108 |
| 54 and 54.4 eV together, all four searches | 885 | 0 | 102/130 |

The earlier 54 eV total counts provide some information about the nearby beam. They leave its orbital separation and polarization unresolved. The 535 and 885 counts describe these numerical searches with overlapping models and starts. They have no interpretation as probabilities.

Reserving one angle at a time across **both detectors and both targets** gives 30/54 and 32/54, compared with bare scores of 34/54 and 35/54. The 10° and 140° trials also vary the radial cutoff. Other angles use sixteen layers. With 140° omitted the selected fit gives ratios 2.650 and 2.506. Two of sixteen qualifying fits recover all eight held comparisons. With 10° omitted the selected totals are 6.460 and 6.683. None of thirty qualifiers recovers all ten held comparisons. The 100° holdout is especially useful. All seven qualifiers miss every reserved comparison there. The selected totals are 0.004819 and 0.005050 against a lower edge of 0.00542.

The direct readout of the 84-coefficient fits uses explicit transformed exit columns. Its largest discrepancy from the analytic detector is below 4 × 10⁻¹⁴. The largest change in flux per transformed block is below 6 × 10⁻¹⁷. Extending their secondary phases through J = 112 changes the signed scores by less than 2 × 10⁻¹⁴ widths. These checks cover arithmetic and the stated angular truncation. They supply no uncertainty bound for the physical model.

## Why even a perfect angular fit is insufficient

The [earlier excitation budget](../../quantum/electron_current/collision_light/response/orbital_mixing/bound.md) gives an additional measured test outside the 158 angular and polarization entries. Williams reported an integrated 2p cross section of **2.79 ± 0.24 Bohr²** at 54.4 eV, at the printed two-standard-deviation width. Kingston gives 2.8526. At 20°, the second 2s reduction gives **0.116 ± 0.017 Bohr²/sr** and the reference gives 0.100. We need both the integrated lower edge of 2.55 and a positive allocation to 2s. [Measurement and source](../../quantum/electron_current/collision_light/response/orbital_mixing/README.md#why-merely-redistributing-the-existing-excitation-fails) · [Calculations and signed residuals](hydrogen-radial-supply.json)

For the retained 2s amplitude through J = 112 the evaluation kernel Σ |Yⱼ₀(20°)|² is 16.943043 rounded up. Cauchy–Schwarz applied to the two spin amplitudes implies a 2s integral of at least (√0.099 − 0.00001)² / 16.943043, above 0.00584. The subtracted allowance covers the fixed 2s Born remainder at this angle. Its calculated amplitude is below 10⁻⁹. Together, just these two readings require a combined integral **above 2.55584 Bohr²**. No independence of the errors is assumed.

For each spin and J let b be the original outgoing 2s and 2p vector and d the difference between the projected analytic Born detector and the subtracted first-order columns. The completed norm obeys ‖Ub + d‖ ≤ ‖b‖ + ‖d‖ for any unitary U on this block. Sum the squared upper bounds with spin fractions and π(2J+1)/kᵢ² and restore the fixed tail above J = 112. This covers all the fitted phase and mixing laws, including unbounded phases, for the current incident solution.

| Target | Bare 2p integral | 2p after two-target fit | 2p after three-target fit | Upper supply of 2s and 2p together |
|---|---:|---:|---:|---:|
| 12 | 2.347332 | 2.345206 | 2.348276 | 2.549762 |
| 34 | 2.284405 | 2.282131 | 2.285110 | 2.480447 |
| 36 | 2.360023 | 2.357406 | 2.360313 | 2.551819 |
| g extension | 2.273376 | 2.271200 | 2.274186 | 2.469775 |

On 36 orbitals the integrated 2p lower edge alone would leave the test inconclusive. The 20° 2s observation closes that gap. The angular successes and the integrated failure must be retained together. Recomputing the supply on the older unseeded 34 and 36 targets reproduces their distinct raw caps of 2.4849832 and 2.5485922.

The upper entries round outwards with more than 10⁻⁷ Bohr² allowance on the finite projections. The 144-, 224- and 320-node caps differ by less than 10⁻⁹. Independent 240-node integration of the direct detector differs from the 320-node projected integrals by less than 1.3 × 10⁻¹¹. The norm inequality is analytic. These quadrature checks are numerical and the conclusion assumes the given incident waves, tail and nominal detector. [Recomputation for the seeded and g-extended targets](../../rip_queue/radial_supply.py)

## How weak an effect can we rule out?

Consider an additional spherical field no stronger in magnitude at any radius than the residual attraction of hydrogen in its outgoing orbital. Assume its action enters through the specified **linear standing-wave phase**. Even changing the sign independently in each partial wave and spin fails at 10° and 54.4 eV on all four numerical targets. The inequality also holds for the three proposed mixing frames with the projected phase caps defined below.

| Target | Bare total | Independent orbital phases | Mixed π/4 | Mixed π/8 | Mixed −π/8 |
|---|---:|---:|---:|---:|---:|
| 12 | 6.8551 | 7.284210 | 7.247391 | 7.245645 | 7.174102 |
| 34 | 6.6471 | 7.069886 | 7.033543 | 7.045451 | 6.956711 |
| 36 | 6.8741 | 7.305772 | 7.266316 | 7.281350 | 7.187031 |
| g extension | 6.6028 | 7.022340 | 6.987676 | 6.996276 | 6.909726 |

The last four columns give rigorous upper enclosures conditional on the saved numerical inputs and stated phase prescription. The two bounding methods have different slack. Their upper endpoints cannot rank the physical mechanisms. The measured lower edge is **7.35**. For independent orbital phases even twice this field scale gives upper bounds of 7.283519 on 34 and 7.233015 on the g extension. The factor of two test is inconclusive on 12 and 36.

### Derivation of the phase caps

Write the spherical orbital charge per unit radius as P₂ₛ(u) = u²(2−u)² exp(−u)/8 or P₂ₚ(u) = u⁴ exp(−u)/24. In atomic units the residual attractive potential magnitude times radius is

```
F(r) = ∫ from r to ∞ P(u)(1 − r/u) du
     = exp(−r) (1 + 3r/4 + r²/4 + r³/c),  c = 8 for 2s or 24 for 2p.
```

The phase magnitude is bounded by 2k ∫₀∞ r F(r) jℓ(kr)² dr. The bound assumes an additional phase in the stated radial rule. A full nonperturbative solution with this potential need not obey it. In a coupled mode the cap is the sum of the component caps times their squared basis weights. This excludes arbitrary new off-diagonal strengths from the claim. Each phase has an additional 10⁻⁷ radians of slack.

For verification use the [spherical Bessel addition formula, NIST DLMF 10.60.2](https://dlmf.nist.gov/10.60.E2). Project the equal-radius formula onto the Legendre polynomial Pℓ(t) on [−1,1] and integrate against r exp(−sr). The sine integral gives 1/(s²+2k²(1−t)). Consequently 2k times the radial transform of jℓ² with that weight is Qℓ(z)/k, where z = 1+s²/(2k²) and Qℓ is half the integral of Pℓ(t)/(z−t). Start at Q₀ = log((z+1)/(z−1))/2 and Q₁ = zQ₀−1. The ordinary Legendre recurrence follows by multiplying under the integral and using the zero mean of Pℓ for ℓ ≥ 1. Keeping four Taylor coefficients at s = 1 supplies the radial moments through the cubic term. Interval arithmetic uses 384-bit precision. A separate 320-node integration to 80 Bohr disagrees by at most 5.02 × 10⁻¹³ radians.

For the diagonal model, maximize the projection of each complex amplitude along 256 equally spaced directions. Each independently rotating contribution can point at the direction if its arc includes it. Otherwise its nearer endpoint gives the upper projection. Dividing the maximum by cos(π/256) bounds every direction. Allow another 10⁻⁵ in each complex detector amplitude before forming the intensity. [Phase caps and arc proof](../../rip_queue/screened_bound.py)

### Keeping coupled detector components together

For each spin let y be the bare three-component excitation amplitude at 10°, with square roots of the spin weights, speeds and magnetic multiplicities included. The new amplitude is a + Bz, where the column of B for each mode is its contribution before the phase change, a = y − B1 and z is a vector of unit phasors. The phase cap r implies Re z ≥ cos r. Using one z for all detector components retains their interference.

For any positive diagonal D and nonnegative vector λ add the following nonnegative expression to the intensity on the allowed set.

```
Σᵢ Dᵢᵢ (1 − |zᵢ|²) + 2 Σᵢ λᵢ (Re zᵢ − cos rᵢ)
```

The enlarged quadratic has a finite maximum over unrestricted complex z if M = I − B D⁻¹ B† is positive definite. With t = B†a + λ and h = B D⁻¹ t, completing the square gives the upper bound

```
‖a‖² + tr D − 2 λ·cos r + t† D⁻¹ t + h† M⁻¹ h.
```

A numerical search proposes D and λ. The verifier checks the signs, all three leading minors of M and the final bound independently in 192-bit interval arithmetic. It allows 10⁻¹² in each real and imaginary component of the weighted y and B. These are arithmetic checks around the stored finite detector. They do not prove physical convergence of the atomic representation. [Coupled proof and independent verification](../../rip_queue/coupled_bound.py)

## What would distinguish a successor?

The next calculation should change how much amplitude enters the excited pair. Resolve the incoming transition by spin, J and the state that supplies the probability. Compare a ground-state donor and higher excited states against the unmodified calculation. Charge the donor for every gain and preserve the elastic, optical and ionization measurements. The [incident solver](../../quantum/electron_current/collision_light/scattering.py) already includes Coulomb multipoles, and [earlier single-strength donors](../../quantum/electron_current/collision_light/response/orbital_mixing/README.md) failed. Isolate omitted coupling or convergence effects before proposing an extra interaction. Require the 2p integral and 20° count before optimizing the six-energy profiles. Retain the whole-beam, 10°, 100° and 140° holdouts and keep detector acceptance and shared calibrations as separate controls.

## Reproduction on D1 and D2

Both machines ran disjoint seeds in resource-limited services under `rip.slice`. Each completed 4,112 fits, outside the federated queue. The four searches used 3,456 diagonal, 3,456 coupled, 864 longer-range and 448 truncation or angle trials in total. Starting from the same input hash, the independent replay checks the complete search inventories, all training classifications, all withheld outcomes and direct wave sums for the selected trials. The 22 target and energy packets reuse the previously checked waves, including 34 archived blocks at 30 eV. Each bare packet was checked against its detector archive. The missing 30 eV small control and 54 eV g extension are omitted throughout.

Both hosts retain the same `/var/lib/rip/radial-2683de1/radial-study.tar.gz` with SHA-256 `815af108aa262e3a4c57131ad90f58a1233580a45f1b932b001c7cf052559b1e`. This includes the Python source, prepared input waves, measurement records, eight fit logs, scores and integrated check. The earlier solver archives are needed only to rebuild the input packets. The archived replay uses Python 3.12, NumPy 1.26.4, SciPy 1.16.3, CVXOPT 1.3.3 and python-flint 0.9.0. The latter is required for the interval proofs. Running the following from the project root checks the stored records without a worker connection.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Bc 'import flint'
python -Bm unittest rip_queue.test_radial_phase rip_queue.test_radial_mixing rip_queue.test_radial_extension rip_queue.test_radial_reduction rip_queue.test_radial_replay rip_queue.test_radial_records rip_queue.test_screened_bound rip_queue.test_coupled_bound rip_queue.test_exit_phase rip_queue.test_radial_supply
```

To rebuild the signed results, extract the archive to a separate empty directory under the project build tree. Run these commands from its root. Each output goes to `build/brain-compute/radial-2683de1`.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for name in diagonal mixing extension reduction
do
    python -Bm rip_queue.radial_replay "$name"
done
python -Bm rip_queue.screened_bound
python -Bm rip_queue.coupled_bound
python -Bm rip_queue.radial_receipt
python -Bm rip_queue.radial_supply
```

To regenerate the search logs from the prepared waves, set `shard=0` on D1 and `shard=1` on D2. The commands create new files exclusively. Use a fresh output directory and keep the original logs for comparison. Numerical optimization paths can change with floating-point libraries.

```sh
input=build/brain-compute/radial-2683de1/inputs.json
out=build/radial-new
mkdir -p "$out"
python -Bm rip_queue.radial_phase "$input" "$out/diagonal-$shard.jsonl" "$shard" --workers 24 --repeats 16 --steps 120
python -Bm rip_queue.radial_mixing "$input" "$out/mixing-$shard.jsonl" "$shard" --workers 20 --repeats 8 --steps 120
python -Bm rip_queue.radial_extension "$input" "$out/extension-$shard.jsonl" "$shard" --workers 24 --repeats 16 --steps 240
python -Bm rip_queue.radial_reduction "$input" "$out/reduction-$shard.jsonl" "$shard" --workers 12 --repeats 8 --steps 180
```

[Input preparation](../../rip_queue/radial_inputs.py) · [Detector and holdout replay](../../rip_queue/radial_replay.py) · [Signed result assembly](../../rip_queue/radial_receipt.py)
