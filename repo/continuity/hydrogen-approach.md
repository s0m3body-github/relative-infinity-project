# Hydrogen scattering during approach and separation

**14 December 2026.** [The completed sector and beam tests](hydrogen-forward.md) include all 34 beam and atom combinations, angular exclusions and the independent search withholding 140°.

**12 December 2026.** The most useful constraint is on **what can change with energy**. In the 60 surviving inverse trials, a common gain and phase for all excited waves cannot transfer the 54.4 eV solution to 16.5 eV. Two distinct trials can transfer when singlet and triplet have separate complex responses. Both use J = 3–8. Their absolute calibrations, small-target failures and beam sensitivity prevent a parity claim.

[Signed fits and exclusions](hydrogen-approach.json) · [Interior interaction, first 13 beams](hydrogen-approach-interior.json) · [Parent experiments and controls](hydrogen-relative.md) · [54.4 eV observations](hydrogen-relative.json) · [Other energies and references](hydrogen-radial.json)

## From a local process to a detector

In the [author's proposal](../../foundations/five_dimensional_model/hajduch_in_plain_words.md) a region has finite capacity for physical changes. A possible microscopic realization stores a joint two-electron amplitude when their patterns overlap. Its neighbours exchange amplitude with that region while both electrons move. The proton sets the radial origin. The detector records elastic and excited counts, directional light and photon correlations. Ionization with reversed incident spins tests how the unobserved part of the current changed.

There are two distinct experiments here. One infers what the detector requires with much freedom in the incident column. The other changes the interaction inside the collision and uses only the historical 100 eV training data. Neither derives the radial shapes, spin dependence or a shared gravitational law from finite capacity.

## Which freedom does the inverse calculation need?

Start with the exact ordering of the [60 fitted columns](hydrogen-relative.md#a-spin-test-and-the-return-to-other-beam-energies), 57 distinct, with 14 passing both Fletcher reductions under unchanged transfer. The ordering is zero-based. Add the archived complex change δS to the raw Coulomb incident column multiplied by a new complex number z. Keep the elastic amplitude fixed. The remaining nonelastic channels may surrender their entire probability separately for each J and spin. At each energy the same gains must work on both the 34- and 36-orbital targets. This test even allows arbitrary strength and phase at each energy.

| Gains allowed at 16.5 eV | Trials excluded by readings alone | Trials excluded including supply |
|---|---:|---:|
| One common complex gain | 60 | 60 |
| One each for 2s and 2p | 55 | 60 |
| One each for singlet and triplet | 44 | 58 |
| Separate for both spin and orbital | 25 | 56 |

Each exclusion is a sufficient certificate. A missing certificate alone gives no positive result. For the two spin survivors we also constructed explicit witnesses. This exercise cannot exclude changes outside the original 60 shapes, including a different distribution over J.

[Calculation](../../rip_queue/approach_transfer.py) · [Tests](../../rip_queue/test_approach_transfer.py)

For each experimental edge write the excess above an upper edge or shortfall below a lower edge as q. Multiply ratios by their positive count denominator. The remaining supply test has q equal to elastic plus visible excitation probability minus one. For a passing observation q ≤ 0. No selected reading at the transfer energies interferes different final orbitals or different spin sectors. Within each 2p response the magnetic coherence remains complex. With z = x + iy each q has the form

    q = c + Σ [b x + d y + a (x² + y²)].

Evaluate the detector at zero and the real and imaginary unit probes, then check reconstruction at two further inputs. A linear relaxation proposes nonnegative weights. For the resulting sum, every active curvature A must be positive and C − Σ (B² + D²)/(4A) must be strictly positive. A group absent from the sum contributes zero. The check uses exact rational arithmetic on the binary coefficients and weights. To allow coefficient error ε in each active term, subtract (1 + number of groups) ε from the constant and 2ε from active curvatures, rounded down. This uses |x| + |y| ≤ 1 + x² + y². A structurally absent group stays absent. Search with ε = 10⁻¹¹ and independently replay with 2 × 10⁻¹². The larger search slack leaves room for arithmetic differences between hosts. The certificate concerns the stored detector model. It gives no continuum or apparatus error bound.

## Two examples with the same angular shape across energies

The successful shapes are trials 37 and 38, shard zero rows 150 and 158. Each retains 72 real fitted coordinates from the previous 54.4 eV search. Select separate low-energy gains by minimizing the largest constraint divided by its maximum absolute polynomial coefficient at 16.5 eV. The singlet and triplet imaginary parts have opposite signs in both examples. This is a feature of these witnesses. Necessity of that sign pattern remains open.

| Trial | Singlet gain at 16.5 eV | Triplet gain at 16.5 eV | Power p |
|---|---|---|---:|
| 37 | 0.03749 − 0.29242 i | 0.00982 + 0.08167 i | 1.25 |
| 38 | 0.06799 − 0.21351 i | −0.00866 + 0.10639 i | 0.75 |

Assume one real occupation fraction h shared by both spins. For E and w in eV use

    h(E) = 1 / [1 + ((E − 54.4) / w)²]
    z_s(E) = h(E) + (1 − h(E)) B_s (16.5 / E)^p.

Solve for B_s from the low-energy gains. Apply z_s to the correction before adding it to the common background. This interpolates complex amplitudes coherently. A statistical mixture of independent atoms would instead sum counts. We have no independent reason for a peak at exactly 54.4 eV. The model was chosen after seeing the failures. Of the 21 combinations per trial with w in {0.2, 0.4, 0.8} and p in {0, 0.5, 0.75, 1, 1.25, 1.5, 2}, only the listed powers with w = 0.4 worked. These are exploratory fits.

| Nominal beam | Reference-passing entries retained per main target by each example |
|---|---:|
| 16.5 eV | 30/30 |
| 30 eV | 12/12 |
| 50 eV | 28/28 |
| 54 eV | 11/11 |
| 54.4 eV | 64/64 |
| 100 eV | 23/23 |

The 168 entries reuse data and reference assumptions. Some ratios, integrals and reductions share counts. At 54.4 eV the separate third-shell test retains 20/20 for both targets in each example. The 140° 2s/2p ratio is 2.01207 and 2.02496 for trials 37 and 38 on the 34-orbital target. Both give 1.92125 on 36 orbitals, barely inside the 1.92–2.42 interval. The 100° sums are 0.006046–0.006107 Bohr²/sr for the four combinations, against 0.00601 ± 0.00059.

* Trial 37 retains 25/25 of the original 100 eV training counts. Trial 38 retains 24/25, missing 95° low by 1.008 and 1.026 acceptance widths. This angle lacks a scored reference. Prefer trial 37 for follow-up.
* Both retain 79/106 and 78/106 of the wider 54.4 eV panel. The separate James scale misses high by 2.66–3.06 times its stated 10% allowance. Preserve both optical scales.
* The 12-orbital model retains 58/64 and 57/64 at 54.4 eV. The extended g calculation retains 60/64 in both. The 12-orbital target also loses three of 30 at 16.5 eV.
* Both pass the five nominal Fletcher reversed- and combined-field readings at two errors on both main targets. The calculation pays for excitation by scaling the other outgoing amplitudes together in each spin and J. It counts every positive-energy channel through J = 112. With the 3.2 eV FWHM control, 1 to 2 to 1 incident weights at 55.4, 57 and 58.6 eV on 34 orbitals give 0.25075 and 0.25010 after pooling spin yields. The width alone does not determine the profile.

[Energy dependence](../../rip_queue/approach_pole.py) · [Signed replay, James and Fletcher](../../rip_queue/approach_score.py)

## How an apparent resonance fails between data points

Allow a prompt response b_s(E) = B_s (16.5/E)^p and one complex pole. With time dependence exp(−iEt/ℏ), let u = 54.4 − E₀ and Γ > 0. Use

    z_s(E) = b_s(E) + (1 − b_s(E)) (u + iΓ)/(E − 54.4 + u + iΓ).

Refitting all five transfer beams with a minimum Γ of 0.05 eV produced one nominal success for each shape. Both reached that lower boundary. A direct unmodified Coulomb solve at 54.51 eV then tested the available probability in J = 8. The singlet margins below equal one minus the elastic, 2s and 2p probabilities. A negative margin is impossible even after using every other open channel.

| Trial | Pole on 34 | Pole on 36 | Bounded occupation on 34 | Bounded occupation on 36 |
|---|---:|---:|---:|---:|
| 37 | −0.007311 | −0.008667 | +0.009005 | +0.008257 |
| 38 | −0.006174 | −0.007499 | +0.008855 | +0.008107 |

Both poles also fail at 54.48 eV. This rejects those two fitted examples. The positive margins of the bounded examples only establish sufficient supply at these samples. The receipt retains other numerical attempts, including the extreme 0.0001 eV floor. It gives no exclusion of all poles.

## Beam resolution is a material uncertainty

[Williams (1981), p. 1205](https://doi.org/10.1088/0022-3700/14/7/014) reports adjustable incident resolution from 0.02 to 0.25 eV. The local PDF at `build/hydrogen-collision-response/williams1981.pdf` has SHA-256 `333b140f0b95835074d9e8bc3cadec68a8c62ebf7c96608092f74c86e552dee2`. This range does not specify the distribution used for each observation. The [1987 gun](../../quantum/electron_current/collision_light/response/sources.md#the-1987-spectrometer) is a different apparatus.

First hold the underlying Coulomb wave and detector fixed at 54.4 eV. Change only the gains and pool the incident populations with weights 1 to 2 to 1 before forming ratios. For each polarization component pool its count numerator and finite-cone denominator separately. Both examples retain 64/64 at ±0.01 eV. At ±0.025 eV each loses the normalized 20° 2p reading on 34 orbitals and the 120° 2s/2p ratio on 36. Assuming a Gaussian with 0.02 eV FWHM loses one reading on 34 by less than 0.0006 of its acceptance width beyond the boundary. The 32- and 64-point quadrature results differ by less than 2 × 10⁻¹³ acceptance widths. This numerical comparison leaves the physical beam uncertainty open.

The next test recalculates both raw waves and Born completion at 54.4 ± {0.01, 0.025, 0.05, 0.1, 0.2} eV on both larger targets. Keep the spin law and its calibration fixed. [Finite-beam replay](../../rip_queue/approach_beam.py) checks the monochromatic limit independently and reports the change between 224- and 320-point integral projections. A conditional beam example cannot reject the mechanism on experimental grounds without the distribution.

## A separate test with one fitted strength

[Interior solve](../../rip_queue/approach.py) · [Twelve rules](../../rip_queue/approach_laws.py) · [Transfer](../../rip_queue/approach_replay.py)

In the same Coulomb solver put real two-electron radial packets on the inner mesh. A normalized packet at R has shape max(0, 1 − (r − R)²)² times the square root of the quadrature weight, in Bohr. Use R = 1.5, 2.5, 3.5, 4.5, 6, 8. The first electron is near one Bohr or at R. Combine the ordered product and its interchange with plus for singlet and minus for triplet. Keep angular branches (0,J), (1,J−1), (1,J+1). The six radii and J = 3–12 are exploratory assumptions informed by the previous inverse fits. Outside that interval use the original waves through J = 112. This leaves J = 0 unchanged by construction and does not establish a general bound-state law.

The interaction is a real symmetric finite-rank operator P K Pᵀ. Use the same inner propagator for approach and departure. If G is its projection onto the packets, I the incident projection and O the outgoing map, the exact correction on this mesh is −O(1 + K G)⁻¹ K I. Direct refactorization on a small grid checks both spins. Probability balance and reciprocal projected propagation are checked in every sector. This prescription permits exchange between different radii within the packet support. A microscopic time-ordered local implementation remains open.

Use either core, equal-radius, normalized difference between these two, or normalized differences between adjacent equal-radius packets. Weight by inverse radius or inverse midpoint. Use either identity on the angular branches, projected first Legendre polynomial, or identity with opposite signs in the two spins. Refit one common real coefficient per choice solely to the 25 original 100 eV excitation counts on 34 orbitals. Use side-specific single plotted widths, 129 points from −1 to 1 and bounded refinement of sampled local minima. There is no global optimality claim. No elastic or lower-energy reading enters the strength fit.

The best training RMS so far comes from the core dipole. It falls from 0.72204 to 0.69420 plotted widths at strength 0.04604. At 57 eV on 34 orbitals the spin asymmetry shifts from 0.25151 to 0.24009 against 0.233 ± 0.013 reversed and 0.236 ± 0.021 combined. The standard gives 0.229. On the 12-orbital control, 54.4 eV improves from 37 to 39 of 64, but 50 eV falls from 28 to 27 of 28 at 82° (+1.023 acceptance widths). A pilot fitted on 12 orbitals alone kept 28. Only the 34-orbital calibration counts for transfer. The larger-target angular runs remain open.

The [subsequent 36-orbital 57 eV run](hydrogen-approach-spin.json) used exactly the same strength. The bare asymmetry 0.24548 fell to 0.23311, or +0.008 reversed and −0.138 combined errors. This second target confirms the sign of the improvement at the same Fletcher setting. Both targets use the same experimental observation. The calculation still needs the nearby beam settings, higher energies and the withheld angular panels.

## Reproduction and live work

The 358 interior and peak sectors comprise 100 small controls, 120 main sectors, 120 ionization sectors and 18 peak checks. The beam study adds 2,260 sectors. D1 runs the odd J interior waves and D2 the even ones. For the peak and full beam D1 uses 34 orbitals and D2 uses 36. These are transient services under `rip.slice` outside the pooled dashboard queue. They run as `rip-task` and continue after disconnect. A host reboot would require restarting incomplete groups. Per-service memory limits for small, main, spin, peak, beam and readout are 14, 46, 46, 24, 23 and 3 GiB respectively. The 108 GiB parent slice constrains their aggregate.

Both nodes have the same snapshot at `/var/lib/rip/approach-b544bcd/approach-replay.tar.gz`, SHA-256 `e5b23a4a809a1bc6a638131cb0ffe0b6d4fc33e96ae576ec3a3cb6b0965bb41a`. Use the [prior two archives and environment](hydrogen-relative.md#reproduction), then unpack this overlay. The snapshot contains the first 13 complete beams and both new J = 8 checks on each target. From the project root using the numerical environment run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=build/brain-compute/approach-b544bcd
python -Bm unittest rip_queue.test_approach rip_queue.test_approach_laws rip_queue.test_approach_transfer rip_queue.test_approach_pole rip_queue.test_approach_score rip_queue.test_approach_beam
python -Bm rip_queue.approach_transfer "$dir/transfer-new.json"
python -Bm rip_queue.approach_score "$dir/waves" "$dir/transfer-guard.json" "$dir/inverse-new.json"
python -Bm rip_queue.approach_replay "$dir/waves" "$dir/inside-new.json"
python -Bm rip_queue.approach_replay "$dir/waves" "$dir/pilot-new.json" --train 12
```

The first command after the tests searches for weights anew. The next independently verifies the archived witnesses before constructing the fits. To rescore new sectors without overwriting the snapshot, copy both hosts' output into a fresh combined directory. Files are committed by atomic rename.

```sh
root=/var/lib/rip/approach-b544bcd
dir=build/brain-compute/approach-b544bcd
mkdir -p "$dir/live" "$dir/beam"
for host in brain-d1 brain-d2; do
    ssh "$host" "systemctl list-units 'rip-approach-*' --no-pager"
    rsync -aq --include='*.npz' --exclude='*' "$host:$root/output/" "$dir/live/"
    rsync -aq --include='*/' --include='*.json' --exclude='*' "$host:$root/beam/" "$dir/beam/"
done
python -Bm rip_queue.approach_replay "$dir/live" "$dir/live-interior.json"
python -Bm rip_queue.approach_score "$dir/live" "$dir/transfer-guard.json" "$dir/live-inverse.json"
python -Bm rip_queue.approach_beam "$dir/beam" "$dir/live-beam.json"
```

Each host also replays complete offset pairs from its own beam directory into `scores/beam.json` while the solver runs. The local pair report will still list the other host's pairs as missing. To regenerate from scratch set shard to 0 or 1, n to 34 or 36 respectively, and use the following on each node. Set the number of threads and workers according to available memory. The live main and spin groups each use three workers, with eight and three numerical threads apiece. Peak has two workers with three threads and beam has two single-thread workers.

```sh
for group in small main spin peak; do
    python -Bm rip_queue.approach "$dir/live" "$group" "$shard" 2
done
python -Bm quantum.electron_current.collision_light.response.spectral_target.solve "$n" 54.375 54.425 54.39 54.41 54.35 54.45 54.3 54.5 54.2 54.6 --radius 40 --directory "$dir/beam" --workers 2
```

Local checks passed 41 numerical tests, 123 focused hydrogen simulator tests and 956 simulator tests. Both preparations produced byte-identical measurement and parity reports to the parent study. Both nodes passed the 24 new tests and independently replayed the saved calculations. A first cross-platform replay using the full optimization slack at verification hit near-zero quadratic curvature. Replaying with the stated separate allowance verified every exclusion. The largest numerical differences from local replay were below 2 × 10⁻¹³ for the inverse examples and 1.6 × 10⁻⁷ for the interior fits. Classifications agreed. These comparisons measure reproducibility of the discretized model.
