# Does a propagating energy pattern explain the hydrogen measurements?

**14 December 2026.** A statistical mixture of spatially extended interactions can produce the measured forward and backward signals together at 54.4 eV. It can even retain all 64 readings passed by the calibrated references on both main representations of hydrogen. The same mixture fails badly at 50 and 100 eV. In a search with 114,108 choices per spin, every fixed mixture fails when the 50 eV controls are required alongside those 64 readings. The result also holds with the 54 or 100 eV reference controls substituted individually for 50 eV.

This is a test of one proposed realization of [Hajduch's idea](../../foundations/five_dimensional_model/hajduch_in_plain_words.md). The premise that computation means a spatial energy pattern with a propagation speed at most c leaves the internal state and the coupling to matter unspecified. The results constrain these choices. They give no evidence for a new speed of light, a microscopic computational clock, a gravitational law or an independently successful replacement for the standard description.

[Signed predictions, weights and numerical bounds](hydrogen-pattern.json) · [Frozen measurements and calibrated references](hydrogen-approach-grid.json) · [Earlier forward limit and detector protocol](hydrogen-forward.md) · [Wave inputs](hydrogen-approach.md)

## What changes during the encounter

Imagine two overlapping disturbances. The same local intensities can arise with matching phase or opposite phase. A rule using only intensity treats those cases alike. A connection strained by a difference of amplitudes can distinguish them. Its response depends on how far a disturbance travels during one oscillation. This is a more specific assumption than finite propagation alone.

* A region carries a complex **joint** electron amplitude in one of 36 compact pair packets for each spin and angular wave. The two radial positions are (1,r) or (r,r), with r = 1.5, 2.5, 3.5, 4.5, 6 or 8 Bohr radii. The three angular channels are (0,J), (1,J−1), (1,J+1). Packets have radial half-width one Bohr radius. These are coordinates for a pair of particles and need not be local material cells in ordinary three-dimensional space.
* The incident electron and ground-state atom feed the Coulomb solution. A real symmetric interaction K changes the paired amplitudes during approach and departure. With incident projection u, Green matrix G and strength f, the added packet source is −f(I+fKG)⁻¹Ku. Apply the stored outgoing map to that source. The direct and exchange amplitudes, untouched waves through J = 112 and every open exit remain in the probability account. The intervention initially changes J = 3–12, then J = 1–16. J = 0 stays fixed. The wider range is a sensitivity test.
* Detectors see scattered counts, angular 2s and 2p yields, magnetic populations, polarization, absolute light and ionization with reversed spins. They use the existing quantum probabilities and apparatus response. A normalized 2p reading is hθ = Pθ/Q, where Pθ is the differential yield and Q its integral. For independent events add the numerator and denominator counts before forming each ratio. Keep singlet and triplet incidence at 1/4 and 3/4. Different atom representations repeat the same observational test.

The [interaction code](../../rip_queue/pattern_exchange.py) tests contacts on either radial branch, a product of two finite current generators, links across the branches or along either branch, and a link with a free far end. The current product changes sign when only one phase gradient reverses on separable examples. It is a proxy on the packet graph. The taper is 1/r or 1/[r(1+(r/L)²)] with L = 2, 4 or 8. The angular factors are I or I ± D for the previous symmetrized dipole matrix. Apply the rule to both spins, singlet alone or triplet alone.

For a link of length d take x = (E/ℏ)d s/c. Taking the incident kinetic energy as the oscillation frequency times ℏ is an **independent assumption**. Length is r−1 across the branches, Δr along the inner branch, √2 Δr along the outer branch. In atomic units c = 137.035999206. The fixed-end response follows by solving u″ + x²u = 0 on a unit interval and recording the outward slopes.

    K_link = (taper/2) (x/sin x) [[cos x, −σ], [−σ, cos x]]

The orientation σ is ±1. The free-end alternative gives −taper × x tan x. The tests reconstruct the first expression from shorter segments. Values s = 1, 4, 16, 64 correspond to speeds c, c/4, c/16, c/64. The s = 0 limit is a static control. A negative multiplier on a passive link needs a separate physical justification. Probability conservation in a stationary calculation supplies neither positive stored energy nor a time-domain stability proof. The Coulomb background, packet projection and readout are assumed. Only the trial links impose these travel times.

## Fit only the 25 historical 100 eV counts

The [sweep](../../rip_queue/pattern_sweep.py) crosses 37 interactions with four tapers, three angular choices and three spin selections. Fit one strength on the 34-orbital atom and freeze it for 34 beam and target combinations including the 12-orbital control. Search 129 equally spaced values in [−1,1], keep both endpoints and zero, and refine sampled local minima. Score the signed and nonnegative alternatives separately. Of 1,332 signed optima, 776 are nonnegative. The other nonnegative searches choose zero. These optimizations can miss narrow minima.

1,033 signed fits retain 25/25 at 100 eV, 28/28 at 50 eV and both Fletcher reductions within two errors at all five nominal energies on both main atoms. The original 3.2 eV bracket at 57 eV remains separate. No signed fit reaches the 20° shape band or the 140° orbital ratio on either atom.

| Quantity | Measured interval | Calibrated reference | Best 34 | Best 36 |
|---|---:|---:|---:|---:|
| h20 per sr | 0.413–0.429 | 0.414 | 0.317830 | 0.324185 |
| 140° 2s/2p | 1.92–2.42 | 2.10 | 1.613242 | 1.495813 |
| Williams Q in a₀² | 2.55–3.03 | 2.8526 | 2.308671 | 2.385491 |

The first row comes from rule 150, the other two from 269. Rule 150 uses a singlet current product with f = −0.710573. Training RMS falls from 0.72204 to 0.66921 one-error widths. It loses four and two reserved 50 eV counts and lowers the previously passing 20° 2s yield to 0.09272 and 0.09501 against 0.099–0.133. The 54.4 eV scores are 39/64 on each atom, compared with 38 and 41 before the change.

For 216 matched links per speed, fitting each at 100 eV by the same procedure, the largest change of h20 from the static version on either atom is 0.00000883 at c, 0.00013747 at c/4, 0.005024 at c/16 and 0.017893 at c/64. The printed half-width is 0.008. The light-speed delay is too small to explain the gap under this frequency and length prescription. The comparison includes the change in fitted strength.

## How much freedom would the observations permit?

**One strength.** Drop the training requirement. Use nine measured count intervals from 20°–120° and the necessary condition P20 ≥ 0.413 × 0.0098 / 0.00416 = 0.97293269 from h20, P60 and h60. This omits 10°, 140°, the absolute 20° 2p observation and the integral constraint. The [adaptive calculation](../../rip_queue/pattern_bounds.py) excludes the entire strength interval [−1,1] for every rule on each atom and each angular range. All 5,328 tests close in 185,422 cells including subdivisions. The deepest level is 22 after repeating 25 unresolved rules at higher depth.

For a cell centered at m with radius h, precondition A = I + mKG by its computed inverse X. If ρ = ‖I−XA‖∞ + h‖XKG‖∞ + 10⁻¹⁰ is below one, the residual gives an affine amplitude correction plus a geometric remainder bounded by the maximum residual times ρ/(1−ρ). Propagate through each detector before squaring, adding 10⁻⁷ to each amplitude radius, 10⁻¹² to printed count intervals and 10⁻¹⁰ to the derived lower-edge allowance. Otherwise subdivide. The smallest exclusion clearance after these allowances is 3.03 × 10⁻⁷. These are numerical enclosures with floating-point guards. They do not bound errors in the physical model or rigorously enclose every rounding operation.

**One rule per spin.** Combining 444 kernels and 129 strengths independently gives 3,280,540,176 possible pairs per target and angular range, with repetitions at zero. A spatial index selects candidates on the nine count intervals, followed by direct checks of all ten cuts. No pair passes the additional selected 2s, magnetic-population and orbital-ratio checks even on one target. Of the pairs passing just the ten cuts on both targets, all 3,923 for J = 3–12 give 2s/2p at 80° below 0.980 versus a lower edge of 1.24. All 227 for J = 1–16 give 2s/2p at 70° below 1.027 versus 1.04. Their P20/P70 never exceeds 143.534 against a necessary 159.459, independent of the overall light calibration. These are finite-grid results.

## A fit at one energy and the cost of moving it

Allow any probability distribution over the 57,276 samples for each spin, with the same distributions on both main atoms. These are retrospective fits to the 64 entries passed by the calibrated references among 106 at 54.4 eV, some sharing raw counts. The original 69-row panel contributes 38. The 20° and 140° readings are included in the fit. Four searches give explicit examples on J = 1–16. The narrower angular range, nonnegative strengths alone, static terms alone and c-speed links alone each fail on the original grid. The broader signed search includes physically unmotivated terms.

| Allowed samples | h20 on 34 / 36 | 140° ratio on 34 / 36 | 50 eV out of 28 | 100 eV out of 25 |
|---|---:|---:|---:|---:|
| All signed | 0.413006 / 0.420603 | 2.1930 / 2.1522 | 9 / 7 | 2 / 1 |
| Delays only | 0.413116 / 0.420103 | 1.9790 / 1.9228 | 4 / 4 | 2 / 1 |
| Exclude free ends | 0.413303 / 0.420306 | 2.0737 / 2.0522 | 9 / 7 | 3 / 1 |
| Delayed two-ended links only | 0.413089 / 0.419891 | 2.0130 / 1.9221 | 4 / 3 | 2 / 2 |

The first fit uses 18 weighted spin components. It gives 83/106 and 84/106 overall, 11/20 and 10/20 on the third shell, and Q = 2.59659 and 2.68577. The independent James scale 2.130 ± 0.213 gives signed residuals +2.19 and +2.61. Each of the four mixtures misses that scale. The [independent reconstruction](../../rip_queue/pattern_pool.py) inserts each component into the archived partial waves and rebuilds the intensities and integral. Agreement with the search is within 2 × 10⁻⁹. Changing integral order from 224 to 320 changes Q by less than 1.6 × 10⁻¹¹. The largest open-channel probability defect in those replays is below 2.6 × 10⁻¹³.

The [first additional controls](hydrogen-pattern-followup.json) use a 12-orbital representation and the separate 30 eV measurements. In table order the four mixtures keep 54, 50, 57 and 52 of 64 readings on the smaller atom at 54.4 eV. Their 140° ratios are 2.2134, 1.6468, 2.0775 and 1.8660. At 30 eV the 34-orbital scores are 4, 3, 2 and 3 out of 12. On 36 orbitals they are 5, 4, 2 and 4. The follow-up file is a partial snapshot with the missing panels identified.

**Could another mixture transfer?** For a detector ratio A/B in [l,u], use the signed count margins A−lB and uB−A. Normalize by the bare positive denominator times half the interval width. For each tested spin component record its contribution to every margin, including the spin fraction. A passing mixture needs every summed margin nonnegative. For any nonnegative vector w, maximize the weighted margin over all samples separately for each spin and add the two maxima. A negative result excludes every mixture on that grid. The linear program proposes w. The audit rounds it and rechecks both maxima over the complete sample list. A positive example instead needs its actual count ratios replayed. The two reported bounds need not be optimal.

D1 and D2 then added every half-step, giving 444 × 257 = 114,108 samples per spin. The maximum possible h20 under a **subset** of the constraints illustrates why grid refinement matters.

| Target | 129 strengths | 257 strengths | Measured interval |
|---|---:|---:|---:|
| 34 | 0.406458–0.406461 | 0.406515–0.406518 | 0.413–0.429 |
| 36 | 0.412781–0.412784 | 0.422428–0.422431 | 0.413–0.429 |

Each target uses the three 50 eV excitation ceilings at 37°, 82° and 107°. On 34 add the lower limits for λ60 and polarimeter P3 at 8° and P1 at 25°. On 36 add the upper 20° 2s count and the lower limits for λ20, λ60, the 90° and 120° ratios and P3 at 8°. All these readings pass their respective references. The subsets differ. Compare columns within a row. The [audit](../../rip_queue/pattern_audit.py) brackets the optimum by direct feasible counts and a separating upper bound. The new 36-orbital example gives h20 = 0.42242839, but gives 4.64952 at 140°, 39/64 overall on the priority panel and 21/28 at 50 eV. Moving it to 34 orbitals gives h20 = 0.40591439 and 30/64.

The **full common comparison** still fails on the denser grid. Requiring the 54.4 eV panel together with reference-passing excitation readings at 50, 54 or 100 eV separately gives weighted upper bounds −0.00362858, −0.03052957 and −0.04865498. Combining all four energies while omitting every 10°, 140° and integral entry gives −0.01026144. These numbers measure normalized count margins, not probabilities or statistical significance. The original historical 25 training inputs stay separate from the reference-only 100 eV test. There is no continuous-strength claim for mixtures.

## What to try next

A fixed lottery of encounter types does not explain how the atom selects a response. A physically different proposal is a coherent, temporarily occupied internal mode coupled to the incoming pair. Its excitation and return would depend on the incident energy and the phase of the pair. The mode must pay for its amplitude from the existing channels, with a positive stored energy, reciprocal couplings and a propagation delay. A useful control deletes the phase coherence while keeping the deposited probability. Derive or constrain the mode energy and width independently before testing the 50, 54 and 54.4 eV comparison again. Retain the failed 100 eV training and third-shell results. The measured beam profile remains an independent uncertainty.

## Reproduction and continuing calculations

Use the [previous wave archive and environment](hydrogen-approach.md#reproduction-and-live-work) with the parent detector JSON above. The working directory is under build/brain-compute/pattern-4d14c8c. The uncompressed report holds signed examples and file digests. The 129-point grid labels a component by 129 times the shared kernel index plus the strength index. The refined grid uses 257 in its place. The source list is the order of the shared rules in pattern_spin.SHARED. Constraint labels use the zero-based row indices in the parent measurements, with side 0 for lower and 1 for upper.

The original short scans ran on Brain, D1 and D2. D1 and D2 run the additional waves in isolated systemd services in rip.slice outside the dashboard queue. Their directories are /var/lib/rip/pattern-4d14c8c/output. The 524 additional sector calculations consist of 204 nominal extensions and 320 off-energy waves at paired offsets of 10, 25, 50, 100 and 200 meV. The follow-up script reports missing inputs and only scores complete pairs. Its 1:2:1 pooling is a sensitivity test, with no measured probability distribution assumed. The first ±25 meV results on the narrower 38-entry fit give 56/64 on both targets. The full 64-entry fits require the extra waves.

Collect completed waves and update the partial replay from the project root. D1 has shard 0 and D2 has shard 1.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=build/brain-compute/approach-b544bcd/final
work=build/brain-compute/pattern-4d14c8c
py=build/hydrogen-collision-response/env/bin/python
mkdir -p "$work/extra"
for host in brain-d1 brain-d2; do
    rsync -a --include='*.npz' --exclude='*' "$host:/var/lib/rip/pattern-4d14c8c/output/" "$work/extra/"
done
"$py" -Bm rip_queue.pattern_followup "$work/extra" repo/continuity/hydrogen-pattern.json "$work/next.json"
```

For a fresh calculation use another work directory. Existing sectors can be reused. For distributed reproduction collect identical inputs on each host, run the indicated partitions there, and gather the outputs into the same subdirectories before the final three commands. The host names below label partitions and do not require any particular machine. Keep the prior 358 packet files in the original live directory. The two transfer tables require completed extensions for 50, 54, 54.4 and 100 eV. The main audit additionally needs 16.5 eV.

```sh
mkdir -p "$work"/{extra,rules,brain,brain-d1,brain-d2}
for shard in 0 1; do
    for group in extend spread wings; do
        "$py" -Bm rip_queue.pattern_sectors "$work/extra" "$group" "$shard" 2
    done
done
"$py" -Bm rip_queue.pattern_sweep "$dir/live" "$work/rules" 4 0 1 2 3 4
for n in 34 36; do
    for host in brain brain-d1 brain-d2; do
        case "$host" in
            brain) shards="0" ;;
            brain-d1) shards="1 2" ;;
            brain-d2) shards="3 4" ;;
        esac
        "$py" -Bm rip_queue.pattern_bounds "$dir/live" "$work/$host/check-$n.json" "$n" 4 $shards
        "$py" -Bm rip_queue.pattern_bounds "$dir/live" "$work/$host/extended-$n.json" "$n" 4 $shards --extra "$work/extra"
    done
    "$py" -Bm rip_queue.pattern_spin "$dir/live" "$work/basic-$n.npz" "$n" 4
    "$py" -Bm rip_queue.pattern_spin "$dir/live" "$work/wide-$n.npz" "$n" 4 --extra "$work/extra"
    "$py" -Bm rip_queue.pattern_mixture "$dir/live" "$work/mix-basic-$n.npz" "$n" 4
    "$py" -Bm rip_queue.pattern_mixture "$dir/live" "$work/mix-wide-$n.npz" "$n" 4 --extra "$work/extra"
    "$py" -Bm rip_queue.pattern_transfer "$dir/live" "$work/extra" "$work/transfer-$n.npz" "$n" 4
    "$py" -Bm rip_queue.pattern_refine "$dir/live" "$work/extra" "$work/refine-$n.npz" "$n" 4
done
"$py" -Bm rip_queue.pattern_pool "$work"
"$py" -Bm rip_queue.pattern_audit "$work" "$work/report.json"
"$py" -Bm rip_queue.pattern_audit "$work" "$work/dense.json" --refine "$work/report.json"
```

For an implementation check use Bash and the numerical environment.

```sh
"$py" -Bm unittest rip_queue.test_pattern_{exchange,sectors,sweep,bounds,spin,mixture,pool,transfer,refine,audit,followup} rip_queue.test_approach{,_laws,_beam,_audit}
python3 -S -m unittest simulator.test_job_budget simulator.test_distorted_return simulator.test_separated_pair
```

All 47 numerical tests, 19 targeted simulator checks and the 956-test simulator suite passed. The two measurement tables and two parity reports match their pre-study files byte for byte. The original 55 priority targets remain open. No simulator law or calibration changed.
