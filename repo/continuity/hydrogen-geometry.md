# Can the size of the hydrogen collision region set the travel distances?

**14 December 2026.** A pattern with spatial extent can give several travel distances. This study asks which distances follow from the way the electrons meet, how stable the resulting light is under small energy changes, and whether the same encounter probabilities explain the other instruments.

[Previous finite-distance study](hydrogen-flight.md) · [Measured inputs and reference residuals](hydrogen-approach-grid.json) · [Calibrated response and original equations](hydrogen-resolved.md) · [Frozen 34-component fit](hydrogen-flight-conflict.json)

## The strongest fit and the next failure

**A common set of encounter weights now passes the previous 570 conditions, including both ±25 meV beam tests.** The earlier library could not do that. We found a simpler 35-component distribution with just two kinds of distance. It still fails a nearby energy check. Allowing additional geometric paths fits that point too, then three middle-angle discrepancies appear 0.1 meV away. Hydrogen parity remains open.

The 570 comprise 384 angular checks on two targets at three beam settings, 154 other energy checks and 32 spin comparisons. They include the 100 eV training data, multiple reductions of related observations, ten spin controls on 12 orbitals and the separate Fletcher 3.2 eV width check. These are correlated conditions, including hypothetical stability checks. Neither the 570 nor the enlarged 698 are counts of independent measurements. Encounter weights were fitted using these same conditions. The conventional values and measurement bands remain those in the [original detector table](hydrogen-approach-grid.json).

### Is the distance determined by the encounter?

Remove the old 1/256 fractional spread, the common momentum prescription and the extra subtraction of the outgoing port phase. The [first fit](hydrogen-geometry-all.json) using fixed paths and the eleven new mechanisms has 39 components. A [dense independent solve](hydrogen-geometry-verify.json) keeps all 570. In [eleven separate tests](hydrogen-geometry-pair.json) allow a fixed path and just **one** geometric alternative. Only two equally likely distances at the full root-mean-square displacement pass, with 35 components. In other words, a pattern either travels the centre distance or samples one of two distances, one shorter and one longer. All three possibilities can contribute to one detector exposure. Distances for an arc scale with π. The weights on the two kinds of encounter still have to be chosen.

| 570-condition fit | Centre S140/P140, 34 / 36 | ±10 meV | ±25 meV | ±50 meV passes / 64 | 16.5 eV passes / 30 |
|---|---:|---:|---:|---:|---:|
| 39, all geometric alternatives | 2.41167 / 1.94941 | 2.21364 / 2.14415 | 2.32861 / 1.92594 | 44 / 53 | 14 / 22 |
| 35, fixed and two full-width paths | 2.41650 / 1.92225 | 2.21823 / 1.97691 | 2.00161 / 1.95077 | 43 / 56 | 13 / 21 |
| 39, fixed and full-extent alternatives | 2.40349 / 2.37136 | 2.12635 / 2.05617 | 2.17776 / 1.93169 | 44 / 57 | 16 / 21 |

The [two restricted fits](hydrogen-geometry-minimal.json) retain the 154 controls and all spin comparisons. Across these three fits the dense replay changes the 570 signed residuals by at most 2.88 × 10⁻¹⁰. All three retain just 7 / 8 out of 20 third-shell readings. For the 35-component fit the largest absolute residual in the fitted set is 0.99973 where 1 is the acceptance edge. A central 140° prediction of 2.41650 on one target and 1.92225 on the other spans almost the entire allowed band of 1.92 to 2.42.

In the 35-component fit, 90.2535% of events are fixed and 9.7465% use the two interfaces. This split is an aggregate. There is a stronger result about what cannot determine it.

* [One common probability](hydrogen-geometry-share.json) fails for every p between zero and one within this 11,772-entry base library. At each entry the counts are affine in p. Over an interval they are a convex combination of the two endpoint columns. Even allowing arbitrary weights on both endpoints for every entry gives maximum combined margins −0.005351 on [0, 0.5] and −0.023593 on [0.5, 1]. These two numerical bounds cover all intermediate probabilities.
* [All 42 switches](hydrogen-geometry-switch.json) fail when the choice is determined by one of 21 binary encounter properties or its complement. The tests include launch signs, pair separation, angular pattern, spin selection, arc, coupling and reflection type. They do not exhaust encounter-dependent rules.
* At 54.3944 eV the [first fit](hydrogen-geometry-checkpoint.json) gives 1.82824 / 1.58229. The [two restricted fits](hydrogen-geometry-contrast.json) give 1.89932 / 1.45026 and 1.63938 / 1.43132. None stays within the 140° central band there.

### A new test at a nearby energy

Require all 64 priority bands at 54.3944 eV on both targets as well. This adds 128 hypothetical stability conditions. The [enlarged search](hydrogen-geometry-stress.json) gives a 43-condition exclusion for fixed plus two full-width paths, even with arbitrary new weights. Allowing fixed distances, the two, three and five full-width samples and actual launch centres gives a 45-component solution on 58,860 entries. The fixed share is 77.8543%. Its 140° ratios are 2.41317 / 2.36371 at the centre, 1.92470 / 1.98216 at ±25 meV and 2.41316 / 2.34529 at 54.3944 eV.

The [independent replay](hydrogen-geometry-holdout.json) confirms 698/698 with a maximum change of 2.04 × 10⁻¹⁰ accepted half-widths. The largest fitted error is 0.99947. The same weights retain 43 / 57 of the 64 at ±50 meV, 16 / 21 of 30 at 16.5 eV and 6 / 8 of 20 third-shell readings.

**The next point was excluded from the fit.** On 36 orbitals at 54.3943 eV, 61 of 64 pass. The three misses are all low 2s/2p ratios. The 140° ratio stays inside. In the table, signed error means prediction minus the original observation divided by the accepted half-width on that side. The reference is the published central calculation. The last column changes only one propagation phase calculation as a diagnostic.

| Angle | Central band | Reference | 54.3944 eV fitted | 54.3943 eV reserved | Signed error | Hold J = 13 phase at fitted energy |
|---|---:|---:|---:|---:|---:|---:|
| 60° | 0.790–0.984 | 0.893 | 0.79068 | 0.76180 | −1.291 | 0.79004 |
| 70° | 1.04–1.26 | 1.22 | 1.05307 | 0.97901 | −1.554 | 1.05138 |
| 120° | 1.76–2.28 | 1.96 | 1.84104 | 1.68730 | −1.280 | 1.83722 |
| 140° | 1.92–2.42 | 2.10 | 2.34529 | 2.05258 | −0.470 | 2.34127 |

The [largest contribution](hydrogen-geometry-drift.json) at all four angles comes from the same branch of rule 59516. It has weight 0.4572%, a 7π Bohr arc shortened by 17.1184%, opposite launch signs, triplet spin, individual exit loading and negative directional reflection. At 70° its assigned change is −0.07376 of a total −0.07405. The [sector substitution](hydrogen-geometry-sector.json) restores all 64 bands by changing just the J = 13 response of that branch. No other single sector does this. The largest amplitude change there is in the outgoing 2s channel.

[All eight input substitutions](hydrogen-geometry-inputs.json) separate the propagation phase, incident column and outgoing port in this sector. Keeping only the phase from 54.3944 eV restores all 64 bands. Replacing just the incident column, just the port or both keeps 61. The smallest singular value of the triplet return matrix is about 0.000286 at the reserved energy and the next is 0.0675. The most sensitive right singular vector has about 43% of its squared norm on orbital index 18 with outgoing angular momentum 12. This is a positive-energy orbital of the 36-orbital approximation. Orbital indices are basis-specific. The sensitivity is a reason to test convergence of that channel under changes of orbital space. The phase substitution uses information from another energy and is unsuitable as a physical repair.

**The second target is now complete.** The [paired replay](hydrogen-geometry-compare.json) at 54.3943 eV gives 62 / 61 out of 64, with a low ratio at both 60° and 70° on both targets. On 34 orbitals those two ratios are 0.78865 and 1.03523, just outside the original bands. The 120° and 140° ratios are 2.10411 and 2.39270. The same branch of rule 59516 contributes only −0.00000987 at 70° on 34 orbitals, versus −0.07376 on 36. Rule 26871 gives the largest change at 70° on 34 orbitals. This weakens the case for interpreting the narrow feature as a property of the atom. The full local and remote projections agree within 5.84 × 10⁻¹¹ in raw counts on both targets at both energies, with all sector hashes and the relevant calibration files matched.

**Next test.** Keep all six fitted distributions frozen across the remaining energies. Compare both targets at each complete point before interpreting any narrow peak. For the space of positive-energy exits, compare matched physical energy windows across independently refined target bases. Test whether a finite time of travel through the region spreads the return phase in a way fixed by the outgoing speed and launch width. Charge the flux of all resulting components to the same detector. Preserve the old undamped response and the other energies as controls. Arbitrarily deleting J = 13 or assigning one angle its own correction would discard precisely the information this comparison supplies.

## The physical rule under test

Start with [Hajduch’s proposal](../../foundations/five_dimensional_model/hajduch_in_plain_words.md) that a process takes place over a finite region. In this example a sector carries a complex amplitude for each energetically open exit, for each spin and angular momentum. A local coupling sends part of the incoming amplitude to a reflecting boundary. It can reach the neighbouring part of the pattern and return. The new assumption concerns the distance travelled. The other assumptions, including the reflection sign, which modes mix, the relativistic dispersion and the underlying scattering waves, are inherited from the earlier model. This is a test of possible boundary dynamics within that model.

Use atomic units. Let R be the launch radius, L either R or πR, and t the signed radial displacement from the launch midpoint. For a single launch let F(t) = max(1 − t², 0)². For two neighbouring launches use F(t+d) ± F(t−d), with d half their radial separation. The sign is fixed by the launch pattern. Square this amplitude and normalize its integral to obtain the proposed distribution of contact points. The single launch has variance 1/11 in squared Bohr radii. Interference in a pair changes the distribution even at the same separation.

* For a finite number of interfaces use two, three or five positive-weight samples matching moments through degree 3, 5 or 9. On each support interval the density is polynomial. Twelve-point Gauss–Legendre integration gives the required moments up to numerical roundoff. Diagonalizing the corresponding symmetric tridiagonal matrix gives the nodes and weights. Treat these nodes as distinct physical paths for this test.
* Set the distance to L(1 + λt/R). Try λ = 1/c, 2/c and 1. The first two assume a boundary moving at one or two atomic speed units over a light crossing of the displacement. These scales were chosen as hypotheses. A speed limit alone does not determine the coupling. The last choice uses the full extent. Also try the two actual centres, equally weighted, with displacement ±d or ±d/c. This makes eleven new options. Controls use a fixed distance and the earlier three sharp distances with fractional spread 1/256.
* Each encounter has the same displacement for all its sectors and exits. The amplitudes interfere within an encounter. Different encounters contribute detector counts in proportion to their probabilities. Form ratios only after adding numerators and denominators separately. Changing distance leaves the launch amplitudes, loading strength and reflection rule fixed. The strengths were originally calibrated on the first 25 excitation readings at 100 eV with 34 orbitals. They have not been recalibrated for the changed distances.

The [finite path sweep](../../rip_queue/geometry_paths.py) uses 320 launch patterns × 192 laws. The 30,805 zero strengths reduce to one bare response, giving 30,636 base entries per distance rule. There are 336,996 new entries and 398,268 including both controls. Some coincide. In particular a pair of centres reduces to the original distance for a single launch.

## What survives the detector tests?

Keep every [earlier control and adverse reading](hydrogen-flight.md#what-was-held-fixed), including the two 100° reductions and the James comparison. The added response acts on J = 1–16. Positive-energy exits and the background through J = 112 remain in the detector. At 54.4 eV we save all 106 signed rows and prioritize the 64 inside the calibrated standard reference bands. Both target sizes approximate the same experiment. For a half-separation h we test a hypothetical beam with weights 1/4, 1/2, 1/4 at the lower energy, centre and upper energy. These widths are sensitivity tests. The published central bands are reused as a common yardstick. There is no independent measurement at each offset.

**No shared distance rule passes even the earlier 35 conditions.** With the old encounter weights and the new distances, the score is 2–15 of 35. The previous mixed-distance fit had 23. Even allowing any nonnegative weights on all calibrated encounters within one rule fails. The best single encounter passes at most 25. The [screen](hydrogen-geometry-screen.json) gives the coefficients of the exclusions. Mixing distance rules does pass this smaller test. The [independent reconstruction](hydrogen-geometry-transfer.json) shows what those fitted mixtures lose.

| Fitting the 35 conditions | Events | Central, 34 / 36 out of 64 | ±25 meV | Controls / 154 | Spin / 22 | 16.5 eV, 34 / 36 out of 30 |
|---|---:|---:|---:|---:|---:|---:|
| Separate momenta, new paths | 17 | 50 / 53 | 47 / 52 | 101 | 19 | 17 / 18 |
| Separate momenta, controls allowed | 23 | 51 / 58 | 51 / 61 | 130 | 21 | 19 / 22 |
| Both momentum prescriptions, new paths | 21 | 54 / 57 | 52 / 58 | 119 | 21 | 16 / 24 |
| Both momentum prescriptions, controls allowed | 20 | 48 / 56 | 54 / 60 | 132 | 21 | 19 / 22 |

**Requiring 406 conditions changes the answer.** Use the 64 priority angles on both targets at the centre, ±10 and ±25 meV and all 22 priority counts at 54 eV. A [27-condition exclusion](hydrogen-geometry-price.json) rules out any distribution over the eleven new path families alone. It uses three 54 eV readings and 24 angular conditions. Its largest combined margin is −0.0255651. Allowing fixed distances restores feasibility. One 33-component solution uses separate momenta, 84.49% fixed paths and no contribution from the old 1/256 spread. The [direct replay](hydrogen-geometry-replay.json) keeps all 406 and all 22 main spin comparisons. It keeps only 130 of the 154 energy controls, drops to 46 / 53 at ±50 meV, and gives 12 / 19 at 16.5 eV. A 32-component solution allowing a common momentum gives 128/154 and 16/22. Both use weights fitted to the angular measurements.

For each positive denominator D and numerator N the two margins are N − lower × D and upper × D − N. We [add violated conditions](../../rip_queue/geometry_price.py) until all omitted conditions pass or the solver finds a nonnegative linear combination of margins strictly negative for every entry. The solver checks the latter bound directly on the original counts. Thus the negative bound survives all nonnegative mixtures of these entries. Its size depends on normalization and is not an observational significance. These are floating-point checks restricted to the specified libraries. Changing the calibration or the boundary law could change the result.

## Continuous contact distribution

As an alternative to real sharp interfaces, [integrate over the entire density](hydrogen-geometry-continuous.json) for the frozen 34 events. Replace every distance rule, including the originally fixed paths. The old model used varying spreads for different events. At 1,024 quadrature points per support interval the central scores are 35 / 44 for λ = 1/c, 33 / 34 for 2/c and 41 / 42 for 1. The respective 140° ratios are 0.703 / 0.969, 0.728 / 0.865 and 1.052 / 1.102. All fixed paths give 60 / 52, with ratios 1.942 / 1.649. Refitting weights on these same 34 responses fails the reduced test for every scale at this order.

On changing order from 256 to 1,024, the largest changes in angular residuals are 0.366, 0.829 and 1.086 accepted half-widths. The four headline readings move by at most 0.0361, 0.0690 and 0.194 respectively. These differences are convergence diagnostics. Individual pass counts are provisional and this calculation cannot exclude continuous laws in general.

## Which path actually moves the 140° ratio?

Keep the **previous** 34-component coherent fit frozen. For the 2s/2p ratio write y = N/D. For two settings with the same event probabilities wᵢ, the contribution assigned to event i is

    wᵢ [ΔNᵢ − (y₀ + y₁) ΔDᵢ/2] / [(D₀ + D₁)/2].

This allocation is symmetric on exchanging the settings, with the sign reversed. Summing gives exactly Δy by expanding Δ(yD). It is one bookkeeping convention for interference and ratios. It does not by itself identify a causal process. The [signed terms](hydrogen-geometry-attribution.json) include both changes of target and changes of beam. The central 140° measurement is 2.17 ± 0.25, with standard prediction 2.10. The central 70° measurement is 1.15 ± 0.11, with reference 1.22. The normalized 2p readings at 20° and 70° are 0.421 ± 0.008 and 0.00229 ± 0.00030 with references 0.414 and 0.00241.

| Half-separation | 140° ratio, 34 / 36 | Signed residual, 34 / 36 | Priority passes, 34 / 36 |
|---|---:|---:|---:|
| Centre | 1.96476 / 1.92033 | −0.821 / −0.999 | 64 / 64 |
| 10 meV | 1.93558 / 2.10205 | −0.938 / −0.272 | 64 / 64 |
| 25 meV | 1.58493 / 1.78622 | −2.340 / −1.535 | 56 / 55 |
| 50 meV | 1.06686 / 1.72097 | −4.413 / −1.796 | 45 / 54 |
| 100 meV | 0.67487 / 1.35729 | −5.981 / −3.251 | 38 / 51 |
| 200 meV | 0.59451 / 1.30600 | −6.302 / −3.456 | 31 / 48 |

At ±25 meV the short branch of rule 39072, just 1.306% of encounters, contributes **+0.01797 / +0.02608**. The total changes are −0.37983 / −0.13411. On 34 orbitals, rule 26865 alone contributes −0.26845. It is a 7π Bohr path subtracting the outgoing port phase, with weight 0.893%. On 36 orbitals, rule 18306 contributes −0.15442. It uses a common momentum over 8 Bohr with 0.907% weight. Other events offset part of that loss. At 54.39 eV the two targets disagree by +0.73028. Absolute contributions sum to 2.920, with +0.603 from the longer branch of rule 43148 and −0.488 from rule 921. That much cancellation makes the successful central prediction fragile.

## Is there a narrow feature near 54.394383 eV?

For the positive isolated return, use a = (1 − r)/(1 + r) with reflection coefficient r = 1/(1 + load). Let K be the exit kinetic energy in Hartree and φ = L√[K(2 + K/c²)]. For the short path L = 5.25(1 − 1/256) Bohr. The change in the complex scattering column b obeys

    |Δb|² / (4 |b|²) = a² / (a² + tan² φ).

If a stays fixed, half-height occurs at 3π ± arctan(a). For 2p the phase centre is 54.39438272 eV on both targets. The [phase scan](hydrogen-geometry-line.json) varies only propagation phases across 198 distinct energies, holding the background, port and detector at 54.4 eV. Triplet widths range from 286–338 meV for the strong J = 5, 6 sectors to about 3.3, 0.73, 0.13 and 0.021 meV for J = 13–16. The ordering by strength uses the bare integrated 2p contribution, including spin weight. The narrowest sector is not the whole detector.

From 54.39 through 54.41 eV the phase-only 140° ratio ranges over 0.985–3.039 / 1.548–3.791. Holding the short branch fixed still gives 0.973–3.046 / 1.498–3.819. Moving only that branch gives 1.905–2.050 / 1.872–2.020. Of these samples the full varying-phase calculation keeps all 64 priority bands only at the centre for each target.

**Fresh wave calculation at 54.3944 eV.** D1 and D2 independently recomputed all sectors on their assigned target. This point is 0.0173 meV above the phase centre, too far to resolve the narrowest peak by itself. The [full result](hydrogen-geometry-crossing.json) agrees closely with the phase forecast for this particular ratio, while the two choices of target disagree substantially.

| Frozen fit or diagnostic | 140° ratio, 34 / 36 | 70° ratio, 34 / 36 | Priority passes, 34 / 36 |
|---|---:|---:|---:|
| Prior 34 events, phase only | 2.14330 / 1.65529 | 0.94711 / 0.88445 | 50 / 52 |
| Prior 34 events, fresh waves | 2.13412 / 1.65459 | 0.94454 / 0.88640 | 50 / 52 |
| New 32 events fitted on 406 conditions | 2.16303 / 1.60585 | 1.32162 / 0.88052 | 58 / 57 |
| New 33 with separate momenta fitted on 406 | 2.58890 / 1.44791 | 1.12732 / 0.87693 | 52 / 54 |

The [two new fits](hydrogen-geometry-probe.json) had no 54.3944 eV condition. For the old fit we also held just the short branch's 2p phase at its 54.4 eV value, leaving all other parts at the new energy. Restoring that phase changes the 140° ratio by +0.04102 / +0.04686. The 34-minus-36 gap is 0.47954 with the phase restored. The short branch is not the main source of this discrepancy. The two targets are approximations to the same measurement. These numerical results give no evidence of a newly measured hydrogen resonance.

### Numerical audit

Brain, D1 and D2 contributed 40, 140 and 140 disjoint launch batches to the initial screen. Brain recomputed the full angular panel with four workers. Its four original mixtures reproduced the 35 selected residuals within 1.36 × 10⁻¹¹. The largest flux defect in the screen was 1.32 × 10⁻¹³ or less. The independent [dense reconstruction](../../rip_queue/geometry_transfer.py) of the four reduced fits used 115 component distances. Its signed differences were below 2.45 × 10⁻¹⁰. Both 406-condition solutions agreed within 2.00 × 10⁻¹⁰.

For the twenty earlier off-centre detectors we also used complete direct J = 1–16 packets in place of the old low-wave background wherever available. The maximum difference in raw counts was 7.12 × 10⁻⁹ or less, with no change of accepted bands and signed differences below 2.56 × 10⁻⁸. The two fresh remote detector reports have the same 113 sector hashes apiece as their local reconstruction. Raw differences were below 5.76 × 10⁻¹¹. The dense and scalar 2p changes agree within 2 × 10⁻¹⁰ in amplitude. Estimated widths at the fresh energy differ from the frozen loading widths by less than 0.16%. None of these replay tolerances bounds missing orbital channels or a wrong physical model.

## Reproduction and continuing calculations

Use the [previous study's wave and fit prerequisites](hydrogen-flight.md#computation-and-reproduction). The off-centre packets for J = 1–16 also include 54.2 and 54.6 eV in the geometry extra directory. The background folders contain the archived higher waves. Run from the project root using Bash with the numerical environment. Supply the original fits and flight archives unchanged. The module entry points apply the local solver limit.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=build/hydrogen-collision-response/env/bin/python
dir=build/brain-compute/approach-b544bcd/final
fits=build/brain-compute/resolved-1214/nodes
old=build/brain-compute/finite-flight-1214
waves=build/brain-compute/geometry-1214
out=build/brain-compute/geometry-reproduction
mkdir -p "$out/beam"
"$py" -Bm rip_queue.geometry_paths "$dir/live" "$old/extra" "$fits" "$out/nodes" 4 {0..15}
"$py" -Bm rip_queue.geometry_score screen "$out/nodes" "$fits" "$old/extra" "$out/screen.json" --old "$old/nodes"
"$py" -Bm rip_queue.geometry_profile "$dir/live" "$old/extra" "$fits" "$out/profile" 4
"$py" -Bm rip_queue.geometry_score continuous "$out/profile" "$fits" "$old/extra" "$out/continuous.json"
"$py" -Bm rip_queue.geometry_joint "$dir/live" "$old/extra" "$fits" "$out/joint" 4
"$py" -Bm rip_queue.geometry_price "$dir/live" "$out/joint" "$fits" "$old/extra" "$out/screen.json" "$out/price.json"
"$py" -Bm rip_queue.geometry_controls "$dir/live" "$old/extra" "$fits" "$old/nodes" "$out/controls" 4
common=("$dir/live" "$old/extra" "$out/joint" "$fits" "$out/controls" "$out/price.json")
"$py" -Bm rip_queue.geometry_all "${common[@]}" "$out/all.json"
for study in pair share switch; do
  "$py" -Bm "rip_queue.geometry_$study" "${common[@]}" "$out/all.json" "$out/$study.json"
done
"$py" -Bm rip_queue.geometry_transfer "$fits" "$old/extra" "$out/screen.json" "$out/transfer.json"
"$py" -Bm rip_queue.geometry_transfer "$fits" "$old/extra" "$out/price.json" "$out/replay.json"
"$py" -Bm rip_queue.geometry_verify "$fits" "$old/extra" "$out/all.json" "$out/verify.json"
"$py" -Bm rip_queue.geometry_verify "$fits" "$old/extra" "$out/pair.json" "$out/minimal.json"
"$py" -Bm rip_queue.geometry_line "$fits" "$old/extra" "$out/line.json"
for n in 34 36; do
  "$py" -Bm rip_queue.geometry_detector "$dir/beam" "$waves/extra" "$fits" "$n" "$out/detector" 54.39 54.41 54.375 54.425 54.35 54.45 54.3 54.5 54.2 54.6
done
"$py" -Bm rip_queue.geometry_attribution "$fits" "$waves/extra" "$out/detector" "$out/line.json" "$out/attribution.json"
```

D1 computes 34 orbitals and D2 computes 36 for twelve energies. Each energy needs 113 sectors. The first three energies are 54.3944, 54.3943 and 54.3945 eV. The others cover the central interval on a wider spacing. Each host runs five processes with two numerical threads under a 42 GiB limit in rip.slice. The transient services are rip-geometry-beam-1214, rip-geometry-read-1214 and rip-geometry-watch-1214. These use the node services directly and may be absent from the shared dashboard. The results are under /var/lib/rip/pattern-4d14c8c/results/geometry-beam, geometry-detector and geometry-watch. The readers wait for all required sectors, then score the old reference fit and six additional frozen distributions. Each new report contains the sector hashes. The watcher has a 24-hour limit. All three units can use the completed files after a restart. No permanent scheduler settings were changed.

Use the pooled complete sector files in a clean output folder, or run the first loop below to regenerate them. The first snapshot of the intervention study used 36 orbitals alone at 54.3943 eV, plus both targets at 54.3944 eV. The commands below isolate those files for the single-target diagnostic. The later paired comparison uses all four complete points. The larger matrix calculation looks for three named reference records in its beam folder. The linear program may select a different feasible solution on another machine. Use the archived 45-component solution for the intervention if the fit differs.

```bash
for n in 34 36; do
  "$py" -Bm rip_queue.geometry_beam "$out/beam" "$n" 5
  "$py" -Bm rip_queue.geometry_detector "$out/beam" "$out/beam" "$fits" "$n" "$out/direct"
done
"$py" -Bm rip_queue.geometry_crossing "$out/beam" "$fits" "$out/line.json" "$out/crossing.json" 54.3944
"$py" -Bm rip_queue.geometry_probe "$out/beam" "$fits" "$out/replay.json" "$out/probe.json" 54.3944
"$py" -Bm rip_queue.geometry_probe "$out/beam" "$fits" "$out/verify.json" "$out/checkpoint.json" 54.3944
"$py" -Bm rip_queue.geometry_probe "$out/beam" "$fits" "$out/minimal.json" "$out/contrast.json" 54.3944
cp "$out"/{pair,checkpoint,contrast}.json "$out/beam/"
"$py" -Bm rip_queue.geometry_stress "${common[@]}" "$out/all.json" "$out/beam" "$out/stress.json"
mkdir -p "$out/first"
for n in 34 36; do
  mkdir -p "$out/first/n$n-r40"
  cp "$out/beam/n$n"-54.3944-j*.npz "$out/first/"
  cp "$out/beam/n$n-r40"/54.3944-*.json "$out/first/n$n-r40/"
done
cp "$out/beam"/n36-54.3943-j*.npz "$out/first/"
cp "$out/beam/n36-r40"/54.3943-*.json "$out/first/n36-r40/"
"$py" -Bm rip_queue.geometry_holdout "$fits" "$old/extra" "$out/stress.json" "$out/first" "$out/holdout.json" 54.3943
for n in 34 36; do
  "$py" -Bm rip_queue.geometry_watch "$out/beam" "$fits" "$out" "$n" "$out/watch"
done
"$py" -Bm rip_queue.geometry_compare "$out/beam" "$fits" "$out/holdout.json" "$out/watch" "$out/compare.json"
"$py" -Bm rip_queue.geometry_drift "$out/beam" "$fits" "$out/holdout.json" "$out/drift.json"
"$py" -Bm rip_queue.geometry_sector "$out/beam" "$out/holdout.json" "$out/drift.json" "$out/sector.json"
"$py" -Bm rip_queue.geometry_inputs "$out/beam" "$out/holdout.json" "$out/sector.json" "$out/inputs.json"
"$py" -Bm unittest rip_queue.test_geometry_{all,attribution,beam,compare,controls,crossing,detector,drift,holdout,inputs,joint,line,pair,paths,price,probe,profile,receipts,score,sector,share,stress,switch,transfer,verify,watch}
```

The numerical regression run passed 196 tests including the earlier response studies. All 40 targeted hydrogen checks and all 956 simulator tests passed. The ideal and stage-survival measurement tables and both parity reports were unchanged byte for byte, including the open discrepancies. No simulator law was promoted.
