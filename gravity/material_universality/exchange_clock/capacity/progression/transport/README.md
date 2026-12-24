# Which part of the caesium return needs to change?

19 December 2026 · [Pulse and curve replay](protocol.json) · [Independent path count](edge.json) · [Checks, studies and pinned revisions](studies.json) · [Earlier search](../initial-results.md)

**All four studies finished.** [Final resolution and image checks](#does-the-result-survive-refinement-and-image-selection) still leave a conflict between the central return and the earlier successes.

**The earlier central recovery used the wrong inverse pulse for this apparatus.** Karski's [walk protocol](https://quantum-technologies.iap.uni-bonn.de/assets/pdf/thesis/phd/michal-karski-phdthesis.pdf#page=199) specifies a 12 µs microwave rotation of 3π/2 and a linear 18.5 µs shift with 2 µs settling. [Equations 6.22–6.24](https://quantum-technologies.iap.uni-bonn.de/assets/pdf/thesis/phd/michal-karski-phdthesis.pdf#page=206) reverse the microwave phase, keeping the full rotation. The shift direction reverses while the difference between the two spin phases can continue accumulating. A 390 µs sequence is consistent with those times. The random walk instead uses a π/2 rotation and 400 µs extra waiting.

Keep the [paper's measured probabilities and errors](../../../../../../foundations/local_dynamics/motion_phase/data/karski.csv) and [supplement](https://arxiv.org/pdf/0907.1565#page=5). For Figure 4B the measured centre including background is 0.421319 ± 0.027597. Its two-error upper edge is 0.476513. The comparison protects 19 forward readings and the two return bins at ±6 that the ideal reference already explains.

| Change at the single earlier match out of 159,936 | Centre | Preserved |
|---|---:|---:|
| Original short inverse, 16.25 µs full pulse | 0.450810 | 21/21 |
| Change only the inverse to the documented full rotation | 0.508432 | 21/21 |
| Also use 12 µs for the full pulse | 0.530165 | 13/21 |

All three keep the old simplified motion, displacement 0.18, bias +0.015 and shared rate parameter 0.05. These are retrospective tests. Neither the old shared central failure nor any registered verdict changes. The model still needs a reason why the vibrational state should modify both rates.

## A sharper constraint five sites out

[Figure 6.6](https://quantum-technologies.iap.uni-bonn.de/assets/pdf/thesis/phd/michal-karski-phdthesis.pdf#page=207) shows the same experiment. Its 13 measured heights agree with the paper to within 0.00025 each, so count them once. The dashed thermal phase calculation is within twice the paper's digitized statistical error at every return site, with a centre of 0.424002. The solid fitted homogeneous curve misses +1 and +5. The [author's discussion](https://quantum-technologies.iap.uni-bonn.de/assets/pdf/thesis/phd/michal-karski-phdthesis.pdf#page=208) cautions that several effects act over this duration. Keep the dashed curve as a comparison pending reconstruction of its calculation.

The [previous bound](../../turn-record.md) considered a record at the turn. Extend it to phases throughout the sequence. Assume the prepared state splits equally, every subsequent spin rotation is balanced, shifts preserve spin and move exactly half a site, and detection sums spins at the true position with no selective losses.

1. The last outbound and first return moves have no intervening rotation. Their displacements cancel for each spin. The final rotation cannot affect the spin sum.
2. To reach +5 all ten other moves must point right. Only the spin at the turn is free. Two of the 2,048 routes arrive there. Each has amplitude magnitude $2^{-11/2}$.
3. Even perfectly aligned contributions give at most $4/2048 = 0.001953125$. The triangle inequality also holds for arbitrary path phases and normalized environment states along each route. Mixtures cannot raise it.

| Site +5 | Probability |
|---|---:|
| Balanced upper bound | 0.001953 |
| Measured lower edge at twice the statistical error | 0.003103 |
| Measured central value | 0.012637 ± 0.004767 |
| Dashed calculation | 0.010395 |

The bound is 2.24 reported errors below the measured value. With an arbitrary initial split and the ten later splittings balanced, the sum at ±5 is bounded by 0.00390625, below the sum of the two lower edges 0.004034. These are pointwise checks. There is no global significance calculation or correction for unreported systematic errors. [Explicit paths](edge.py) agree with a separate density matrix implementation, which also reproduces Table 6.1 for the other forward preparation. A constant phase of π/2 saturates the single-site bound.

This locates a gap between the ideal sequence as implemented and the published curve. A phase imprint that leaves all splitting magnitudes and positions unchanged cannot fill it. Misassignment, conditioning, imperfect rotations, spin changes during transport or an unmodelled operation can change the argument. Preserve the measurements while checking the apparatus and the plotted calculation independently.

## Can an unknown phase distribution save the earlier successes?

**No, within the tested pulse and dephasing settings with exact position readout.** The [completed phase study](mixture.json) allowed any static mixture of per-atom phases. At each setting the same mixture must explain every reading in the row. The threshold is 2 reported errors per reading. The interval brackets the smallest achievable worst absolute residual over the 170 full-inverse settings, including continuous phase mixtures.

| Required readings | Settings with a fit | Best worst residual |
|---|---:|---:|
| Return distribution alone | 28/170 | 2.0000 |
| Protected readings plus centre | 0/170 | 3.09041–3.09051 |
| Protected readings plus entire return | 0/170 | 3.09587–3.09594 |
| All readings with errors | 0/170 | 7.30506–7.30508 |

The return-only fits sit on the boundary. All these models put zero at −6, exactly two digitized errors below the observation. None of the ten balanced settings fits even the return alone. The 160 distinct short-inverse alternatives also fail the protected readings plus centre, with a best worst residual above 2.6408. At zero bias the two ideal rotations are equivalent up to a global sign in this model.

At the best full-inverse compromise for the centre and previous successes (−3% pulse area, no added dephasing), four signed errors expose the conflict. The return centre and the +x spin projection at −1 and −x at +1 are each high by 3.0905 errors. The +y spin projection at +1 is low by the same amount. The dual weights select those four at this setting. The two phase meshes give consistent bounds. The [spin convention](../../../../../../foundations/local_dynamics/motion_phase/study.py) and [signed examples](mixture.json) identify the readings for a regression check.

This rules out a particular way of storing an imprint, a fixed phase that follows each atom through every shift, on this apparatus grid. The next comparison allows the surroundings to evolve and exchange energy, or the image assignment to change what an observer counts. Neither conclusion extends to all models of local capacity. The fitted phase distributions have seen the return data.

## What changes when the vibration evolves?

The [first ramp reduction](ramp.json) found **no simultaneous recovery of the centre and all 21 protected readings** in the 432 blocks at 28 levels, including the retrospective search over 32 phase offsets per block. For the linear 18.5 µs ramp, 12 µs pulse and typical 115 kHz trap, the forward-only selection gives the following results. Each chosen family has two tied forward settings. The scheduler used block and phase order to break ties. Signed errors are prediction minus measurement in reported statistical errors.

| Rate varied | Centre | Centre error | +5 error | Return sites missed | Preserved | Ramsey estimate |
|---|---:|---:|---:|---|---:|---:|
| Neither | 0.33162 | −3.25 | −2.33 | −1, 0, +5 | 11/21 | 0.08559 |
| Spin, λ = 0.05 | 0.39312 | −1.02 | −0.20 | −1 | 12/21 | 0.08559 |
| Spin and axial, λ = 0.02 | 0.40544 | −0.58 | −0.97 | −1, +1, +3 | 12/21 | 0.10342 |

The shared response brings the centre and the Ramsey estimate closer. Spin alone fits more of the return. Both lose the same four protected spin measurements (3d at +1, 3c at −1, 3f at 0 and +1), among other losses. All three choose a −1.5% pulse bias and use a fitted phase offset. These changes relax the balanced-path assumptions above. None establishes a common physical rate.

The apparent improvement in the shared case carries a second condition. For its two spin inputs the model predicts 0.132% and 0.090% ground-to-first excitation, compared with 10.689% and 1.940% for ordinary axial evolution. Check the actual trap frequency, the well motion and the oscillator approximation before attributing the difference to capacity. The 115 kHz value is typical. The Ramsey marker is near 19 µs and has no extracted statistical uncertainty. Blocks 28, 40 and 46 retain the signed readings, ties, successive resolutions and channel errors. Recheck them against the 68-level study before interpreting any marginal score.

## Does the result survive refinement and image selection?

The [two final reductions](refinement-and-imaging.json) retain the original forward choices for the linear ramp at 115 kHz. At 68 levels and 256 slices the ordinary, spin and shared cases give 0.33159, 0.39308 and 0.40417 at the centre, preserving 11, 12 and 12 of 21 respectively. The shared case again misses −1, +1 and +3. Spin alone misses −1. The shared central estimate changed by less than 0.00011 between 52 and 68 levels at fixed time resolution. That difference describes this block and is not a bound on all numerical errors. No driven block at the finest resolution recovers the centre and all 21 controls at any sampled phase.

The separate image study used static phase mixtures. With the three single-image spreads from 0.142 to 0.156 sites, 35 of 225 settings can fit all 13 return bins alone. Zero of 225 fit the centre with all protected readings. These counts hold both for inclusive probabilities and after conditioning on the accepted window. The same joint test fails at all 100 additional sensitivity settings. The image study did not apply this detector to the driven ramp. A joint claim would require applying one independently calibrated detector to all readings of that evolving model.

## Independent checks on the apparatus

- [Transport excitation, chapter 4](https://quantum-technologies.iap.uni-bonn.de/assets/pdf/thesis/phd/michal-karski-phdthesis.pdf#page=143). At the old displacement the ground-to-first transition is 3.137%, any ground departure 3.188%, and a thermal change 10.183% (6.627% up and 3.556% down). Keep both spins separately. The thesis estimate near the optimum sums two ground-to-first contributions. An earlier cut on all thermal changes at 3% is a sensitivity test. It cannot be identified with the paper's excitation estimate without a matching preparation and observable.
- [Figure 5.1b](https://quantum-technologies.iap.uni-bonn.de/assets/pdf/thesis/phd/michal-karski-phdthesis.pdf#page=167). The marker near 19 µs gives about 0.1002 for the Ramsey contrast. The plotted radius of 0.0167 is graphical. No experimental uncertainty is inferred from it. Report axial, radial and static-dephasing comparisons with the actual step durations separately. A static time of 196 µs and zero extra dwell are conditional assumptions.
- [Figure 2.13 and text](https://quantum-technologies.iap.uni-bonn.de/assets/pdf/thesis/phd/michal-karski-phdthesis.pdf#page=66) give a single-image position spread of 0.149 ± 0.007 sites. [Section 4.5.3](https://quantum-technologies.iap.uni-bonn.de/assets/pdf/thesis/phd/michal-karski-phdthesis.pdf#page=155) describes distance from two images, separation cuts on the initial atoms, rejecting missing atoms and checking lattice periodicity. The image model below tests only part of that selection. Correlated errors, actual survival by position and the original shot records are unknown.

## Four parallel studies

| Study | Blocks | Question |
|---|---:|---|
| [walk-ramp](ramp.py) | 432 | Can a common spin and motional evolution preserve the forward readings and reproduce the return? |
| [walk-refine](refine.py) | 324 | Which driven results survive increases in basis size and time resolution? |
| [walk-mixture](mixture.py) | 330 | Could any static distribution of phase per shift work for all measurements together? |
| [walk-imaging](imaging.py) | 325 | How much can image assignment and the accepted window alter those conclusions? |

Each includes one further automatic reduction. The atom carries position, spin and axial motion through both legs. Two conserved radial occupations contribute phases through their thermal moments. For the ramp use mean occupations 1.2 axial and 200 per radial mode, wavelength 865.9 nm, waist 20 µm and depth 80 µK. Equations 4.30–4.31 and Fig. 4.5 motivate the two centre paths and frequency variation. Test phase alone, driven translation with changing oscillator width, a 2 µs smoothing filter, and translation with squeezing omitted. The filter is a sensitivity assumption. Keep the thesis timing with 115 kHz, 120 kHz or depth-derived frequency and a paper-based alternative with a 19 µs ramp, 120 kHz and 12.5 µs full pulse.

Compare ordinary motion with a rate factor $1/(1+λn)$ on spin alone or on spin and axial phase. This is a trial dependence on occupation. The imposed drive, depth and radial terms remain unscaled. Test λ of 0.005, 0.02, 0.035 and 0.05, fractional pulse biases of 0 and ±0.015, and 32 common phase offsets. Keep the nominal zero offsets separate. Select within each family by minimizing the worse of the Figure 1D and early-width RMS errors relative to their individual minima. Only the forward readings enter selection. Report searches using known return data separately. Preserve both inverse durations, the randomized control, other forward input, 42 spin readings and all 13 return bins. One missing error stays unscored.

The pilot showed that adding levels can move probabilities by about 0.02. Compare (levels, time slices) of (12,64), (20,64), (20,128), (28,128) and on every driven block (36,128), (52,128), (52,256), (68,256). Differences at successive resolutions are numerical diagnostics. A pass close to an edge needs an explicit stability check.

The phase studies use one distribution for all channels in each test. Compare the 21 protected readings plus centre, all returns, protected plus all returns, and all 75 readings with errors. Minimize the maximum absolute residual in statistical errors. Sample 32 phases to recover harmonics through order 12. Check the optimized weights by direct propagation. A dual trigonometric polynomial bounds the continuous minimum from below using a second-derivative correction for mesh spacing and a numerical guard of 1e−8. The 256 and 1,024 meshes check sensitivity. Only phase is continuous. Pulse bias and spin dephasing remain discrete. Fitted weights demonstrate feasibility only.

For imaging use the long inverse and the 1,024 mesh. Convolve with two independent Gaussian position errors, retain leakage outside each panel, and compare inclusive probabilities with window-normalized probabilities. Use the same accepted total for spin projections and their parent. With predicted counts C, survival S, observation p and error e, test $|E[(C-pS)/e]|+2(1-E[S])≤2$ and replay the actual conditional residual. Keep the reported spread separate from wider sensitivity cases. Trial drifts of ±0.04 sites are assumptions. The result cannot establish an instrumental correction without independent calibration.

## Evidence and collection

The [thesis PDF](https://quantum-technologies.iap.uni-bonn.de/assets/pdf/thesis/phd/michal-karski-phdthesis.pdf) has SHA-256 `6db91b0bc0fd99baeac4b435f97c90fc663d9884a82c5af3e319bd6610ddf7b0`. Vector extracts from PDF pages 207 and 167 are in [figure66.txt](figure66.txt) and [ramsey-marker.svg.txt](ramsey-marker.svg.txt). [Protocol code](protocol.py) converts the graphics coordinates to values. For Figure 6.6 the ordinate runs from 5721.015625 at zero to 7528.476562 at 0.5. The second vertex of each of the 13 bar paths gives its height. The last two paths are the overlaid curves.

The [manifest](studies.json) lists six successful checks and four studies. The first path check `075907c10fc54a39af977097e0e0ac81` at `5bac464` exposed loss of precision in the small positive Gaussian tail. Evaluating both tails via the negative argument fixed the symmetry test. Collect on the controller from the project root. Retain the full signed panels and the input hashes.

```sh
python3 -S -m rip_queue.client studies
manifest=gravity/material_universality/exchange_clock/capacity/progression/transport/studies.json
for score in $(jq -r '.studies[].score' "$manifest")
do
    python3 -S -m rip_queue.client status "$score"
    python3 -S -m rip_queue.client fetch "$score"
done
```

Fetch only completed scores. For exact replays use the recorded revisions with the shared scheduler. Keep the four earlier S2 studies and their [combined review](../review.json) separate.
