# Where the memory model works and where the link model breaks

21 December 2026 · [Protocol](README.md) · [Calculation record](runs.md) · [Joint comparison](joint.json) · [Source checks](sources.json)

**The most informative measurement is the stored spin after a long sequence of attempts.** At the shorter waits used during teleportation, the two leading memory models give almost identical predictions. The remaining receiver disagreement instead tracks the description of the first link, between Alice and Bob. Including the two individual link measurements prevents us from calling the receiver agreement a complete reconstruction.

The [Delft experiment](https://arxiv.org/pdf/2110.11373#page=8) measures a nuclear spin stored at Bob, two links established by optical signals, and a final state read at Alice. Use the same history through all stages. All comparisons are retrospective. A width below means the quoted observation uncertainty under the stated pooling assumptions. The two-width screen applies to each reading. Overlapping data, apparatus uncertainty and model choice preclude interpreting a pass count as a joint probability.

## What changes during storage

[Retention panel](retention.json) · [Length check](length.json) · [Alternative calibration and timing](cadence.json)

First fit the idle spin separately with and without a protective pulse. Fit one extra parameter to four active, protected transverse readings at 1, 250, 500 and 750 attempts. Keep it fixed for later readings, both longitudinal controls and the unprotected sequence. Transverse refers to X and Y, where phase coherence matters. Z measures population imbalance.

| Primary model | Protected mean absolute error, 11 later readings | Unprotected mean absolute error, all 15 | Predicted protected length after 5,000 |
|---|---:|---:|---:|
| Unchanged or best uniform slowing | 3.18 | 1.26 | 0.359 |
| Extra independent loss per attempt | 2.35 | 1.12 | 0.184 |
| Redistribute part of the existing loss | **0.87** | 1.30 | **0.346** |

The 5,000-attempt measurement is **0.407 ± 0.039**. The additive prediction is low by 5.66 widths. Its upper calibration endpoint of 0.267 still falls below the measurement band. Redistribution changes the *shape* of the decay while keeping the fitted characteristic count. This is a reduced model for phase loss. A change in the temporal correlations of phase fluctuations could also produce such a change. The data do not determine a physical processing budget.

* The primary protected fit gives a fraction of 0.825 with a wide calibration range of 0.367 to 1. The uniform slowing model chooses zero slowing. Equal slot duration makes extra time and per-attempt loss indistinguishable here.
* The ranking of the two leading laws survives the 61, 121 and 241 point grids. Under all six choices of uncertainty correlations the protected advantage is 1.48 to 2.96 widths. Under those same choices the unprotected comparison reverses by 0.18 to 0.36. The reversal also holds when training on later or interleaved **protected** readings. These are sensitivity checks on the same data. The opposite transfer depends on which inputs calibrate the model.
* Protected length at 3,500 is overpredicted by 2.64 widths. The calibration band overlaps. Four late unprotected points miss even after calibration. Noise on the three measured components can bias a short length upwards. One assumed noise model brings the four inside while worsening the protected error. Raw component covariances are needed before changing any score. Both fitted idle Z scales hit the 100,000-attempt grid edge.
* The second [apparatus and pulse comparison](https://arxiv.org/pdf/2111.09772#page=16) favours accounting for operation duration over counting identical penalties per operation. At the strongest charge cut the primary mean errors are 2.65 for fixed cost, 1.68 for elapsed time and 1.25 for squared duration. Some calibrations reverse the last two. The pulse strength and estimator also change.

## Why the receiver cannot choose between the two leading laws

[Full receiver and uncertainty comparisons](joint.json) · [150 source and detector variants](direction.json) · [Timing and readout measurements](https://arxiv.org/pdf/2110.11373#page=20)

The operational transfer averages over slots 1 through 999 before detector selection. The two leading histories give mean normalized survival 0.923451 and 0.923555 there. Holding the detector and isotropic error totals fixed, the largest difference across both source descriptions and all scored receiver outputs is **0.00128 of a reported width**, on the unconditional optical average. Looking for the difference after thousands of attempts is far more informative.

The original optical prediction for pooled X was 0.715761 against 0.752416 ± 0.017400. Varying Bob's real phase attenuation alone cannot change X under those fixed conditions. The [detector grid](direction.json) separates the other changes with the published storage history held fixed.

| Optical source, equal directional errors | X fidelity | Signed widths | Misses across the receiver |
|---|---:|---:|---|
| Original budget and rounded readout | 0.715761 | −2.107 | Conditional and unconditional X |
| Original budget, measured readout and rejection | 0.716584 | −2.059 | Conditional and unconditional X |
| Time-dependent communication qubits, rounded readout | 0.718646 | −1.941 | None |
| Time-dependent communication qubits, measured readout and rejection | 0.719479 | −1.893 | None |

Averaging the normalized communication-qubit decay curves over the shared attempt number is sufficient to cross the chosen threshold here. The timing endpoints alone each lose other readings. The average assumes equal slot weights, linear interpolation of durations and separate preparation amplitudes. The model enforces complete positivity with a maximum adjustment of 0.0000274 or less on this branch. X remains near the boundary and the apparatus errors are held fixed.

Replacing the published memory history with the protected redistribution fit preserves every receiver cut on this optical branch. Conditional mean fidelity is 0.69628 against 0.70223 ± 0.01058. Unconditional mean fidelity is 0.67657 against 0.67625 ± 0.00683. The attempt law also passes. Uniform slowing misses unconditional Y by +2.10 widths. The reports preserve six signs, the pooled axes and average, four Bell labels and the separate unconditional sweep. The conventional optical construction supplies the circuit, source and detector. This shared infrastructure limits what the agreement says about Hajduch's mechanism.

## The first link is the priority discrepancy

[Post hoc source comparison](sources.json) · [Frozen source checks](sources.py) · [Filtered two-node measurements](data/2node_fidelities_TH_filtering_7pts.csv) · [Delft data archive](https://doi.org/10.4121/16645969.v1)

We held the calibrated redistribution history, timing, detector selection and total isotropic errors fixed, then changed one source at a time. The first model uses optical parameters to construct a density matrix. The second reconstructs a Bell-diagonal state from the measured XX, YY and ZZ correlations, aligning and equally weighting both herald signs.

| Alice–Bob | Bob–Charlie | Pooled X | Bell outcome 01 | All receiver cuts |
|---|---|---:|---:|---|
| Optical | Optical | 0.71948 | 0.67733 | Pass |
| Optical | Correlations | 0.72298 | 0.67196 | Pass |
| Correlations | Optical | 0.70414 | 0.66807 | Miss |
| Correlations | Correlations | 0.70740 | 0.66290 | Miss |

Bell labels are in the archive's memory-first order. The 25 cross-checks include replacing each optical state by a Bell-diagonal state with the same correlations, restoring the measured Z populations in the correlation construction, and exchanging the two single-excitation populations. The pass pattern follows the first link throughout. The transverse correlations of that link change from 0.7460 for both optical axes to 0.6947 and 0.6926. Recovering the omitted population asymmetry is insufficient.

The next check is whether the same inputs also describe the two links themselves. The numbers below compare the **state overlaps before storage** with the reported 15 ns filtered link fidelities. The optical overlap uses the normalized, sideband-filtered density matrix entering the circuit. The archive's separate scalar helper uses a different double-excitation factor. The calculation does not duplicate the original tomography pipeline.

| Link | Reported fidelity | Optical state overlap | Correlation reconstruction |
|---|---:|---:|---:|
| Alice–Bob | 0.81537 ± 0.00201 | 0.84316 | 0.81496 |
| Bob–Charlie | 0.81704 ± 0.00188 | 0.83584 | 0.81884 |

The optical states are above both observed values. The correlation reconstruction reuses related source data, so its agreement is a consistency check. The [acquisition dates](data/observation-dates.csv) also differ. Bob–Charlie correlations list October 2020, Alice–Bob includes October 2020 and March–April 2021, and the teleportation files list March–April 2021. Dates alone cannot prove drift. Link characterization, preparation, trial selection and tomography can all change the comparison. Applying the same error twice could also depress the prediction. The quoted errors omit model and cross-run uncertainty. **No source pair in this fixed comparison accounts for both link fidelities and the full receiver.** This does not reject the experiment or a complete theory.

### Can directional errors repair outcome 01?

For the original storage history, equal timing average and measured rejection, the fine grid has 4,186 of 7,381 common direction mixtures inside all cuts for the optical case. The correlation reconstruction has 1,461 after the six signs and pooled cuts, then zero after adding the Bell labels. Grid counts describe the scan, with no probability interpretation.

[The continuous bound](joint.py) also permits different and correlated error directions at Bob and Charlie. For input i and joint error direction k, write the successful and admitted masses as n and d, with d positive. Choose the smallest corner ratio for each input as its floor c. In a mixture with weights shared by all inputs, the excess over c has nonnegative numerator and denominator at least the smallest corner d. Replace the denominator with that lower bound, average over the six signs, then maximize this linear upper bound over the nine corners. The result also respects the separate sign maxima. The regression test includes a mixture that beats every individually conditioned corner mean.

With both measured correlation reconstructions and the redistribution trajectory the upper bound is **0.667366**. The lower two-width edge for 01 is **0.669279**. The independent-loss trajectory gives 0.667359. This exclusion is specific to the stipulated timings, source representation, fixed total error rates and input-independent direction mixture. It does not extend to an arbitrary channel or apparatus uncertainty. Some early-timing alternatives survive the original grid.

## What a hidden connection would have to conceal

[Local records](records.json) · [Exact probabilities and simulated probes](probe.py)

For a hypothetical receiver with a spin and two local clock probes, a return can hide the signal in the total count while the ordered probes show opposite signed contrasts. With the illustrative X coupling +0.2 and baseline 0.5 the two spin–probe contrasts are +0.17261 and −0.17261. A different construction makes every single and pairwise distribution identical and leaves a **−0.03452** contrast in the probability of a positive three-record product. Four paired seeds give −0.03478. Balanced work gives zero exactly. No signed statistic raised a numerical flag.

This is a design constraint for a spatially silent shortcut. A remote choice made after preparation must leave the entire locally available record distribution unchanged before an ordinary message arrives. Testing clocks individually, or testing only pairs, can miss a signal. The probe coupling is assumed. The calculation provides no measured evidence of an early message, link consumption or hidden connectivity.

## Next decision

First reconstruct a common source and two explicit observations of it. Follow the [authors' data and code](https://doi.org/10.4121/16645969.v1) through the pair characterization and then through the three-node transfer. Check event weighting, optical sideband rejection, time windows, charge checks, sign conventions and which readout corrections were already applied. Seek date-matched calibration blocks. If those are unavailable, propagate a documented range of source uncertainties. Keep X and 01 as previously examined diagnostics. Reserve other windows for a frozen transfer and account for their shared events. Do not select a separate source for each reading.

For the memory mechanism compare the two pulse protocols with a single physical phase-noise model and an explicit component readout. Preserve the 3,500 and 5,000 endpoints, both transverse signs and the Z controls. This tests the strongest clue to the proposed local rule while leaving the detector reconstruction independently checkable.
