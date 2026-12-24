# Why one reflected pulse dominates the timing discrepancy

**18 December 2026** · [Protocol, experimental inputs and pinned jobs](README.md) · [Cheng et al.](https://arxiv.org/abs/2409.07731)

Three studies finished, with 268 jobs including their reductions. They test how a forward evolution becomes a reported pulse time. An early reflected maximum can occur when the leading and trailing parts of the incident pulse interfere differently with the reradiated field. The model advances the internal state in order. The receiver compares the locations of features in two different waveforms. A negative displacement of a fitted centre does not count negative elapsed time in the source. These data still discriminate sharply between quantitative predictions.

## The receiver changes the interpretation

The [receiver calculation](../results/receiver.json) applies each readout to both maps. The target is the measured S7d map. S7e is the authors’ simulation. Times below are differences of Gaussian centres on the same 41 traces. The voltage column uses the whole waveform.

| Prediction | Clean timing RMS (ns) | Mean magnitude with noise (ns RMS) | Clean voltage RMS (nV) | Mean magnitude with noise (nV RMS) |
|---|---:|---:|---:|---:|
| Linear | 65.75 | 61.50 | 0.05838 | 0.05492 |
| Finite population | 58.57 | 53.74 | 0.05831 | 0.05483 |
| Authors’ S7e | 8.46 | 6.25 | 0.06028 | 0.05603 |

Voltage RMS slightly favours the finite calculation, while timing RMS strongly favours S7e. Both observables must survive a common calibration. Retain the [earlier 55.24 ns test](README.md#completed-waveform-comparison) under its own calibration. Replacing independent noise by a spectrum estimated from the reference residual changes coverage of the finite model from 3 to 39 of 41 for the energy centroid and from 15 to 38 for the time of the smoothed peak. That residual can include distortion. The 5th to 95th percentile intervals are conditional simulations, with no independent measurement of the noise covariance.

## A discrepancy away from the cancellation

In the [two-cooldown study](../results/cooldown.json) each row tests 4,096 common sampling directions before applying the loss constraints. The two box sizes share the directions. Model times below are voltage maxima.

| Device 1 setting | Rate box in printed widths | Accepted | Peak range (ns) | Inside one printed measurement width | Inside two |
|---|---:|---:|---:|---:|---:|
| 7.799 GHz, +18 ± 1 ns | 1 | 3,715 | +21.884 to +23.385 | 0 | 0 |
| Same | 2 | 3,728 | +21.235 to +24.241 | 0 | 0 |
| 7.6057 GHz, −14 ± 4 ns | 1 | 3,907 | −24.343 to −13.623 | 1,982 | 3,645 |
| Same | 2 | 3,912 | −33.682 to −10.195 | 2,137 | 3,047 |

As a separate readout check, Gaussian fits give +17.42 ns and −14.81 ns on the measured traces. The corresponding simulated curves from the paper give +17.76 and −15.16 ns. The finite population calculation gives +22.36 and −18.53 ns before receiver noise, then +22.36 and −18.49 ns using the mean magnitude. The positive discrepancy persists under both readouts.

No sampled setting fixes the positive peak, even at twice the printed measurement width. This is a finite search. In the first cooldown, adding a linear background phase to the constant background at the 6 MHz cut for spectrum 0 improves wing RMS from 4.16° to 1.89° but worsens reserved slope RMS from 6.57 to 17.56 ns. Keep the 23 first-cooldown and 13 second-cooldown bias readings separate. There is no basis here for assigning the first background to the second experiment.

## One calibration from both magnitude and phase

The [joint study](../results/joint-pulse.json) uses reflection magnitude and three phase cuts, with no pulse times in the fit. The primary power offset is −0.170906 dB. The table gives timing RMS against 41 centres and against 26 reported shifts, overlapping readouts of the experiment. Residuals are measured minus predicted. Row 24 is zero-based, near −139.136 dBm. The measured Gaussian centre there is about −295 ns and the authors’ simulation gives about −343 ns.

| Probe | Forward law | RMS, 41 (ns) | Median absolute error, 41 (ns) | RMS, 26 (ns) | Row 24 (ns) | Row 25 (ns) |
|---|---|---:|---:|---:|---:|---:|
| Reference | Linear | 109.27 | 8.57 | 140.82 | +691.31 | −5.89 |
| Reference | Weak coherences | 109.86 | 8.57 | 141.55 | +695.00 | −5.18 |
| Reference | Conserved population | 100.72 | 7.72 | 130.34 | +636.83 | −19.93 |
| Printed | Linear | 109.27 | 8.57 | 140.82 | +691.31 | −5.89 |
| Printed | Weak coherences | 51.75 | 8.57 | 68.94 | +312.93 | −4.93 |
| Printed | Conserved population | 97.48 | 7.87 | 126.37 | +616.03 | −25.12 |

Each probe has 30 eligible calibrations. Halving the time step moves the checked centres by at most 0.00284 ns. Omitting the orange phase cut changes the offset to −0.203290 dB and the reference population RMS to 17.79 ns. This is a sensitivity test. Keep all phase cuts and all pulse measurements in the primary score.

## Follow-up and first check

The [branch comparison](../pulse_branches.py) runs [247 jobs](https://scheduler.invalid/?study=9a5e5af82c5445829dc8996aafaf5acd#studies) at `cbae7dc09335f2ba0afae6b0899df8269582a64a`. Pilot `99d882fc4cb94728acbecb4f533a3106` passed two tests. The study keeps the original magnitude and joint calibrations, plus 121 offsets from −0.30 to +0.30 dB by 0.005 dB at each probe. Compare the original Gaussian, the lowest residual from three starting points, and the energy centroid. Apply the same rule to the experiment, S7e and each model. Check the five sensitive traces at half step, the full waveform RMS and the two neighbouring powers. Do not select an offset by the smallest timing error.

In [block 1](../results/primary-branch.json), the reference population calculation with clean readout puts 97.50% of the squared timing error in row 24. A competing Gaussian is 2,115 ns away but fits the voltage worse. Three starts change the prediction from −931.827 to −931.822 ns. The centroid still misses the corresponding measured centroid by +402.91 ns. This weakens a simple optimizer explanation at this setting. The starts do not certify a global minimum. The full scan below tests both explanations.

```sh
python3 -S -m rip_queue.client studies 9a5e5af82c5445829dc8996aafaf5acd
python3 -S -m rip_queue.client fetch 770327dccd60438e940eccb332fb9dec
```

The trend comparison is in `files["branches.json"].data.trends`. The extracted reports in this directory’s sibling `results/` retain each run ID, source revision, original numerical data and parent digests where applicable. Fetch the full receipts by ID through the scheduler.

## What the 247-job scan resolved

The [complete reduction](../results/branches.json) includes all 246 power and probe settings. For the reference probe with conserved population, before noise, the following are adjacent offsets chosen to illustrate the largest jump of each Gaussian procedure. The first three numerical columns show measured minus predicted times for row 24. Voltage RMS covers the full set of traces.

| Offset (dB) | Original Gaussian (ns) | Best of three starts (ns) | Energy centroid (ns) | Voltage RMS (nV) |
|---:|---:|---:|---:|---:|
| −0.190 | +212.05 | +664.29 | +317.07 | 0.072317 |
| −0.185 | +657.08 | +657.08 | +341.04 | 0.072228 |
| −0.290 | −404.04 | −1333.68 | −280.50 | 0.074348 |
| −0.285 | −380.44 | −380.44 | −250.63 | 0.074235 |

At the first pair the original fit jumps by 445.03 ns. Three starts reduce that change to 7.21 ns. But at the second pair the procedure with three starts jumps by 953.24 ns. There the competing centres differ by about 930 and 959 ns, with voltage fit errors separated by only 0.000241 and 0.000045 nV respectively. The energy centroid’s largest adjacent change on this entire curve is 31.78 ns. The largest shift under time-step halving on the checked traces is 0.00334 ns or less for all three readouts on this curve.

The fitting procedure can switch between different centres of a distorted reflected pulse. This accounts for a strong dependence on power at some settings. At the primary power it leaves the timing discrepancy intact. The authors’ simulated map gives 8.45 ns RMS with either Gaussian procedure and 45.73 ns with the centroid. The primary population model gives 100.72, 100.72 and 74.64 ns, respectively. A smoother statistic alone cannot validate a mechanism. Retain the full signed trace comparison alongside the timing results and seek independent calibration of power, phase and the published extraction code before interpreting another fitted shift.
