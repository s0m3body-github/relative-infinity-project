# Which measurements does the new calibration lose?

**18 December 2026** · [Frozen choices and earlier failures](followup.md) · [Results and signed residuals](data/precision-and-return.json) · [Scheduler manifest](followup.json)

The four precision studies and joint caesium study finished on Brain, D1 and D2. Each clock evaluation verified 405 input jobs and the caesium evaluation verified 495. The five evaluations add up to 2,120 jobs including their reductions. The separate [microwave study](../../../../quantum/energy_exchange/excitation_time/transfer/scans/results.md) is complete. Both rounding studies are still in progress at this writing.

## First priority is agreement wherever the calibrated reference succeeds

The [14 December register](../../../../synthesis/counterexamples/README.md#first-priority-for-research) lists five open whole cases, 32 open components and 12 open calibration entries. Keep the original errors, acceptance rules and joint passes. None of the follow-ups closes a registered reference-only gap. In particular the [registered caesium reversal](../../../../simulator/measurement-results.csv) scores the central return, where the original local walk and its ideal reference both miss.

Two distinctions matter when choosing the next registered work.

* **Open detector readings.** At 54.4 eV and 100° the [optical reference](../../../../quantum/electron_current/collision_light/response/material_channels/README.md) passes the 2s + 2p intensity, while Kingston passes the ratio. Each misses the other's observable. Both [finite targets](../../../../quantum/electron_current/collision_light/response/distorted_return/README.md#what-the-solver-and-phase-tests-exclude) miss both readings for all 4,096 archived or direct sector choices per target. Keep the two separate criteria, the passing 20° 2s count and the 50 eV controls when testing a change to the collision dynamics.
* **A potential replacement to verify.** The original universal-clock shadow is too large for the VLTI prior. The [later alternating continuum calculation](../../../../synthesis/relativity/parity/results.md) passes both Sgr A* intervals and the conditional M87 comparison. Verify its material assumptions and absorbing interior under the original protocol before crediting a replacement. Preserve the exponential failure.

The [new comparison](readout_priority.py) asks how often a change spoils a previously successful prediction. It uses two reported widths per point, with one width as a sensitivity check. These thresholds extend the central-return diagnostic to individual bins retrospectively. They leave the original panel RMS scores and the formal tests unchanged. The [full table](data/readout-priority.json) gives model minus observation for each prediction and preserves the unscored points. Correlations, common calibration and multiple comparisons prevent treating counts as independent detections.

### The caesium calibration loses seven successes outside the fit

On the 63 forward position and spin readings in [Karski et al.](https://arxiv.org/pdf/0907.1565), one has no resolved error. The ideal reference and the original local scattering agree to within 10⁻¹⁰ in probability. They are within two statistical errors on 19 readings. The joint choice keeps 11 of those and loses eight. One loss was in the position histogram used to choose the parameters. The other seven were outside the calibration. The two successful outer bins of the reversal are preserved in all four conventions. These are the same two measurements each time.

| Lost reading | Observed probability | Ideal and original local | Joint |
|---|---:|---:|---:|
| 1D site 0, training | 0.114121 ± 0.010979 | 0.125000 | 0.145277 |
| 1G site −2, randomized walk | 0.076859 ± 0.009810 | 0.093750 | 0.115065 |
| 1G site 0 | 0.346141 ± 0.020701 | 0.312500 | 0.268201 |
| 1G site +3 | 0.012421 ± 0.003959 | 0.015625 | 0.031351 |
| 3f site −1, −x | 0.118659 ± 0.013034 | 0.101563 | 0.088114 |
| 3f site 0 | 0.050000 ± 0.008474 | 0.062500 | 0.072639 |
| 3f site +1 | 0.042878 ± 0.007834 | 0.039063 | 0.059935 |
| 3e site +1, +y | 0.137749 ± 0.013461 | 0.132812 | 0.093460 |

There is a specific implementation test here. The randomized control 1G sets both record probabilities to one in [the forward rule](tagloss.py). Only the rotation offset survives from the three calibrated parameters. Resetting that offset to zero restores all six original 1G successes, while the central return then misses. The forward calibration with nominal rotation still loses the centres of 1D and 3f. Reflection combined with the spin rotation described below makes the central −x probability exactly half the forward central probability. These two loss indicators constrain the same state through different observations.

### Can another setting preserve all the successes?

**No setting in the archived grid does both.** The [intersection calculation](preserve_walk.py) checked all 495 input hashes against the original reduction and used all 36,135 combinations without a training cut. For each reversal it retained the 19 forward successes above and the two successful outer reversal bins. The measured central reversal is 0.421319 ± 0.027597, with a two-error upper edge of 0.476513. The 30 settings that preserve all 21 successes predict at least 0.735116 to displayed precision. Removing the two training controls still leaves only 30, with no central recovery.

| Inverse | Settings recovering centre | Best number kept out of 21 among those settings | Minimum return keeping all 21 | Settings satisfying both |
|---|---:|---:|---:|---:|
| Reverse offset, record before | 7,220 | 17 | 0.735116 | 0 |
| Reverse offset, record after | 7,838 | 17 | 0.761861 | 0 |
| Keep offset, record before | 4,309 | 17 | 0.735116 | 0 |
| Keep offset, record after | 4,757 | 17 | 0.761861 | 0 |

Two central readings outside the calibration already expose the problem. Keep the centre of the randomized walk (1G) and the centre of the −x spin projection (3f). Each alone allows a recovered central return. Together they exclude it under every inverse convention tested. The [full results](data/preserve-walk.json) retain the other conflicting pairs. Using one statistical error throughout also gives zero joint solutions with that rule's own set of reference successes.

**Decision.** Preserve the original local control. The joint fit cannot replace it on the strength of the reversal alone. This is a finite search and a retrospective sensitivity test. It excludes the sampled choices for the stated preparation and observation rules. It does not establish a continuous exclusion or identify which physical mechanism is responsible. A useful next test would derive the rotation offset from independent pulse measurements and distinguish errors during reversal from errors that also act on the forward walk. Freeze the forward controls before assessing the return.

The [next check](turn-record.md) keeps the successful forward readings, and bounds what any spin-independent position record at the turn can do. A worked example can match the centre. The whole class falls short at site +5.

### Seven microwave discrepancies persist away from the ambiguous pulse

In [Cheng et al.](https://arxiv.org/abs/2409.07731), a Gaussian fit to the authors’ simulated Device 1 trace gives +17.76 ns at 7.799 GHz. The reported shift is +18 ± 1 ns. The finite-population implementation gives +22.36 ns with either the clean or mean noisy readout. At 7.6057 GHz the three values are −15.16, −14 ± 4 and −18.53 ns respectively for the clean calculation. Keep this second point as a two-width control. The original [peak timing study](../../../../quantum/energy_exchange/excitation_time/transfer/scans/results.md) is a separate readout.

For Device 2, use the same original Gaussian fit on the simulated traces from the paper and the finite-population calculation, with power calibrated from magnitude and phase alone. Of 26 reported delays, four have unresolved graphical widths. The paper simulation is inside two plotted widths on 19 of the other 22. The implementation keeps 11 and loses eight. It succeeds on two where the paper simulation misses and both miss one. The eight losses are rows 33, 32, 29, 24, 20, 19, 18 and 13. Both probe strengths and both power calibrations retain the seven losses outside row 24. Keep row 24 and its alternative reductions. For example, at row 13 the report gives +23.22 ± 1.26 ns, the simulation gives +24.29 ns and the implementation gives +8.99 ns.

These are checks against a published simulation using digitized measurements. The finite-population calculation itself uses conventional driven dynamics. Reproducing the published detector response and calibration comes before assigning any difference to a proposed fundamental law.

## Which records carry a small clock shift?

We retained the four choices selected at 32 bits. The [test](depth.py) compares resting and moving clock responses and normalized fall with the unrounded calculation of **the same dynamics**. It requires a maximum absolute error of 0.01 for each quantity, positive responses, norm error at most 0.01, and no wraps or invalid readings. The old grid used four field amplitudes down to 2⁻²². The new fifth amplitude, 2⁻²⁶, is sixteen times weaker. Both rules for how the potential affects the clock use identical preparation and scoring conventions within each comparison.

| Storage and interaction | Old grid at 40 bits | New field error at 36 bits | At 40 bits | At 44 bits |
|---|---|---:|---:|---:|
| Single record, mixing | Pass | 0.40772 | 0.02363 | 0.001238 |
| Single record, scalar phase | Pass | 1.70501 | 0.05621 | 0.005111 |
| Split record, mixing | Pass | 0.01940 | 0.00466 | 0.001129 |
| Split record, scalar phase | Pass | 0.01938 | 0.00485 | 0.000884 |

At 36 bits none of the four frozen choices passed the old or extended grid. At 40 bits only the two split choices passed the extended grid. At 44 bits all four passed it. The separate re-selection on training cases gives the same pass flags. In the single scalar case it selects circular instead of paired. At 40 bits its new-field error is 0.03913. These budgets are the precision parameter in the code. A single real amplitude has four additional range and sign bits, and the two split words share that same total. This is a finite grid of resolutions and preparations, with externally supplied arithmetic and initial data.

The main error was the resting clock's response to a small change in field. Even the single-record mixing choice at 40 bits has a much smaller 0.00109 fall error in the new field. At the two stronger training fields it is also more accurate than the split version. Changing how the small response is recorded helps most when it would be lost in the background.

**The decisive control is the gain.** The balanced split uses an independently prepared zero-field carrier and scales the response by the supplied field amplitude. With the same division of storage and fixed gain 1/64 instead, the two 40-bit errors at 2⁻²⁶ are 1.141 and 1.096. The successful arithmetic has access to a scale that a physical region would have to obtain. The 44-bit single-record passes also remove any argument that splitting is indispensable on this grid. These are numerical results. They establish neither a physical bit count nor agreement with a measured gravitational signal.

The next discriminating calculation would require the gain to come from past local inputs alone. Charge any scale bits against the same budget, include quiet starts, changes of sign and unannounced reductions in field, and keep both the supplied-gain and single-record controls. Check the original readings before awarding an improvement.

## Can one forward calibration predict the reversal?

The [joint analysis](joint_tags.py) searched 36,135 combinations. One choice minimized the worse relative degradation in the six-step position histogram and early widths. The spin and site record probabilities were 0.075 and 0.16, and the rotation offset was +0.075 rad. The worse score was 2.031 times the corresponding single-target minimum. No return or spin data selected this point. It is a retrospective check since those data were already known.

The measured central return is 0.421319 ± 0.027597 with background included. The neighbouring site −1 has 0.094033 ± 0.013023. Signed differences below are model minus data divided by the bin's reported statistical error.

| Inverse convention | Central return | Centre difference | Site −1 prediction | Site −1 difference |
|---|---:|---:|---:|---:|
| Reverse offset, record before | 0.41128 | −0.36 | 0.15945 | +5.02 |
| Reverse offset, record after | 0.44345 | +0.80 | 0.16112 | +5.15 |
| Keep offset, record before | 0.37034 | −1.85 | 0.18261 | +6.80 |
| Keep offset, record after | 0.40152 | −0.72 | 0.18482 | +6.97 |

All four central predictions are within two quoted statistical errors. All four overpopulate site −1. The central result also depends on calibration. With the 0.03 site cap, reversing the offset and recording before gives 0.50030. At nominal rotation it gives 0.71780. The cap is an excitation-based sensitivity assumption. The [ideal coherent reference](../../../../foundations/local_dynamics/motion_phase/results/predictions.csv) returns 1 centrally and zero in both neighbours.

### A parameter-independent check of the spin readout

In the [implemented channel](tagloss.py), reflect the site index and apply the spin rotation J(a,b) = (b,−a). The prepared spin (1,i) is an eigenvector of J. Every real coin rotation commutes with J, exchanging spins reverses each shift, and the tag probabilities depend only on whether the indices agree. The combined transformation therefore leaves the density operator unchanged at every step. This applies to both inverse timings and offset conventions. Any position measurement summed over spin is symmetric, as are the two spin projections along y, since their projectors commute with J.

[Karski et al., Fig. 3A(b)](https://arxiv.org/pdf/0907.1565#page=4) is the −y projection. Its [digitized measurements](../../../../foundations/local_dynamics/motion_phase/data/karski.csv) give 0.102277 ± 0.011539 at −1 and 0.036748 ± 0.006979 at +1. The joint choice predicts 0.054589 at both, with signed differences −4.13 and +2.56 in statistical error units. Any common value would need to move up for the first bin and down for the second to get inside both two-error intervals. No adjustment of these three parameters can do that. The ideal reference gives 0.007813 at both sites and also misses. In the reversal histogram alone the two neighbours have overlapping two-error intervals. The stronger symmetry test comes from the spin data.

This is a diagnostic of the symmetric preparation, propagation and detector together. The authors report long acquisition times and imperfect consistency between independently taken spin and position data in the [supplement, Eq. 9](https://arxiv.org/pdf/0907.1565#page=6). Individual statistical bars do not give the joint covariance or all systematic uncertainties. No observations were merged or discarded. Check independently constrained preparation phase, unequal transport and detector response against all six spin panels before introducing another loss parameter. Preserve the earlier fixed-loss failures and the ideal reference.

## Evidence

The shared scheduler ran `priority-readouts` as `bfb1a9cfc85c4de3897967f56515a560` at `f12d99841384b296d86f1442850e6ed5bd200de4`. Its inputs are the [position and spin predictions](../../../../foundations/local_dynamics/motion_phase/results/predictions.csv), the joint caesium evaluation, the [receiver comparison](../../../../quantum/energy_exchange/excitation_time/transfer/results/receiver.json) and the [branch scan](../../../../quantum/energy_exchange/excitation_time/transfer/results/branches.json). The primary Device 2 calibration is key 1, with key 124 for the printed probe. Keys 0 and 123 omit phase in the power calibration.

Brain D2 completed `preserve-walk` as `f78f5ac07e0f4619a7e842f0c87e0754` at `f765fa72727f8a1acbabea9dbfd8faed379c70ab`. To inspect both original receipts and replay the grid intersection through the scheduler, run from the project root

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client fetch bfb1a9cfc85c4de3897967f56515a560
python3 -S -m rip_queue.client fetch f78f5ac07e0f4619a7e842f0c87e0754
archive=gravity/material_universality/exchange_clock/capacity/data/precision-and-return.json
python3 -S -m rip_queue.client submit preserve-walk --revision f765fa72727f8a1acbabea9dbfd8faed379c70ab \
  $(jq -r '.["capacity-joint-tags"].report.inputs | keys[] | "--after " + .' "$archive")
```

The [archived extract](data/precision-and-return.json) stores all clock choices and flags, all caesium selections including the old grid and site cap, signed readout residuals, verified result hashes and parent hashes. The full verified reports include the per-setting clock records and complete forward score grid. Fetch by the evaluation IDs in the [manifest](followup.json) using the [collection commands](followup.md#eight-scheduled-studies). No registered physical law has changed.
