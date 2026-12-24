# When does the reflected-power prediction miss?

Nine drive strengths withheld from calibration in the Stevens experiment test the time profile of the reflected microwave energy. Using the supplement's independently specified detector acceptance reduces the RMS error of excited-minus-ground power from 0.004876 to 0.002368 photons/ns, with equal weight for each drive strength. Five of nine strengths meet the 0.0025 photons/ns target under this rule. Only three meet the target for all-run power under either rule. The interior of the pulse retains substantial residuals. Neither a change to the universal exchange law nor adoption of the alternative detector rule as the default is supported by this comparison. [Illustrated report, pp. 3–4](../Hajduch_Drive_Energy.pdf) · [Fixed comparison protocol](protocol.md) · [Primary paper and supplement](https://arxiv.org/pdf/2109.09648)

## Measurement and calibration

A common outgoing shape imposes a relation between the two measured traces at each setting. Six settings violate this relation at the original RMS target. [One-oscillator calculation and shape bound](../pulse_mode/README.md)

The observation is the rate of outgoing photons in the line, averaged across runs or conditioned on the final dispersive readout. The time origin and duration refer to the local microwave pulse sequence. In Figs. 2 and S1 the dots represent total flux at the measured output port, in photons/ns. Fig. 3b uses an integrated outgoing count with the mean incident count subtracted. The two observables share the device and calibration. Their errors cannot be combined as independent evidence.

The extractor recovered 1,284 filled marker centers from the two figures. It calibrated each vertical axis against two printed ticks, including the powers of ten, and each horizontal axis against 0 and 400 ns. Every recovered center is within 0.03 ns of a 10 ns grid point. The table retains the unrounded time for inspection. Repeated π and 1.8π panels agree at shared markers within 0.0000041 photons/ns. The scoring uses one copy of each, retaining the duplicate plots in the archive. A difference requires both selected markers at the same time. We used the 321 available unconditioned fluxes and 318 paired differences at held-out strengths. Their common acquisition, missing markers and incomplete coverage of the pulse edges limit interpretation. The paper supplies no per-marker standard errors or time covariance for these plots. [All measured centers](measurements.csv) · [Vector extraction and tick calibration](extract.py)

Only the **unconditioned π trace in Fig. S1** fixed the shared alignment. A 0.25 ns grid search over ±10 ns gave a delay of −0.75 ns, meaning model time equals the displayed time plus 0.75 ns. The calibration RMS was 0.003162 photons/ns, compared with 0.003303 at zero delay. The optimum is inside the search interval and is unchanged with 512, 1024, 2048 or 4096 standard-theory bins. This is a fitted nuisance parameter. The authors also report adjusting electrical delay for Fig. 2. We excluded the entire π setting from the primary comparison. The other nine nominal rotations span 0.4π to 2.6π. The target is one photon divided by 400 ns. This is an engineering tolerance on RMS flux at each setting, with no statistical significance assigned. [Timing scan](timing_scan.csv) · [Zero-delay diagnostic](zero_delay.csv)

## The two calculations

The finite method uses exactly the coherent incoming bins, excitation-exchange amplitudes, residual bath and readout effects of the [integrated calculation](../README.md). For bin j let ρ be its input, T the channel after summing over outgoing photon number, M the moment weighted by the *excess* outgoing count, and μ the mean incident count. Let E be the final readout effect transported back through the channels following this bin. Using the same half bath steps on both sides as in the integrated calculation gives

    flux_j(E) = [ μ + Tr(E Mρ) / Pr(final readout E) ] / δ_ns .

Here ρ is evaluated after the first bath half step and E before the last half step. The denominator is the unconditional probability weight of this effect on the final state. The backward propagation is a way of computing a conditional average given the recorded outcome. Taking E equal to the identity gives the all-run flux. Taking the two readouts separately and subtracting cancels the common incident background. The numerical grid is a choice of time resolution.

The independent circuit-QED solver propagates the driven two-level density matrix forward and the adjoint Lindblad effect backwards in time. At each midpoint it adds the incident flux to the instantaneous excess term in Stevens Eq. 6. Both solvers use the same measured line rate, Gaussian edge, pulse area convention and relaxation parameters. The reference evaluates the master equation directly. The finite model counts photons leaving each bin. Integrating the resolved excess back over a pulse reproduces the previous outcome-conditioned predictions in the engineering tests. [Time-resolved calculations](models.py) · [Consistency tests](../../../../simulator/test_pulse_traces.py)

## Held-out performance

| Observable | Main-text detector, Hajduch / standard | Acceptance detector, Hajduch / standard | Settings within target, main / acceptance |
| --- | ---: | ---: | ---: |
| All-run power | 0.015202 / 0.015202 | 0.015202 / 0.015202 | 3 / 3 of 9 |
| Excited minus ground | 0.004876 / 0.004876 | 0.002368 / 0.002368 | 4 / 5 of 9 |

Units are photons/ns. The table shows the square root of the mean of the nine within-setting mean squared errors. Both laws use 1024 bins. The largest finite–standard difference in the primary trace predictions across the archived comparisons is below 0.00000068 photons/ns. Doubling both grids changes individual predictions by up to 0.000676 photons/ns near an edge. This is a refinement check for the stated samples. It does not bound error for arbitrary waveforms. The simulator verdict uses the preselected per-setting target on both observables. The primary case remains open in both models. [Predictions and signed residuals](predictions.csv) · [Scores by rotation](by_angle.csv)

**Where the difference occurs.** Pooling the available samples within each displayed-time window gives the following finite RMS errors. The article attributes an early discrepancy to pulse-edge distortion. Only 17 held-out matched differences appear before 50 ns, with no visible centers before 30 ns. The 270 interior differences provide a separate check.

| Displayed-time window | All runs | Excited minus ground, main text | Excited minus ground, acceptance |
| --- | ---: | ---: | ---: |
| Before 50 ns | 0.008825 | 0.001176 | 0.000886 |
| 50 to below 350 ns | 0.015316 | 0.005140 | 0.002462 |
| From 350 ns | 0.013885 | 0.003886 | 0.002057 |

The residual continues after the onset. An early pulse distortion can also alter the qubit state later in the pulse, so the timing alone cannot identify its cause. A detector effect applied only when sorting outcomes has exactly zero influence on the all-run result. It therefore cannot resolve the full discrepancy. [Window scores and counts](by_window.csv)

**Sensitivity to the labeled pulse angle.** The strongest held-out drive, labeled 2.6π, dominates the all-run error. In the interior, its standard RMS is 0.04338 photons/ns. Applying −0.05π or +0.05π to the printed angle in a secondary sensitivity check gives 0.08003 and 0.00641 respectively. These offsets explore half a displayed decimal step. Neither is established as the true calibration or used in the score. Absolute carrier flux scales quadratically with the drive amplitude. An independently documented incident envelope and precise setting for each acquisition would be needed to distinguish that input from a defect in the exchange law. [Both sensitivity endpoints at every setting](angle_sensitivity.csv)

**Does the detector rule transfer?** Across the original 32 settings the acceptance rule reduces the excited-selected integrated RMS from 2.469 to 1.115 photons for the finite model and from 2.468 to 1.115 for circuit QED. It improves the held-out time contrast as well. Four contrast settings remain above target, and the integrated error exceeds the original one-photon target. The main-text rule remains the scored baseline, with the acceptance rule retained as a documented alternative. No extra angle, gain or detector coefficient was fitted to the held-out data. In particular, no time profile was published here for the 5.716π pulse with the largest integrated discrepancy. [Replayed integrated results](integrated_transfer.csv) · [Detector definitions](../README.md#what-limits-the-comparison)

## A separate experiment with a different readout

Cottet et al. (2017) measured time-dependent outgoing minus incident photon rate at 7.09 GHz. Their Fig. 2b sets the demon memory to vacuum. They generated effective temperatures by applying a preparation pulse in a specified fraction of runs. This gives a limited transfer check of a shared prediction. When two ensembles are mixed, both the finite exchange channel and the standard master equation give the same weighted average for the **unconditioned** output at every time. This remains true if the component preparation pulses have imperfect fidelity, provided the same two components are mixed across the three preparations and their population differences define the mixing fractions. [Primary experiment and thermal preparation, supplement §7](https://arxiv.org/pdf/1702.05161)

We reserved all 14 orange (0.40 K) observations and used the plotted cold (0.17 K) and hot (above 8 K) observations at the same times as inputs. With p(T) = 1/[1 + exp(hν/kT)], linear interpolation in p gives a hot weight of 0.47316 in the infinite-temperature limit, or 0.48674 at 8 K. No coefficient is fitted to the orange curve. Using the former gives **0.01845 photons/µs RMS**. All 14 predictions overlap the measured central values when the plotted endpoint and held-out error bars are propagated as intervals. The source provides limited temperature precision. The curves arise from the preparation protocol and may share records and calibration. Their close agreement checks ensemble composition without independently validating an absolute waveform or the Stevens detector rule. The two campaigns also share some authors. This pilot is recorded separately from the paired simulator cases. [Measured centers and half-widths](cottet_measurements.csv) · [Predictions with both hot-endpoint choices](cottet_transfer.csv) · [Extraction and calculation](mixture_check.py)

## Reproduction

Run from the project root. CSV replay and both solvers use the Python standard library. Regenerating marker positions needs Poppler's pdftocairo. Both extraction routines verify the original PDF by SHA-256.

```sh
python3 -S -m quantum.energy_exchange.drive_energy.traces.analyse
python3 -S -m quantum.energy_exchange.drive_energy.traces.mixture_check
python3 -S -m simulator check --case drive-power-traces --json
python3 -S -m unittest discover -s simulator -t .
```

The measured case exits with status 1 while either observable misses the target at a held-out setting. To rebuild the plotting data from the authors’ PDFs, run the following with the downloaded papers at the indicated paths.

```sh
python3 -S -m quantum.energy_exchange.drive_energy.traces.extract build/drive-energy/stevens.pdf
python3 -S -m quantum.energy_exchange.drive_energy.traces.mixture_check --pdf build/pulse-traces/cottet.pdf
```

In a Matplotlib environment run `python3 -m quantum.energy_exchange.drive_energy.traces.figure` to regenerate the two figures. Rebuild the combined PDF with the Typst command in the parent study. [Parent reproduction instructions](../README.md#reproduction)
