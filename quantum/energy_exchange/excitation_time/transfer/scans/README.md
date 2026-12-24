# How much of the microwave timing discrepancy comes from the detector?

**18 December 2026** · [Previous test](../README.md) · [Measured and simulated traces](../results/voltage.json) · [Input checks](../results/graph-input.json)

The detector matters most where reflection is weak. In one measured trace a Gaussian fit with a fitted floor gives −295 ns and the peak after smoothing gives −536 ns. Both use the same samples. The plotted value is −279 ± 271 ns. At that setting the finite-drive calculation gives −571 ns with the same smoothing, yet its Gaussian centre is −645 ns. Agreement for one way of extracting a time does not ensure the model predicts the whole signal.

## What was measured

[Cheng et al.](https://doi.org/10.1103/fkzb-fxv4) report a reflected microwave envelope measured against a reference with a far-detuned atom. Their [v1 supplement](https://arxiv.org/pdf/2409.07731v1) includes the observed voltage map in S7d and a separate theoretical map in S7e. Both contain 41 powers with 5,981 samples per row. The 26 pink shifts in Fig. 3e are a subset of the same acquisition. Keep the 15 other waveforms without inventing published shifts.

The original maps are colour-quantised. The [input check](../scan_input.py) recovers each level from the embedded scale. All samples match one of its 99 colours exactly. The red, orange and purple line cuts of Fig. 3f identify rows 37, 23 and 0 independently. Their RMS voltage differences are 0.0103, 0.0103 and 0.0104 nV. A one-sample registration change slightly reduces these differences. All reported predictions retain the original graph axes. The map contains no individual shots or uncertainty covariance.

**Unit correction.** Both Fig. 2f and Fig. 3f label the ordinate in nV. Two old output labels incorrectly said mV. Those historical values were used as ratios. The new absolute drive uses peak voltage on a 50 Ω line with P = V²/(2 × 50 Ω), consistent with the separate S6 reflection minimum at 24.3 nV and −142.3 dBm. The fitted reference amplitude and the nominal −162.3 dBm probe are separate alternatives. In an early Device 1 trial the Rabi rate was left in Hz in an MHz calculation. Discard trial `8816590ca29545df8274ed151d4785a7`. The repaired run checks that 10 nV gives 2.0185 MHz at 7.799 GHz.

## Completed waveform comparison

The [voltage study](../voltage.py) calculates the incident pulse from the green reference. The measured map, the authors’ map and all candidate waveforms use the same time window, Gaussian fit with free background, and fitted reference for subtraction. The fitted Gaussian centre on the measured data agrees with all 26 printed directions, with a median absolute difference of 3.14 ns and an RMS difference of 11.05 ns. A Gaussian constrained to zero background gives 19.26 ns RMS. The energy centroid gives 45.59 ns and the maximum after Gaussian smoothing of width 0.12 times the incident width gives 77.89 ns. These are exploratory checks of possible detector rules. The authors’ actual extraction code was unavailable.

| Source for comparison to S7d | Gaussian-centre RMS, all 41 (ns) | Voltage RMS, all 41 (nV) |
|---|---:|---:|
| Authors’ S7e simulation | 8.45 | 0.0603 |
| Forward linear response, plotted powers | 73.35 | 0.0691 |
| Linear response, magnitude calibration | 64.01 | 0.0687 |
| Finite population, magnitude calibration and printed probe | 55.24 | 0.0701 |
| Finite population, magnitude calibration and reference voltage | 57.38 | 0.0696 |

These scores compare two matched Gaussian fits, one to a calculation and one to the observed pulses. The earlier 60.16 ns result compares predicted maxima with 26 published shifts at Fig. 3e powers. Keep both protocols. The offset of +0.04841 dB came from reflection magnitudes alone. The comparison with a continuous spectral calculation remains in the evidence. The authors’ simulation establishes an important reproduction target for Hajduch’s implementation. Detector choice alone leaves a large gap.

## Completed studies and decisions

[Read the three results and the cancellation test](results.md). All 268 jobs in these three studies completed. The separate 42-job voltage baseline above remains in force.

* **Device 1** uses only first-cooldown phase wings to predict the central phase and slope for that cooldown. Compare the 23 first-cooldown spectral points and all 13 second-cooldown pulse shifts to the respective S3 markers. Preserve the differences between marker frequencies, including duplicates. Nearest and interpolated rates are two sensitivity tests. The two measured pulse widths bracket alternative input choices for the other settings. The second-cooldown population law propagates a complex coherence and an excited fraction forward from zero. The probes come from the reference voltages. Sample radiative rate, coherence decay, residual detuning and the split of excess loss into population relaxation and dephasing at one and two printed widths. A corrected trial gives +22.60 ns at 7.799 GHz against +18 ± 1 ns. Retain the old +22.15 ns weak result. The first cooldown cannot supply a missing second-cooldown background phase.
* **Receiver** estimates a noise level from the strong part of the reference. With two independent Gaussian quadratures the measured amplitude has a Rice distribution. Test white noise and the spectrum of the reference residual, using 512 draws per setting and mode. Retain zero-noise, ensemble mean, observed and simulated controls on the same measurement operators. Use these as conditional sensitivity intervals. The reference residual includes possible distortion. These are not new observations or estimates of the paper’s reported error bars.
* **Joint fit** compares the linear dynamics, the three printed coherence equations with ground population fixed at one, and a population-conserving three-level variant. The latter two assume γ₂₁ = γ₁₀ + γ₂₀. Calibrate only on Fig. 3e magnitudes and Fig. 3c phase cuts. The central comparisons are blocks 1 and 40 with fixed table rates, zero detuning, all three cuts, and a single fitted power offset. Compare one mean squared modulus residual plus one mean squared phase residual in radians, with their equal weighting an explicit choice. Additional runs omit phase cuts, vary the rate box, allow probe detuning within one or two printed frequency widths and control detuning up to half a spectral bin. The scan records violations of independent loss constraints and excludes them from the aggregate ranges. All held pulse shifts remain in each comparison. The four step-halving checks cover the strongest pump, both weak-reflection cases and a weak pump. The best setting after inspecting timing cannot be credited as a forecast.

## Scheduler handoff

| Study | ID | Pinned source | Automatic reduction |
|---|---|---|---|
| signed-voltage, 42 completed | `acd9bf9b844d4d54916d31146d27b10e` | `1909d1ec3e4575cb1dd8bcee119e9b509022e3d1` | `36c796536d60430bb386151aca417184` |
| signed-cooldown, 102 jobs | `a4af719effcf49a48848d37db78b0359` | `7b214aa18de24ac240e489f672a60085323d2c38` | `41573e4e24304bd6bf12c273064ab6d7` |
| signed-receiver, 87 jobs | `0341d36a5b9b42248d593232aef3ef49` | `6501fbd160e9a0788a7a3008057d5bce1823b80b` | `bc8e5f5ebac34a42871c0f11e687d2b7` |
| signed-joint-pulse, 79 jobs | `acf5ed046a1f4da3a64e0814ebdab197` | `387f8b67bda9cb1eaf6d0aaecc217be149415145` | `f78f8816b9724f9aa930aaf2f1e9ad7d` |

Input audit `f3afc388403640a78ea0ba67190d8eb8` used `1b753db860b378c3af0502d2ce28a4d0aee40440`. Verified preview IDs, in study order, were `6197487bac114b88bd0e7345bfd6cedd`, `8d43fbb6af39410ba8e347c673dfd637`, `a27b49ca38624883bb27edb3a0a463d4` and `6089a1e8c0084f8e9af8689e74da90b5`. The previews run the regression tests via the respective recipe with `--param block=test`. Use the shared scheduler exclusively.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies a4af719effcf49a48848d37db78b0359
python3 -S -m rip_queue.client studies 0341d36a5b9b42248d593232aef3ef49
python3 -S -m rip_queue.client studies acf5ed046a1f4da3a64e0814ebdab197
python3 -S -m rip_queue.client fetch 41573e4e24304bd6bf12c273064ab6d7
python3 -S -m rip_queue.client fetch bc8e5f5ebac34a42871c0f11e687d2b7
python3 -S -m rip_queue.client fetch f78f8816b9724f9aa930aaf2f1e9ad7d
```

### Figure inputs

From the [source archive](https://arxiv.org/src/2409.07731v1) extract FigS7.pdf, Fig2.pdf and Fig3.pdf. Use `qpdf --show-object=28 --filtered-stream-data FigS7.pdf | gzip -n > s7-28.rgb.gz` for the measurement and repeat with 29 for the authors’ calculation and 30 for the colour scale. The table files preserve PDF rectangle commands from object 14 of the main figures, in drawing order. Fig. 2c,d supply phase and slope in orange and red, Fig. 2e the black reflection markers, and Fig. 3d,c the slope and phase in orange, cyan and red. Use the existing [S3, reference and time markers](../data/README.md). Code, receipt hashes and residuals are kept with the study. No simulation output is counted as a measurement.
