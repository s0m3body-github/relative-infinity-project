# When can one receiver channel reconstruct the other?

**A known rotation lets one channel measure both components of a spin signal.** In three proton single-pulse runs, the ordinary quarter-turn formula predicted 288 withheld quadrature contrasts with an RMS error of **4.99% of the measured RMS**. Allowing a different calibrated receiver response on each run gave 5.54%. In five spin-echo runs the four saved settings behaved as two opposite pairs. A second way to see the missing component was available there. The spins precessed during the readout, and a separate pulse measured their frequency. That worked on many echoes and failed sharply when the precession approached zero. [Keller and Maly experiment](https://doi.org/10.5194/mr-2-117-2021) · [Raw acquisition v1.0](https://doi.org/10.5281/zenodo.4479048)

![Phase steps in ethanol, a withheld echo waveform, and the loss of precision near zero frequency](phase_recovery.png)

The first panel shows the phase pattern by dividing each centred measured cycle by its first complex reading. The second uses only the I samples of one reserved ethanol echo to forecast its Q samples. The third shows the factor by which noise in a single channel propagates into the inferred mean of the other channel. A frequency estimate close to zero can make the missing component effectively unobservable. [Figure calculation](figure.py)

## What was measured and withheld

Keller and Maly recorded complex proton signals at about 14.8 MHz in ethanol and ethyl crotonate. Their release preserves three single-pulse runs with 128 transients each, and five J-resolved echo runs with four transients at each of 128 delays. A separate single-pulse reference follows each echo quartet. The archived parameter files give a 200 µs dwell and a nominal receiver phase of 68.4°. We followed the authors' DNPLab storage convention, I minus i times the second stored float. The release identifies the four-step programs. Its deposited files do not give a stage-by-stage transmit and receiver phase table. We infer the **effective phases seen in the recordings**. An independent RF pickup is needed to attribute them to individual transmitter pulses. [Processing convention](https://github.com/DNPLab/DNPLab/blob/master/dnplab/io/prospa.py) · [Acquisition and file hashes](files.csv)

The primary window averages the first 32 samples, 0 to 6.2 ms from the start of acquisition. We retain all signed values. Each run supplies its own calibration. The extended analysis keeps sixteen consecutive nonoverlapping 32-sample windows and four late windows. The latter describe the measured noise scale. There are no independent shot uncertainties for each complex point. The different windows, receiver directions and estimates from the same transient share data. The splits are retrospective. The first recordings were inspected to establish the file and phase conventions. [Window means for offline replay](window_means.csv.gz) · [Binary extraction](extract.py)

## Four directions in the single-pulse runs

For each run the first eight quartets supply one complex calibration cycle from their first three settings in the primary window. The other 24 quartets are reserved. At a reserved quartet we use three readings from I alone to predict two signed half-differences in Q, and then do the converse. Write h=(X₀−X₂)/2 and k=X₁−(X₀+X₂)/2 for the input channel. With the observed quarter-turn convention the ideal predictions from I are −k and h. From Q they are k and −h. The target channel contributes **no measurement from the reserved quartet to the prediction**. Its observed contrasts are (X₀−X₂)/2 and (X₁−X₃)/2. The fourth input setting is unused. Constant offsets cancel.

| Reserved primary-window contrasts | Measured RMS | Fitted receiver error RMS | Ideal quarter-turn error RMS | Fixed-phase scalar error RMS |
|---|---:|---:|---:|---:|
| Ethanol, I predicting Q | 0.556 | 0.0340 | **0.0320** | 0.380 |
| Ethanol, Q predicting I | 0.555 | 0.0310 | **0.0286** | 0.382 |
| Crotonate 1, I predicting Q | 0.680 | 0.0397 | **0.0339** | 0.323 |
| Crotonate 1, Q predicting I | 0.682 | 0.0307 | **0.0266** | 0.319 |
| Crotonate 2, I predicting Q | 0.420 | 0.0258 | **0.0235** | 0.124 |
| Crotonate 2, Q predicting I | 0.419 | 0.0227 | **0.0216** | 0.131 |

Units are the archive’s receiver units. The fitted receiver allows a general linear response to the two spin components. The scalar competitor uses the same calibrating data and allows a signed change of amplitude along a fixed reference phase. The calibration here is an early reference cycle from the same specimen. The Parma protocol has a separate thermal state and blank. On the extended sixteen-window test the ideal rule had lower error than the fitted calibration in four of six directions. Both beat the fixed-phase scalar in all six. This result measures how much of a **new complex reading** one channel can recover. It does not derive the spin signal's magnitude from the process budget. [Signed error summaries and late windows](summary.csv) · [Three-calibration derivation](../receiver_cycle/README.md#three-calibrations-on-the-same-echoes)

## The echo has a different phase cycle

For an ideal Hahn echo the detected phase is 2φ₂−φ₁−φᵣ up to a constant and the quadrature sign convention. A refocusing π rotation at φ₂ reflects a transverse spin direction φ into 2φ₂−φ. Thus turning both transmit pulses by ψ with the receiver fixed turns the echo by ψ. Turning the refocusing pulse alone by ψ turns the echo by 2ψ. Turning the receiver along with both pulses cancels the common rotation. Even with stable hardware, a program described as four-step can therefore produce just two opposite echo directions. [Phase-pathway experiment and derivation](https://arxiv.org/abs/2202.03313)

We reserved delay indices not divisible by four, giving 96 per run. At each one, the first three acquisitions forecast the fourth. The opposite-pair hypothesis predicts that the fourth repeats the third. The quarter-turn comparator fits a complex amplitude and a constant centre to those same three acquisitions. We checked both rotation senses. Across all **32 time samples** of every reserved fourth echo, the opposite-pair RMS error was **0.110–0.120** per real component across runs. The positive quarter-turn gave **0.537–0.666**. As an internal repeat check, the first two acquisitions, also expected to match, differed by RMS **0.111–0.121**. This repeat scale includes changes between acquisitions. The measured result supports a two-direction effective echo response. Sampling one unknown projection at its two signs cannot identify an arbitrary perpendicular component. The earlier E580 example labelled “64 step” deposits a single combined 512-point complex trace. We used the separately saved Keller–Maly steps for this comparison. [Per-delay fourth-setting comparisons](wave_phase_patterns.csv) · [E580 file record](https://spinlaboratory.com/sampleData.html)

## Does the separate reference supply the missing information?

First we used each reference as a **phase axis**. At the 32 calibration delays we estimated one fixed axis for the echo, and a second model with one fitted offset relative to the changing interleaved reference. Both fits allow sign changes of the echo. The fourth echo acquisition remains outside calibration. At each reserved delay the reference chooses the better-conditioned known channel, I or Q, using only its own predicted axis. From that one echo component we forecast the other. We score both predictors against the same target. This channel choice diagnoses what could be recovered with both receiver outputs available for validation. For an apparatus with a specified single surviving channel, the results for I and Q separately are in the tables. The direct reference-axis forecast beat zero in three of five primary runs. A measured phase from a different pulse gives only a conditional calibration of the echo. [Reference-axis results](summary.csv)

Then we used the independent pulse to measure **frequency**. The highest magnitude FFT bin of the reference fixes the signed rotation per sample. No target echo quadrature enters that choice. The primary calculation retains the native 1.221 Hz bins. Across the five runs the reference peak moved through 844 to 1,362 Hz. This implements the authors’ observation of field drift as a forecast of an entirely withheld component. Their published spectral processing also included phase adjustments, windowing and construction of a two-dimensional spectrum. [Original measurements and interleaved referencing](https://doi.org/10.5194/mr-2-117-2021) · [Published phase-drift procedure](https://doi.org/10.5194/mr-2-117-2021-supplement)

Over one short window, take the signed echo to be a single complex amplitude rotating at that frequency. Form the echo from the four transients with signs +,+,−,− and divide by four. Centre the sample times t on the window midpoint. Cosine is even and sine is odd, so their sampled dot product vanishes. For I(t)=a cos(ωt)−b sin(ωt), the odd part alone determines b and predicts the **mean** of Q(t)=a sin(ωt)+b cos(ωt):

    mean Q = −mean(cos ωt) · Σ I(t)sin(ωt) / Σ sin²(ωt).

A constant offset in I cancels in this mean predictor. Fitting the even part as well predicts the entire Q waveform. That stronger forecast assumes the echo contrast has removed a constant input offset. At ω=0 two spins with the same a and opposite b give exactly the same entire I trace. At a small frequency, dividing by the small sine component amplifies errors. The model also assumes an approximately constant envelope and a common effective frequency over the window. Several proton lines contribute to each actual echo.

| 32-sample waveform on resolved, reserved delays | Delays | Measured RMS | Tracked frequency RMS error | Frequency frozen at first reference, RMS error |
|---|---:|---:|---:|---:|
| Ethanol 1 | 96 | 0.374 | **0.117** | 0.186 |
| Ethanol 2 | 95 | 0.375 | **0.129** | 0.218 |
| Crotonate 1 | 96 | 0.467 | **0.119** | 0.196 |
| Crotonate 2 | 95 | 0.460 | **0.180** | 0.198 |
| Crotonate 3 | 96 | 0.454 | **0.123** | 0.198 |

Tracking beat freezing on aggregate in **all ten fixed run/channel comparisons**, including at 16- and 64-sample window lengths. The displayed rows use the channel selected by the independent phase reference for direct comparison with the scalar analysis. Both frequency forecasts use the same time samples from that channel. Most waveform energy is at early delays. In the last 32 delays the tracked RMS was slightly worse than the frozen RMS in all three crotonate runs. Small errors on an integrated mean can also conceal a large waveform error. [Full channel and window comparison](precession_summary.csv) · [Error by delay range](by_delay.csv)

**Two unresolved delays matter.** The reference peak fell in the zero bin at ethanol 2, delay index 73, and crotonate 2, index 17. This leaves 478 resolved forecasts per fixed channel. Zero bin assignment alone cannot establish that the physical frequency was exactly zero. We interpolated the log magnitude of the three bins around each peak using only the reference. This returned a nonzero frequency at both delays. The corresponding noise gains for the mean were **241 and 537** relative to direct averaging of independent, equal-variance samples. On the reference-selected channel the signed prediction errors were **−2.25 and +54.73** receiver units. For crotonate 2 that raises the interpolated mean RMS error from 0.147 on the 95 common delays to **5.59** on all 96. This particular failure gets worse when the software produces a number for every point. A validated uncertainty on the reference frequency and the physical noise spectrum would be needed for a reliable sign near a crossing. [Frequency calculation, separate-channel forecasts and error propagation](precession.py)

We also retained the half-difference between the two echo estimates (Z₀−Z₂)/2 and (Z₁−Z₃)/2. Under equal independent replicate noise, its variance equals that of their mean. It includes differential artifacts and drift in the real instrument. On the reference-selected common delays the RMS of this repeat difference propagated through the mean forecast was 0.0069–0.0215 across runs. The corresponding actual errors were 0.0075–0.152. The release supplies one interleaved reference per delay. Neither these repeat differences nor interpolation of a single spectral peak provide a simultaneous error interval. [Retained first-window traces and differences](echo_samples.csv.gz)

## Consequence for the Parma test

The Parma spectrometer has a four-quadrant phase shifter and heterodyne quadrature detection. The ytterbium experiment used separate sources for the manipulation sequence and Hahn detection. The published apparatus specifications do not supply a pulse-by-pulse phase record of the proposed A/B run. At each of the two carriers the lab can measure the phase of each **delivered** Hahn pulse and the demodulator against a common reference, then compare the four predicted echo phases with four independently saved thermal echoes. If the receiver sees a quarter-turn and it is stable, the calibration that rotates both science and thermal echoes has a physical basis. If the response collapses into two directions, a detuned precession trace can sometimes recover the missing component, subject to the frequency, signal and noise conditions measured here. The signed molecular forecast remains open. [Parma instrument](https://doi.org/10.1063/1.2009868) · [Original ytterbium sequence](https://doi.org/10.1038/s41467-026-72390-z) · [Lab handoff](../receiver_cycle/lab_handoff.md)

## Reproduction

The file manifest pins 21 binary and parameter files by their Git blob hashes at release v1.0. The compact window means and echo traces allow offline replay. Run from the project root. Full binary extraction and frequency measurement use NumPy. The figure also needs Matplotlib. The simulator scores the numerical receiver rule and a conventional reference on identical observations. Two open cases deliberately retain their adverse results.

```sh
m=foundations.local_dynamics.motion_phase.molecular_qutrit.proton_phase
out=build/proton-phase-replay
mkdir -p "$out"
python3 -S -m "$m.study" --out "$out"
python3 -m "$m.extract" --download --root "$out/raw" --out "$out/window_means.csv.gz"
cmp "$out/window_means.csv.gz" foundations/local_dynamics/motion_phase/molecular_qutrit/proton_phase/window_means.csv.gz
python3 -m "$m.precession" --root "$out/raw" --out "$out"
cmp "$out/echo_samples.csv.gz" foundations/local_dynamics/motion_phase/molecular_qutrit/proton_phase/echo_samples.csv.gz
python3 -m "$m.figure" --out "$out/phase_recovery.png"
python3 -S -m unittest simulator.test_proton_phase_steps
python3 -S -m simulator check --case proton-phase-readout --table
python3 -S -m simulator check --case proton-echo-reference --table
python3 -S -m simulator check --case proton-echo-precession --table
```

The analysis writes per-reading signed residuals to `receiver.csv`, `fourth.csv`, `reference.csv` and `precession.csv`. The latter keeps the first-bin forecast, the refined frequency, the frozen-frequency comparison and unresolved values. [Calibration and genuinely held-out readings](study.py) · [Live simulator fixtures](fixtures.py)
