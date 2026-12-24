# What changes when the microwave frequency moves?

At resonance, five real variables determine the driven diamond spin for each nitrogen orientation. Detuning couples these to three additional phase variables. For the previous experiment's calibrated controls, keeping the five-variable answer at a 0.5 MHz offset gives a maximum population error of **0.02320** over its sampled 800 ns window. The leading quadratic correction reduces that error to **0.00241**. These numbers compare two calculations. Two other diamond experiments supply the measured tests below. [Resonant subsystem and its calibration](../README.md)

The clearest empirical result uses only differences between independently set microwave frequencies. In a diamond ensemble, carriers 0.8 MHz apart reach a full cycle of relative phase at **1.25 µs**. Forecasting the upper-carrier waveform from the lower carrier gave RMS error **319**, against **400** from the intervening carrier. Removing a measured late-wait background strengthened the difference across all eight coil settings. By 3.74 µs, a prediction of zero residual fringe was as accurate as either transfer. All fluorescence errors are in the authors’ apparatus units. [Childress et al., experimental section and Fig. 7](https://doi.org/10.1103/zcdm-5qq3) · [Measured frequency and coil settings](https://doi.org/10.5683/SP3/DRTLGW)

## Five coordinates with memory, or eight with a local update

Use the prior basis (|0⟩, iB, D), where B and D are the bright and dark superpositions of the outer electronic states. Write the density matrix as R+iY. Its real part R is symmetric and has fixed trace. Y is real antisymmetric. In frequency units the common detuning δ multiplies the projector P = diag(0,1,1). At δ=0, the real preparation has Y=0 throughout a real-axis drive and subsequent wait with axial dephasing.

At nonzero δ, the extra term in the real equation is 2πδ[P,Y] and the extra term in the imaginary equation is −2πδ[P,R]. The sign change δ → −δ reverses Y and leaves R invariant. Survival in |0⟩ is therefore even in δ, including for a mixture of fixed nitrogen projections with the same weights. The symmetry compares equal drive amplitudes, durations, preparation, axial fields, dephasing and readout. A frequency-dependent microwave amplitude or photodiode baseline need not respect it.

One can eliminate Y exactly. In angular-frequency units write the two equations as ṙ = Lr + ΔBy and ẏ = My + ΔCr, with Δ = 2πδ. For constant controls and initial y=0 the equation for r acquires the term

    Δ² ∫₀ᵗ B exp[M(t−s)] C r(s) ds.

The five present coordinates then depend on their past. Carrying the three current components of Y gives an equivalent local update. For the earlier calibration, the full signal genuinely uses these components. At δ=0.15 MHz the three eight-dimensional population-derivative Hankel determinants are 121, 735 and 315 modulo 1009. For the mixed signal the 24-dimensional determinant is 101. At δ=1 MHz the witnesses are 222, 5, 284 and 625. A nonzero rational determinant proves that an autonomous linear realization with a linear readout of the full continuous-time curve needs at least that many states. Explicit propagation attains the bounds. At zero detuning the corresponding dimensions were five per sector and fifteen for the mixture. These exact statements concern the specified calibrated inputs and class of realizations. No count of fundamental spatial dimensions follows from this calculation. [Rational state update](../finite.py) · [Exact rank witnesses](closure.py)

There is also a finite-accuracy answer. Let u = 2π|δ|T, in MHz and µs. The absolute survival error from setting δ=0 is at most min(1,u²/3). After including the quadratic coefficient the error is at most u⁴/36. To derive these bounds, expand the detuning perturbation by repeated Duhamel integration. The Frobenius operator norm of the commutator with P is one. Both the unperturbed and full propagators contract this norm. Truncation after order k bounds the remainder by u^(k+1)/(k+1)! before multiplication by the norms of the initial state and readout. Removing I/3 from each gives a product of 2/3. All odd population coefficients vanish by conjugation. Taking k=1 and k=3 gives the two bounds. The calculation permits a fixed-axis real drive that switches strength or turns off. Arbitrary changes of the microwave phase require a new symmetry check.

| Applied offset in calculation (MHz) | Max error at zero detuning | Max error with quadratic correction |
| ---: | ---: | ---: |
| 0.05 | 0.000235 | 0.0000003 |
| 0.15 | 0.002110 | 0.000020 |
| 0.25 | 0.005851 | 0.000155 |
| 0.50 | 0.023197 | 0.002413 |
| 1.00 | 0.088899 | 0.034149 |
| 2.00 | 0.292908 | 0.346611 |

These maxima cover the 100 pulse times from 8 to 800 ns. The quadratic response comes from propagating the first two perturbation equations. It loses accuracy at large offsets. At 0.15 MHz and 800 ns the conservative quadratic error bound is 0.00898 for any allowed controls. For the full propagation the finite implementation extends the existing rational Taylor and dyadic rounding calculation to eight coordinates and adds |δ| to the generator norm bound before multiplication by 2π. Rounding the five real and three imaginary coordinates still introduces less than 4/grid Frobenius error per step. The previous termination and outward-error proof applies. An independent complex density-matrix propagation falls inside all 700 resulting intervals of width at most 10⁻⁸. [Calculation and benchmark](tolerance.py) · [Finite exact special cases](../../../../../simulator/test_diamond_detuning.py)

## Frequency sweeps on 23 crystal angles

Childress et al. drove a diamond ensemble in a resonator under zero applied coil field. Their archive contains 23 rotation settings × 40 carrier frequencies × 997 pulse durations, or **917,240 photodiode readings**. Each CSV identifies the programmed carrier independent of fluorescence. No separate measurement in this release fixes the zero-field splitting of each sweep or the delivered microwave field at every carrier. The published Figure 7b selects 2868 MHz. The model discussion uses a nominal 2870 MHz. The plotting code multiplies the inverse CSV pulse-time frequency scale by four. All pulse windows below use the original CSV labels. The comparisons pair identical pulse indices and require no conversion of that time axis. [Authors’ Fig. 7b processing](https://borealisdata.ca/api/access/datafile/996515) · [Measurement archive](https://doi.org/10.5683/SP3/DRTLGW)

We used alternating rotation settings in physical order, twelve for learning one common centre and eleven for testing. The target carriers were 2862.5 to 2866.5 MHz in 0.5 MHz steps. The mirror forecast uses the measured fluorescence at 2c−f. The invariant control uses the trace at c, linearly interpolating between measured central traces when necessary. The nine carriers and 63 pulse labels, 130 through 1990 ns, give 6,237 held-out comparisons. The 2868.25 MHz training optimum used no held-out angle and survived omission of each training angle. The calibrated number is an effective centre of the raw readout. [Split and measurement criteria](protocol.md)

| Assumed centre | Centre trace, raw RMS | Mirror, raw RMS | Centre trace, waveform RMS | Mirror, waveform RMS |
| --- | ---: | ---: | ---: | ---: |
| 2868 MHz, published display setting | 7436 | 3592 | 1189 | 1958 |
| 2870 MHz, nominal splitting | 4191 | 6841 | 1390 | 3841 |
| 2868.25 MHz, training angles | 7219 | 3408 | 1195 | 2261 |
| 2867 MHz, fitted to waveform on training angles | 5804 | 7189 | 1070 | 1269 |

Waveform RMS removes the time average independently at each angle and carrier as part of scoring. At the raw-calibrated centre the reflection improves absolute fluorescence at **all eleven** held-out angles and worsens waveform error at **all eleven**. The mean paired raw RMS improvement was 3904, with angle-to-angle standard error 257. The mean waveform deterioration was 1043, with angle-to-angle standard error 105. The angles share apparatus, so these descriptive errors give no independent experimental replication. Optimizing on time-dependent fluorescence alone selected the lower boundary of the specified centre search. Including the first 100 ns reading gave waveform RMS 1390 for the centre and 2258 for reflection. Over later labels beyond 1990 ns these values were 281 and 445. The archive has no shot-level errors for these sweeps.

At 2868 MHz we also estimated a curvature from the +1 and +2 MHz records with the intercept fixed at the centre. Across negative offsets of 0.5–2 MHz it gave raw RMS 3856 and waveform RMS 769. The invariant trace gave 6237 and 448. On the outer target window the quadratic raw RMS rose to 17,384. A locally even spin population alone cannot explain the recorded change in both fluorescence level and time dependence. Separating drive strength, spin populations, optical contrast and background requires additional controls. [Source arrays](chevrons.npz) · [Scoring code](chevrons.py)

![Held-out error at eleven crystal rotations and phase-transfer errors with a separately measured late-wait background](detuning.png)

## Does a full cycle survive in the paired-pulse records?

Between microwave tips, the phase of a coherence between |0⟩ and an outer state changes by 2πΔfτ when the drive reference shifts by Δf. The phase difference between the two outer states is independent of that common shift. At 1.25 µs the extreme carriers 2867.0 and 2867.8 MHz differ by one cycle. The 2867.4 MHz carrier is half a cycle from either. If preparation and readout by the tips transfer across carriers, the two extreme settings should give the same wait-dependent signal. This relation uses the *difference* of the programmed settings. An independent determination of the zero-field splitting is unnecessary. The finite duration of the tips can change their transfer amplitudes and phases.

We separated the three frequencies before averaging repeats, taking coil voltages from the data column. There are 64 acquisitions and eight voltages with all three carriers. The 1.5 V record contains only the lowest carrier. The original paper averaged frequencies to suppress single-quantum features. We reserved the upper carrier, used short tips from 50 to 150 ns and compared its measured pulse-duration waveform to both other carriers. We subtracted the time mean across those 21 tips for the primary test. [Three-frequency protocol](rephasing_protocol.md) · [Separate carrier records](rephasing.npz)

At 1.25 µs the primary RMS was **319 for the outer-carrier forecast and 400 for the middle carrier**, with five of eight individual voltages favouring the former. At the published example setting of 4 V the errors were **367 and 308**. Without time-mean subtraction the raw errors were 2035 and 862. Acquisition-dependent offsets therefore matter even when the frequency difference is exact.

In a follow-up check we estimated the late fluorescence independently at each carrier, coil voltage, acquisition and tip duration from 33 other waits spanning 4.01–4.97 µs. We subtracted that baseline before comparing the short-tip waveforms. The upper target’s own late-wait readings enter this reduction. Any surviving average coherence there also enters it. This additional reduction was chosen after seeing the primary comparison.

| Actual wait (µs) | Outer-carrier RMS | Middle-carrier RMS | Predict zero fringe |
| ---: | ---: | ---: | ---: |
| 0.62 | 465.7 | 401.7 | 446.2 |
| 1.25 | 129.8 | 218.5 | 276.0 |
| 1.88 | 117.9 | 117.2 | 179.1 |
| 2.51 | 75.6 | 82.3 | 123.6 |
| 3.74 | 58.7 | 63.6 | 56.7 |

After this subtraction, the outer-carrier forecast wins at all eight voltages at 1.25 µs, including 4 V. The paired RMS advantage averaged **89.0 ± 6.3** across voltage settings. Removing the estimated finite-repeat noise of each predictor from the difference in mean squared errors still favours the outer carrier by about 28,850 squared units. This correction assumes independent acquisitions at a given setting. The nominal third rephasing falls at 3.75 µs, 0.01 µs from the available wait and beyond the plotted paper window. The remaining signal there provides little discrimination. The double-quantum contribution can be common to all carriers. These data identify a timing-dependent component and leave individual coherence amplitudes unresolved. [All voltages, duration windows and repeat corrections](rephasing.py)

## Independent eight-pulse phase measurement

Vetter et al. deliberately set an offset of about 1 MHz from the zero-field splitting of a single diamond centre. Their temperature sequence refocuses the outer-state magnetic phase while retaining phase relative to |0⟩. Eight interpulse intervals give an expected frequency of about **8 MHz** when plotted against one interval. The setpoint comes from the source's protocol. An independent frequency monitor or measured uncertainty on the actual offset was unavailable here. The paper compares standard pulses, optimized pulse pairs and low-field decoupling (LDD4b). [Vetter et al., Fig. 5 and appendix B](https://doi.org/10.1103/PhysRevApplied.17.044028)

The original vector figure supplies 100 measured points per protocol. We recovered their actual x coordinates, fluorescence and plotted error-bar half lengths. The green LDD4b series has zero-length error-bar paths throughout. Its acquisition uncertainty is unavailable. The blue and orange series have positive plotted bars of unspecified confidence convention. We learned the readout offset, both sinusoidal quadratures and one exponential decay per protocol on the first 50 points. This absorbs the source's vertical offsets. The primary forecast fixes the frequency at 8 MHz. The constant control and the estimate with a free oscillation frequency also use only the first 50 readings. The full-trace frequency is a separate diagnostic. [Measured points](vetter.csv) · [Vector source](https://arxiv.org/src/2107.10537) · [Forecast](ramsey.py)

| Protocol | Late RMS, early constant | Late RMS, nominal 8 MHz | Late RMS, early frequency | Full-trace diagnostic frequency (MHz) |
| --- | ---: | ---: | ---: | ---: |
| Standard pulses | 0.0871 | 0.0336 | 0.0358 | 7.9959 ± 0.0105 |
| Optimized pulse pairs | 0.0760 | 0.0861 | 0.0361 | 8.1510 ± 0.0079 |
| LDD4b pulses | 0.0810 | 0.0609 | 0.0425 | 7.9104 ± 0.0139 |

The frequency differences are visible in the acquired records. The quoted errors describe sensitivity to omitting consecutive blocks of ten points and exclude uncertainty in the microwave reference and pulse timing. The nominal forecast misses the optimized-pair late record even against a constant. For the blue and orange protocols the nominal RMS residuals in units of their plotted bars are 4.9 and 9.9. Dividing the diagnostic frequencies by eight gives effective offsets of 0.9995, 1.0189 and 0.9888 MHz. Actual detuning, pulse response and uncompensated evolution remain confounded at this precision. These three protocols share an experiment. The separate frequency-sweep and paired-pulse data come from the Childress apparatus.

![Held-out D-Ramsey observations compared with the nominal frequency and a frequency estimated from the first half](ramsey.png)

## What is closed

For a fixed-axis spin-1 magnetic interaction, calibrated controls and axial dephasing, the finite state update, its resonance limit and its detuning error bound form a closed calculation. The rephasing at 1.25 µs gives an observable consequence of shared phase accounting without any absolute energy calibration. The frequency reflections and the eight-pulse forecasts retain measurable residuals. The measurements do not identify a universal budget law or distinguish this finite propagation from the same magnetic interaction in ordinary quantum mechanics.

## Reproduction and data

Run from the project root. The study commands use NumPy and SciPy. Plotting uses Matplotlib. The simulator replay and rank calculation use the standard library. The three simulator cases retain the signed residuals and the difference between the finite and standard predictions. The mirror fixture averages the waveform over eleven held-out angles before scoring, giving 567 readings. The study above scores each angle separately. The phase fixture uses the primary mean-centred measurement, and the eight-pulse fixture uses all three held-out protocols. The two gap cases exit 1.

```sh
python3 -S -m foundations.local_dynamics.motion_phase.diamond.detuning.closure
OPENBLAS_NUM_THREADS=1 python3 -m foundations.local_dynamics.motion_phase.diamond.detuning.tolerance
python3 -m foundations.local_dynamics.motion_phase.diamond.detuning.chevrons
python3 -m foundations.local_dynamics.motion_phase.diamond.detuning.rephasing
python3 -m foundations.local_dynamics.motion_phase.diamond.detuning.ramsey
python3 -m foundations.local_dynamics.motion_phase.diamond.detuning.reduce
python3 -m foundations.local_dynamics.motion_phase.diamond.detuning.figure
python3 -S -m unittest simulator.test_diamond_detuning
python3 -S -m simulator check --case diamond-detuning-mirror --table
python3 -S -m simulator check --case diamond-detuning-phase --table
python3 -S -m simulator check --case diamond-detuning-ramsey --table
```

The two compressed ensemble files are reductions of the measured data of Childress, Halde, Johnson, Lowther, Roy-Guay, Ruhlmann and Solyom, Borealis version 1.0, used under CC BY-SA 4.0. Their readout values and derived measurement tables retain the same license. The extraction verifies the archive checksum of each original file. The published scripts and simulation files are separate from the measured data. Vetter et al.'s measured points come from the markers and error bars of the original authors’ figure. The extractor verifies the PDF fingerprint and ignores the fitted curves. The following commands rebuild the inputs under build/. [Borealis data](https://doi.org/10.5683/SP3/DRTLGW) · [Data license](https://creativecommons.org/licenses/by-sa/4.0/) · [Vetter et al., author source](https://arxiv.org/abs/2107.10537)

```sh
mkdir -p build/diamond-detuning
python3 -m foundations.local_dynamics.motion_phase.diamond.detuning.extract chevrons build/diamond-detuning/chevrons build/diamond-detuning/chevrons.npz
python3 -m foundations.local_dynamics.motion_phase.diamond.detuning.rephasing --extract build/diamond-detuning/paired --data-out build/diamond-detuning/rephasing.npz
curl -fL https://arxiv.org/src/2107.10537 -o build/diamond-detuning/vetter.tar
tar -xf build/diamond-detuning/vetter.tar -C build/diamond-detuning D_Ramsey.pdf
python3 -m foundations.local_dynamics.motion_phase.diamond.detuning.extract vetter build/diamond-detuning/D_Ramsey.pdf build/diamond-detuning/vetter.csv
```
