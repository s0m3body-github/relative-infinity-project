# Which part of a mechanical response transfers to another measurement?

Three experiments trace different steps from gravity through motion to the measured signal. A biased membrane changes a microwave frequency. A moving tungsten beam gravitationally excites a titanium beam. A capacitive gravimeter follows terrestrial tides. Each comparison below fixes its calibration on one part of its own record. The retrospective tests use different devices, measurands and physical references.

![Measured microwave frequency, gravitationally driven beam amplitude and phase, and the later Glasgow gravity time series](comparisons.png)

## Electrical loading and microwave frequency

Depellette et al. mounted a gold sphere on a silicon nitride membrane above patterned electrodes. A gate voltage displaced the membrane. In the cryogenic device they read its mechanical resonance near 1.66 kHz from a microwave sideband and its cavity resonance near 5.05 GHz with a vector network analyzer. Figure 6 in the authors' preprint displays both shifts. The room-temperature vibrometer run used another device. At cryogenic temperature the authors inferred a 915 nm gap using a voltage-division factor taken from the room-temperature analysis. The quoted displacement sensitivity of 0.55 MHz/nm was fitted to the cavity shift. [Published study](https://doi.org/10.1063/5.0318944) · [Authors' preprint, Fig. 6 and Eqs. 1–3, 10](https://arxiv.org/abs/2512.19191v2)

The [marker table](membrane.csv) preserves 79 mechanical and 84 cavity markers and their order within four plotted passes. The cavity panel spans 41 integer biases from −20 to +20 V. The mechanical panel has **40 distinct biases**, with −9 V absent and some single-pass readings. The authors provide raw data on request. We used the centers of the published colored vector markers and the labeled axes. We excluded the black fitted curves. The quantity compared is the mean plotted shift at each shared setting, allowing different numbers of readings per channel. Passes share a device and bias history. The median peak-to-peak spread among repeated nonzero settings is 1.65 Hz mechanically and 0.40 MHz electrically. These are descriptive spreads. Pointwise calibration uncertainties and cross-channel covariance are unavailable.

**A test with voltage eliminated.** Let x be the static deflection toward the electrode, d the unbiased gap and k the mechanical stiffness. Assume a single linear spring, a constant voltage division, inverse-square electrostatic force F and stable equilibrium. Then kx = F and dF/dx = 2F/(d−x). For small motion about that equilibrium, the squared frequency ratio is

    (fm/f*)² = 1 − 2x/(d−x),     x/d = h/(2+h),     h = 1 − (fm/f*)².

We use f* = 1660 Hz and fm = f* + the plotted mechanical shift. The weak difference between the zero-voltage reading and the maximum makes f* an approximate unsoftened reference. A linear microwave displacement response predicts a cavity shift b − (Gd)x/d. A free offset b absorbs the reference used in plotting. Only Gd and b are fitted on the training polarity. The opposite polarity supplies mechanical inputs and reserved cavity targets. Zero volts is excluded from both fits and scores. Both split directions reuse the same experiment.

| Model for cavity shift | Train negative, test 20 positive settings, RMS MHz | Train positive, test 19 negative settings, RMS MHz |
| --- | ---: | ---: |
| Gap fraction from mechanical resonance | 3.072 | 4.439 |
| Linear in mechanical shift | 3.122 | 4.679 |
| Offset and squared gate voltage | 1.851 | 1.849 |
| Full quadratic in voltage, three coefficients | 1.025 | 2.957 |
| Training mean | 6.729 | 7.508 |

The fitted products Gd are 443 and 565 MHz respectively. The mechanical model predicts minus observed mean errors of +2.68 and −3.94 MHz. An endpoint check removes the fitted displacement sensitivity. Relative to the zero-voltage means, the mechanical readings imply x(+20 V)/x(−20 V) after baseline subtraction of **0.682**. The corresponding ratio of observed microwave shifts is **0.892**. Both outer biases soften the mechanics and lower the cavity frequency. The magnitude carries a polarity dependence that the single transfer calibration misses. Even after accounting for the extra flexibility of a full quadratic, the two-coefficient squared-voltage control beats the two-coefficient displacement model in both directions. This result constrains the combined assumptions about electrostatics, mechanics and readout. Charge offsets, drift, spatial participation and nonlinear readout are possible explanations. The two panels alone cannot identify one. The bias is electrical and no external gravitational gradient was varied.

## A moving gravitational source and a measured mechanical mode

Brack et al. drove a metre-long tungsten beam in bending, suspended a titanium beam in a separate vacuum chamber and measured both with laser vibrometers. At its bending resonance near 42.65 Hz the detector has a large mechanical response. The authors' Fig. 4 workbook supplies a fitted detector-to-transmitter velocity amplitude ratio and relative phase for each of 18 runs at eight center separations. We retain the supplied per-run uncertainties and their full apparatus prediction in the [run table](beams.csv). The shared separation scale, Q, calibrations and possible mechanical coupling limit independence. [Published experiment](https://doi.org/10.1038/s41567-022-01642-8) · [Authors' measurement archive](https://doi.org/10.3929/ethz-b-000533207)

Calibrate the mean amplitude on the six runs at 59 mm. Predict all twelve runs at seven other separations from 65 to 120 mm. For an ideal long line of mass density λ the transverse acceleration is 2Gλ/d. A small source displacement therefore supplies a drive proportional to displacement/d². The corresponding point-mass derivative scales as displacement/d³. These are limiting shapes at fixed drive frequency and detector susceptibility. The common scale is measured at 59 mm. This exercise gives a prediction conditional on calibration and does not infer G.

| Transfer from 59 mm | Amplitude RMS, parts per billion of transmitter velocity | Phase RMS, degrees |
| --- | ---: | ---: |
| Extended line, resonant phase −90° | 0.291 | 7.84 |
| Point source, resonant phase −90° | 9.411 | 7.84 |
| Extended line, fixed measured phase | 0.292 | 4.16 |
| Constant in-phase component plus inverse-square quadrature | 0.600 | 4.96 |
| Authors' apparatus amplitude and resonant phase | 0.721 | 7.84 |

The calibrated line predicts the spatial amplitude dependence with small residuals. The authors' apparatus calculation provides an absolute comparison with its own assumptions about the moving masses and mode shapes. Calibrating on the first three chronological 59 mm runs gives 0.289 parts per billion for the line and 9.351 for the point source on the same twelve tests. The phase is a separate observable. All eighteen reported phases lag beyond −90°, including −103.56° at 120 mm. The fitted phase errors in the workbook span 0.073–0.375°. The authors discuss residual motion of the detector chamber. A constant in-phase contribution fixed at the nearest distance fails to recover the full phase dependence. Neither a propagation delay nor a new gravitational interaction can be identified from this residual. [Apparatus and systematic effects](https://arxiv.org/abs/2201.03420)

## Nineteen days of local gravity with a capacitive readout

Prasad et al. used capacitive comb electrodes to read the vertical motion of a suspended silicon proof mass in Glasgow. Its resonance was 7.35 Hz. Well below resonance the ideal displacement per unit acceleration is 1/(2π × 7.35 Hz)². A 100 µGal change corresponds to about **0.47 nm** of motion in this reduction. The sensor measures local effective gravity relative to its ground support. This observable differs from the gradient across the centimetre-scale, freely falling capacitor pair. [Experiment and processing](https://doi.org/10.1038/s41598-022-16881-1)

The Glasgow workbook contains **306,377 timestamped pairs** of processed sensor output and synthetic tide. We used the workbook dates, extending from the evening of 4 April into the morning of 24 April 2019. The catalog describes collection through 23 April. Each [hourly record](glasgow_hourly.csv) preserves the number of samples and the means of both channels. The two partial end hours are omitted from scoring by requiring at least 600 samples per hour. The remaining 468 hours form a contiguous series. [University of Glasgow data, A. Prasad, CC BY 4.0](https://researchdata.gla.ac.uk/1556/)

**A celestial prediction calculated separately.** For the site at 55.87189° N, 4.29162° W and elevation 23.5 m, compute the Sun and Moon positions using ERFA epv00 and moon98 and rotate them to Earth-fixed axes with c2t06a. For each body take the Newtonian acceleration at the site minus its value at Earth's center, projected on local down. Average six equally spaced midpoint evaluations per hour. We used WGS84, TT−UTC = 69.184 s, UT1 ≈ UTC, TT as the epv00 time argument and zero polar motion. The inputs are listed in the [implementation](tides.py). This is a rigid-Earth differential-force model. Elastic Earth response and ocean loading can change the amplitude and phase. The single fitted gain also includes the sensor calibration and has no unique interpretation as a material constant. [IAU SOFA routines](https://www.iausofa.org/current-software)

The workbook time column lacks a timezone label. Before inspecting the later sensor record, the calculation selects between UTC and British Summer Time using only the **earlier synthetic tide**. The early correlations with the rigid prediction are 0.9986 for UTC and 0.9564 for summer time. Use UTC throughout, with no fitted phase shift. Estimate one gain and offset on 218 hourly means before 14 April. Predict all 250 subsequent full hours with both fixed.

| Predictor | Early gain | Later correlation | Later RMS error, µGal | Later mean predicted minus observed, µGal |
| --- | ---: | ---: | ---: | ---: |
| Rigid Earth, computed Sun and Moon | 1.1321 | 0.9379 | 15.69 | −0.05 |
| Authors' archived synthetic tide | 0.9988 | 0.9443 | 14.87 | 0.00 |
| Constant early mean | — | — | 45.91 | −7.98 |

Across the ten complete later calendar days, the rigid prediction has daily RMS errors from 7.79 to 23.18 µGal. The full hourly sensor-to-archive correlation is 0.9503. The paper reports 0.975 after its 20 µHz filtering and discusses a 15.4 min lag. A scan at whole-hour offsets peaks at zero in both time windows and lacks resolution for that reported lag. Our calendar-hour means and the authors' filtered series are different readouts.

**Dependence of the evidence.** The authors regressed roughly two-day segments against three temperature channels, two servo outputs, tilt, theoretical tides and cubic drift, then stitched them. They report a calibration near 7.83 ± 0.54 µGal/µV. Their published synthetic signal also includes ocean loading. The workbook supplies the processed sensor and synthetic channels. It lacks the raw voltage and environmental channels needed to repeat that regression with a tide-blind calibration. Withholding dates here tests prediction of a released product. Its preprocessing already used tidal information, including in the later period. The 250 hourly residuals also share temporal correlations. [Published methods](https://doi.org/10.1038/s41598-022-16881-1)

## What this establishes for Hajduch

A single mechanical mode gives a concrete candidate for the information a region must communicate. Let its displacement field be qψ(r), with q in metres and ψ dimensionless. The generalized force from a body acceleration is the spatial integral of ρψ·δg. Divide by the modal mass ∫ρ|ψ|² and apply the oscillator response at the actual drive frequency. A readout then needs the signed change of its signal per unit q. This construction already follows from ordinary mechanics. A frequency measurement fixes a stiffness-to-mass ratio. A tidal prediction additionally requires how the spatial force loads that mode and how the chosen reference is supported.

The beam measurements discriminate strongly between two spatial reductions at fixed electrical or optical readout. The membrane shows a limit to reusing one inferred displacement sensitivity across preparations. Glasgow shows how far a celestial forcing model transfers through one supported sensor. These are separate empirical checks. The sign of the gravitational shift of the original capacitor-pair beat remains open for a real device. Deciding that sign requires the signed overlap of a known differential load with its mechanical mode and the microwave frequency response of that same device. [Original tidal-coupler derivation](../tidal_coupler/README.md)

## Reproduction

From the project root, use Python with NumPy for the laboratory results, pyerfa for the celestial calculation and Matplotlib for the figure. The existing Sirius study environment includes the latter packages. The optional source reduction uses Poppler pdftocairo and openpyxl. Scores are ordinary floating-point measurement statistics.

```sh
python3 -m gravity.quantum_exchange.measured_response.analyse --output build/measured-response/laboratory.csv
build/sirius/env/bin/python -m gravity.quantum_exchange.measured_response.tides --output build/measured-response/tides.csv
build/sirius/env/bin/python -m gravity.quantum_exchange.measured_response.figure build/measured-response/laboratory.csv build/measured-response/tides.csv build/measured-response/comparisons.png
```

To regenerate the input reductions, download the [membrane preprint v2](https://arxiv.org/pdf/2512.19191v2), the [Brack Fig. 4 workbook](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41567-022-01642-8/MediaObjects/41567_2022_1642_MOESM2_ESM.xlsx) and the [Prasad workbook](https://researchdata.gla.ac.uk/1556/1/Dataset_1556.xlsx) into build/measured-response as membrane.pdf, beams.xlsx and glasgow.xlsx. These commands verify each input's SHA-256 digest. The laboratory output gives signed model-minus-observation residuals for every scored setting. The gravity output retains both astronomical comparisons with timestamps.

```sh
python3 -m gravity.quantum_exchange.measured_response.extract build/measured-response/membrane.pdf build/measured-response/beams.xlsx build/measured-response
python3 -m gravity.quantum_exchange.measured_response.tides --workbook build/measured-response/glasgow.xlsx --hourly build/measured-response/glasgow_hourly.csv
```
