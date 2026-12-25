# Can a fibre and an intensity receiver reveal a hidden phase?

**Laboratory feasibility proposal · Relative Infinity™ · 25 December 2026**

**Decision.** Seek an optical calibration review using an existing bench. A restricted interferometer can miss the sign of a phase. A known nonlinear phase shift can reveal it. A small instrument bias can also reveal it, so the first task is to bound that bias. No equipment, outside review or laboratory time has been secured.

[Registered settings](protocols.md) · [Numerical readings, calibration extremes and cost assumptions](fibre_results.json) · [Propagation code](fibre.py) · [Separate differential solution](optic_check.py) · [More demanding Bragg proposal](lab.md)

## Apparatus

Use a coherent 1550 nm source, intensity and phase modulators, calibrated launch taps, polarization control, 100 m of highly nonlinear fibre, a stabilized 2 ns delay interferometer and two fast, gain-matched photodiodes. The [YOFC fibre specifications](https://en.yofc.com/index.php/view/3504.html) include nonlinear coefficients of at least 10 per watt-kilometre and loss up to 1.5 dB/km. Measure both on the actual spool. [Time-bin interferometry](https://journals.aps.org/prapplied/pdf/10.1103/ftlp-j83g#page=3) supplies a precedent for preparing coherent pulses and matching a delay. [McGill’s Photonic Systems Group](https://www.mcgill.ca/miam/lawrence-r-chen) works on nonlinear optical signal processing and is a possible source of technical review. No affiliation or willingness to participate is implied.

Use equal pulse shapes with Gaussian intensity standard deviation 100 ps. Randomize relative phase $+\pi/3$ or $-\pi/3$. Withhold the phase modulator setting from the readout. An independent custodian keeps the key and monitors leakage into power, spectra, triggers and polarization. Repeated copies must pass the same preparation criteria. Record both power orders, zero phase controls, dark shots and reference-only shots. Exclude no failed acquisitions from the accounting.

## Dimensional calculation

$A$ has units $\sqrt{\rm W}$, $t$ is retarded time in ps, $z$ is in km. Use the scalar envelope law in the [protocol](protocols.md), with illustrative $\gamma=10\ {\rm W^{-1}km^{-1}}$, $\beta_2=1$ ps²/km, loss 1 dB/km. The [usual Kerr phase](https://www.rp-photonics.com/effective_nonlinear_coefficient.html) in the dispersionless limit is $\gamma P(t)L_{\rm eff}$ with $L_{\rm eff}=98.8575$ m. Propagate the isolated pulses. Detect only the central overlap of the early pulse on the long path and late pulse on the short path. Normalize the difference of the two photodiode integrals by their sum. Convolve each intensity with a Gaussian of standard deviation 15 ps before integration over the central 50 ps. A measured impulse response must replace that assumption before a bench forecast.

At fixed total peak-power sum the model launches 300.795 pJ per pair or 3.008 mW average at 10 MHz. Changing the split changes the intervention without changing that input energy. Controller, laser and detection costs are additional.

| Early / late peak power (W) | Positive phase | Negative phase | Signed contrast | Maximum shift at the two tested calibration extremes |
|---|---:|---:|---:|---:|
| 0.60 / 0.60 | 0.5000 | 0.5000 | 0 | negligible |
| 0.58 / 0.62 | 0.4658 | 0.5329 | −0.0670 | 0.00376 |
| 0.30 / 0.90 | −0.0498 | 0.7736 | −0.8233 | 0.05274 |
| 0.45 / 0.75 reserved | 0.2236 | 0.7040 | −0.4804 | 0.03056 |

At 0.05 absolute error per reading, the balanced and weak settings admit common records. Both larger imbalances separate the signs. Reversing the power order reverses the contrast. Linear propagation at zero bias gives no distinction. With a phase reference shifted by $\pi/2$ even a linear receiver can distinguish the signs at balanced power. The optical example realizes the information question through conventional self-phase modulation. It does not implement the vector-wave interaction or its oscillator.

## Calibration gates before booking a test

Allocate maximum absolute contributions per normalized reading, to be demonstrated on calibration shots.

| Source | Target | Check |
|---|---:|---|
| Carrier phase, delay and interferometer bias | 0.010 | Sweep known phases, bracket test shots with equal powers, track drift |
| Nonlinearity, power and loss | 0.015 | Independently measure phase versus power, tap ratio and insertion loss |
| Bandwidth, temporal alignment and finite aperture | 0.008 | Measure the impulse and gate, vary integration width, compare the convolved trace |
| Polarization, spectral leakage and gain mismatch | 0.007 | Exchange detector channels, vary polarization and monitor nonselected bins |
| Simultaneous random uncertainty | 0.009 | Independent repeats, include drift and common-mode correlations across all decisions |
| Numerical allowance | 0.001 | Refine the measured forward model and compare independent propagation codes |

The strong-setting 0.05274 calibration excursion exceeds the **whole** 0.05 budget. Even the reserved 0.03056 exceeds its 0.015 allocation. These are two stresses, not a simultaneous worst-case envelope. A 0.10 rad offset created a spurious −0.17292 contrast at equal powers. A 100 ps response changed the strong contrast to −0.69279 and the point estimate missed one reading by about 0.09435. Keep the receiver gate and calibration independent. Check for additional chirp, stimulated scattering, pulse tails, detector saturation and arm mismatch. Conventional propagation with measured nuisance parameters must predict the same data with no adjustment to the phase key.

**Stop** if the calibration, simultaneous uncertainty or leakage tests fail. Otherwise publish a new device-specific forecast before opening the reserved data. Require the registered sign, reversal, intermediate-power transfer and calibrated bands on both readings. A split without a valid balanced control is inconclusive. The numerical separation is a useful target for instrumentation. It gives no evidence of extra dimensions.

## Cost and alternatives

For an already equipped partner the scenario in [the reduction](fibre_results.json) totals **USD 10,657–13,288**. It assumes 80 engineering hours at USD 100, USD 1,500 in supplies, 24 detector hours, eight assisted hours and one training fee. The [CUNY ASRC posted rates](https://asrc.gc.cuny.edu/facilities/photonics-facility/) supply only a proxy for the last three items, at outside academic and industrial rates. The fibre, modulator, source, reference, delay line and digitizer must already be available. Obtain itemized quotes and a bandwidth demonstration before treating this as a project budget.

Keep the extended optical clock as a second track. A spatially resolved phase and centroid comparison requires the [separate Bragg calibration](lab.md). A trapped ion remains conditional on a specific interaction with an independently measured coupling and conventional error budget.
