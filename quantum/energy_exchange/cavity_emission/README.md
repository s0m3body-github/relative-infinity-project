# Does the three-cavity exchange predict the emission lifetime?

**Research handoff, 1 December 2026.** The quantum dots at the center of the device in Pellegrino et al. lived **1.14 ± 0.03 ns** at a reported detuning of −0.08 THz. Calibrated at −0.28 THz, the finite Hajduch calculation and a conventional coupled-mode calculation both predict **0.96048 ns**. The signed residual for each is **−0.17952 ns**. This measurement is now a live failing test at the paper's nominal detunings. The earlier three-cavity frequency test uses a different apparatus. [Pellegrino et al., Figs. 3–4](https://pure.tue.nl/ws/files/96758550/1.5026803.pdf) · [Earlier exchange derivation and spectrum](../../../foundations/finite_math/matrix_membrane/dynamics.md#what-the-middle-cavity-measures)

## What goes into the test

Two heating lasers tuned the frequencies of the outer cavities. They excited the quantum dots with a pulse, filtered the emitted light at the middle optical mode, and inferred lifetimes from photon arrival times. Each input below has one role. [Experiment and readout, pp. 161110-3–4](https://pure.tue.nl/ws/files/96758550/1.5026803.pdf)

| Published input | Use |
| --- | --- |
| Left and right couplings, 0.046 ± 0.001 and 0.053 ± 0.001 THz | Fixed by separate two-mode measurements with the third mode detuned |
| Left, center and right linewidths, 0.047, 0.034 and 0.053 THz | Calculate the loss of the middle optical mode |
| Opposite tuning slopes, magnitude ratio 1.03 | Convert nominal detuning to the two outer frequencies, assuming they cross at the central cavity frequency |
| Leaky-mode lifetime, 2.45 ± 0.10 ns | Shared background decay rate |
| Far lifetime, 0.61 ± 0.02 ns at −0.28 THz | Sole calibration of the cavity-emission scale |
| Near lifetime, 1.14 ± 0.03 ns at −0.08 THz | Held-out observation |

Both calculations use the central cavity's share of the mode divided by its mode-weighted linewidth to transfer the excess decay rate between settings. Hajduch constructs the two local exchange terms and encloses the middle eigenvalue by rational bisection. The standard reference solves the conventional three-mode characteristic cubic and obtains the mode weights from its spectral projector. One shared leakage rate is subtracted at the far setting and restored to predict the near lifetime. [Calculations and inputs](pellegrino.py)

The test asks for agreement within two combined errors. Treating the quoted lifetime and coupling errors as independent gives 0.02758 ns for the prediction and 0.04075 ns after including the target lifetime error. The common leakage input enters the propagation once. This comparison conditions on the reported linewidths, tuning slopes and detuning origin. The lifetime data give a near-to-far excess-rate ratio of 0.3810 ± 0.0264 against 0.5141 predicted. Moving the detuning axis by +15 and +20 GHz gives 0.4081 and 0.3691. These shifts quantify sensitivity and have no independent calibration in this study. [Executable measurement test](../../../simulator/measurement_tests.py)

## Where to resume

1. Reconstruct the relation between heater power and the outer-cavity frequencies from the measured spectral peaks in Fig. 3a. Its left axis gives heater power. The paper derives the right-hand detuning axis from its model. Keep the dashed model curves out of the calibration data. Estimate the crossing, tuning slopes and their joint uncertainty, and record how precisely the lifetime settings can be associated with that sweep.
2. Freeze the spectral calibration and the far-lifetime normalization. Use them to predict the other resolved decay records in Fig. 4b, retaining the shared calibration uncertainty and signed residuals for both models. Fig. 4a and 4b reuse decay data. The authors report that the central lifetime could not be isolated at zero detuning. Keep the nominal case available alongside any independently recalibrated result. [Experimental figures and limitations](https://pure.tue.nl/ws/files/96758550/1.5026803.pdf)

## Reproduction

Run from the project root. The first command is the live physical test and currently fails. The JSON command returns the two signed residuals and their difference. The last two commands reproduce the sensitivity study and check the calculation and calibration split.

~~~sh
python3 -S -m unittest simulator.measurement_tests.PublishedMeasurements.test_pellegrino_cavity_lifetime
python3 -S -m simulator check --case pellegrino-cavity-lifetime --json
python3 -S -m quantum.energy_exchange.cavity_emission.pellegrino
python3 -S -m unittest simulator.test_cavity_emission
~~~
