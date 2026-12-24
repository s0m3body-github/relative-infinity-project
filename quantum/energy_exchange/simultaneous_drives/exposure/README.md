# Does equal microwave exposure predict the same spin-frequency shift?

Before spectroscopy, Undseth and colleagues applied a 16 GHz microwave pulse to the six silicon spins at 20 mK. We used the fixed-duration amplitude sweep on each spin to predict its frequency shifts in a separate fixed-amplitude duration sweep. With each sweep referenced to its own zero-pulse measurement, the prediction misses **144 shifts by 557.6 kHz RMS**. Zero shift gives **680.4 kHz** and a response to peak voltage alone gives **607.8 kHz**. Repeating the comparison with the points and common frequency reference in the published plot gives **68.3 kHz RMS** over 138 settings. At that reference the control errors are 645.4 and 193.6 kHz. Programmed exposure predicts much of the frequency change. The remaining differences exceed the conditional spectral uncertainties in both reductions. [Frozen protocol](protocol.md) · [Published Fig. 3](https://journals.aps.org/prx/pdf/10.1103/PhysRevX.13.041015#page=5) · [Public notebooks and HDF5 measurements](https://zenodo.org/records/8233351)

![Six measured duration sweeps and the amplitude forecasts, with both frequency references and the points omitted from the published plot](six_spins.png)

## What is the forecast?

The generator amplitude A ranged from 0 to 500 mV at fixed duration 2 µs. A second sweep ranged from 0 to 12.5 µs at 200 mV. Each shot was followed by a 500 µs wait. The experiment measures resonance after the pulse, with the mixing chamber at 20 mK. The nominal exposure A²t is common to both sweeps and all 24 nonzero duration settings per spin fall inside the amplitude calibration. The electric field at the quantum well and the heat absorbed there were not directly measured. [Measurement protocol and chip readout](https://doi.org/10.1103/PhysRevX.13.041015)

We recovered 276 spectra containing 13,800 frequency bins. One bin has zero selected shots. The six pairs of files contain separate amplitude and duration sweeps. Q1 and Q2's amplitude files also supply the 20 mK curves in the [earlier temperature study](../temperature/README.md). Every shift uses the [same resonant Rabi line fit](../temperature/extract.py) with selected-shot binomial uncertainties and inflation for excess line-shape scatter. Q3 and Q4 use indirect readout through neighboring spins. The amplitude calibration linearly interpolates between adjacent measured centres in A²t. The peak-voltage control uses the 200 mV amplitude setting at every nonzero duration. The duration data supply their own zero frequency before any nonzero setting is scored. [HDF5 identifiers and hashes](data/sources.json) · [Extracted bins](data/spectra.csv.gz) · [Resonance fits](data/centers.csv)

| Spin | Mean signed error with own zeros (kHz) | RMS with own zeros (kHz) | RMS with published selection and reference (kHz) | Amplitude zero minus duration zero (kHz) |
| --- | ---: | ---: | ---: | ---: |
| Q1 | +67.9 | 72.1 | 69.6 | −2.7 |
| Q2 | −187.6 | 189.1 | 41.5 | +153.5 |
| Q3 | −191.2 | 203.1 | 69.5 | +178.2 |
| Q4 | +1,159.9 | 1,164.9 | 61.6 | −1,125.5 |
| Q5 | −159.8 | 178.1 | 90.2 | +204.0 |
| Q6 | +74.9 | 628.3 | 67.8 | +50.6 |

Errors are prediction minus measurement. Hajduch and standard spectroscopy with the same assumed exposure response give identical signed errors. The material assumption under test is that one programmed exposure variable transfers between protocols. In the archived primary score it improves on zero for five spins and on the peak-voltage control for four. [Live calculations and per-setting predictions](records.py)

## Why does the frequency reference matter?

The authors' Fig. 3 notebook subtracts the duration run's zero from both curves. Their difference at a given exposure therefore compares absolute resonance centres. The notebook leaves out Q4's amplitude zero, the Q4 duration setting at index 14 and Q6 duration indices 20–24. The Q4 amplitude zero lies **1.125 MHz below** the duration zero. In Q6's last five duration spectra the fitted centre is strongly dependent on the line shape. Preserving every setting gives 501.5 kHz RMS with Gaussian lines in place of Rabi lines. On the paper's selection Gaussian and Rabi lines give **68.8 and 68.3 kHz** respectively. Restricting to the five spins with both plotted zeros, retaining the plotted durations and using each run's own zero gives **155.0 kHz RMS on 115 settings**. The different estimators answer different questions about the reference frequency. [Authors' Fig. 3 notebook](https://zenodo.org/records/8233351) · [Point selection and covariance calculation](records.py)

One exact exposure match avoids interpolation. A 500 mV pulse for 2 µs and a 200 mV pulse for 12.5 µs both give 0.500 V²µs. On Q5 the first resonance centre exceeds the second by **153.3 ± 15.6 kHz**, or 158.1 ± 17.2 kHz with Gaussian lines. The two measured zero-pulse frequencies differ by +204.0 kHz. Referencing each sweep to its own zero gives a signed shift difference of **−50.7 ± 27.1 kHz**. Both endpoints appear in the published plot. These errors are conditional on the spectral fit. [Endpoint measurements](data/centers.csv)

For each spin the residual covariance includes the reuse of neighboring amplitude settings and the two sweep-wide zeros. With the common display reference that zero cancels from the difference. Under conditional Gaussian centre errors the full forecast gives χ² = 33,327 on 144 settings. The published selection and common reference give χ² = 2,722 on 138 settings. The tests condition on the piecewise-linear response between measured settings. As an independent check on interpolation, omitting one interior amplitude setting at a time in the tested exposure range gives **31.2 kHz RMS**. Changes in the apparatus baseline, pulse-history effects and line-shape error are competing explanations for the excess scatter. Testing the proposed preparation-dependent spectator phase still requires matched quadratures on the neighboring spin under four driver preparations. [Preparation and readout derivation](../temperature/README.md#a-signed-phase-test-at-matched-microwave-exposure)

The raw-shot analysis compares two exactly matched nonzero exposures in each sweep, cancels constant run offsets and examines drift with acquisition order. [Six-spin shot reconstruction](drift/README.md)

## Reproduction

The live case uses standard Python. Refitting the bundled spectra uses the [parent study's scientific Python environment](../temperature/requirements.txt). For an independent extraction from the source HDF5 files, place the twelve files listed in the [manifest](data/sources.json) in a directory and pass it to the extract module with `--source`.

```sh
python3 -S -m simulator check --case spin-pulse-exposure --table
python3 -m quantum.energy_exchange.simultaneous_drives.exposure.extract --refit-bins quantum/energy_exchange/simultaneous_drives/exposure/data/spectra.csv.gz --out build/spin-exposure/refit
python3 -m quantum.energy_exchange.simultaneous_drives.exposure.figure --out build/spin-exposure/six_spins.png
```
