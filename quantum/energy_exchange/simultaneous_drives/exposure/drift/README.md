# Two exact microwave exposures measured on six spins

Four published settings on five silicon spins test whether the programmed microwave exposure alone determines the resonance shift. Differencing twice removes a separate constant frequency offset for each experimental run. The two largest discrepancies are **−207.6 ± 57.1 kHz on Q3** and **+92.8 ± 21.7 kHz on Q5**. Both signs survive a change of line shape and splitting each frequency bin into early and late repetitions. The experiment leaves run-wide drift and pulse-shape dependence entangled. [Undseth et al., Fig. 3](https://doi.org/10.1103/PhysRevX.13.041015) · [Raw HDF5 measurements and notebooks, Zenodo v2](https://zenodo.org/records/8233351) · [Parent exposure study](../README.md)

![Five spin contrasts under constant run offsets and after fitting linear scan drift on other settings. Bars give conditional one-standard-error ranges.](matched_spins.png)

## What is compared?

Let \(E=V^2t\), with \(V\) the programmed microwave amplitude. In the amplitude run the pulse lasts 2 µs and the two voltages are 250 and 500 mV. In the duration run the voltage is 200 mV and the times are 3.125 and 12.5 µs. Both produce the identical pair \(E_l=0.125\), \(E_h=0.500\) V² µs. These are exact programmed exposures. The experiment did not measure equal absorbed heat at the spins.

The observable in kHz is
\[
D=[f_A(E_h)-f_A(E_l)]-[f_T(E_h)-f_T(E_l)].
\]
If \(f_p(E)=F(E)+b_p\), both the unknown response \(F\) and each run’s zero \(b_p\) cancel algebraically. There is no interpolation, fitted gain or zero-pulse measurement in this test. Each spin can have a different function and offsets. The sign convention in the table is the observed amplitude rise minus the observed duration rise. For the zero prediction the simulator’s prediction-minus-observation has the opposite sign. These spectra were used in the earlier study, so this is a retrospective test of a more specific consequence. [Four spectra per spin and both fitted line shapes](data/fits.json) · [Live comparison](records.py)

| Spin | Rabi line, kHz | Gaussian line, kHz | Rabi repetition-block SE, kHz | First / last half, kHz |
| --- | ---: | ---: | ---: | ---: |
| Q1 | −3.7 ± 13.8 | −5.3 ± 24.1 | 28.6 | −27.5 / +21.4 |
| Q2 | +12.0 ± 15.3 | +11.9 ± 16.2 | 24.1 | +38.7 / −13.5 |
| Q3 | **−207.6 ± 57.1** | **−207.8 ± 56.8** | 57.9 | −192.8 / −235.3 |
| Q4 | −60.1 ± 32.0 | −65.8 ± 31.5 | 38.9 | −0.3 / −110.4 |
| Q5 | **+92.8 ± 21.7** | **+96.4 ± 22.8** | 34.2 | +71.9 / +111.4 |
| Q6, upper duration omitted from the paper’s plot | +1481.6 ± 20.1 | −73.9 ± 316.8 | 23.2 | +1467.3 / +1495.9 |

The five spins for which all four settings appear in the paper give \(\chi^2=35.75\) for 5 degrees of freedom under the Rabi-line conditional spectral errors, with nominal \(p=1.1\times10^{-6}\). The Gaussian result is 36.22. Replacing the Rabi uncertainties by the consecutive-block jackknife errors gives 22.86. These summaries assume independent statistical errors across the five spins. A systematic frequency change shared across runs could alter their calibration. The Q6 high-duration line has strongly model-dependent localization. Its result is retained in the data and excluded from every five-spin score. [Authors’ selection and exclusions](../README.md) · [Joint and per-spin calculations](records.py)

## Reading the sensor voltages

The twelve archived runs contain **27.6 million repetitions in 13,800 frequency bins**. Each has 2,000 raw initialization and readout voltages per bin. We inferred thresholds from the integer counts at the other scan settings, excluding both scored pulse settings from the threshold calibration. The maximum initialization voltage across the required channels must fall below the discriminator. A direct spin flip is a final voltage above threshold. The two indirect readouts on Q3 and Q4 use the exclusive-or of the paired ordinary and CNOT-assisted read bits. For each read stream, the relevant order statistics delimit the entire interval of thresholds compatible with the controls. Applying their midpoint to the raw voltages reproduces **all 13,800 selection counts and all 13,799 defined flip counts exactly**. At the one remaining Q1 bin every shot failed initialization, leaving its deposited probability undefined. [Per-stream threshold intervals and run times](data/readouts.json) · [Shot decoding](shots.py) · [Source file SHA-256 manifest](../data/sources.json)

For each of the 24 matched spectra we retained selected counts and flips for eight consecutive blocks of 250 repetitions at each of 50 probe frequencies. Pooling them reproduces every archived-spectrum fitted centre for both line shapes. We refit the first and last 1,000 repetitions and deleted each of the eight blocks in turn, combining the four independent spectral jackknife variances for the contrast. The displayed spectral errors include binomial counting variance and an excess-residual scale. The block errors describe variability with repetition position inside frequency bins. The experiment records run start and finish times and the stored pulse, frequency and repetition indices. It supplies no calibrated wall-clock time for each frequency bin. [Compact raw-shot block counts](data/shot_blocks.npz) · [Spectral and drift fits](analysis.py)

## How much can scan drift explain?

The amplitudes and durations increase along their respective stored scan axes. Under a linear dependence on scan position, the amplitude-run frequency acquires \(b_A i/20\) and the duration-run frequency \(b_T j/24\). Such drift contributes \(b_A/2-3b_T/4\) to \(D\). Even a drift confined to the duration run can mimic any single double difference if its slope is unconstrained. The two runs were performed days apart. Splitting the repetitions inside a frequency bin cannot remove this ambiguity.

For a quantitative sensitivity calculation, we used **only other plotted nonzero settings**. We interpolated the amplitude-run centres linearly in exposure and fitted their differences from the duration-run centres to an intercept and the two scan-position slopes. Both target settings from each run are removed even as interpolation anchors. The fit uses the full covariance induced by shared amplitude centres and stays inside the control exposure interval. It uses 20 duration settings for Q1–Q3 and Q5, 19 for Q4 and 18 for Q6. The estimated slope combination predicts the drift contribution at the two scored settings. We inflated its conditional covariance by the controls’ reduced chi-square wherever this exceeded one, then propagated the separate target spectral errors. [Control indices, fitted slopes and covariance calculation](analysis.py) · [All fitted parameters and diagnostics](data/fits.json)

| Spin | Predicted drift contribution, kHz | Observed minus drift, kHz | Control χ² / degrees of freedom |
| --- | ---: | ---: | ---: |
| Q1 | −7.3 ± 19.6 | +3.6 ± 24.0 | 82.5 / 17 |
| Q2 | +30.1 ± 31.3 | −18.2 ± 34.8 | 113.6 / 17 |
| Q3 | −41.2 ± 81.6 | −166.4 ± 99.6 | 60.8 / 17 |
| Q4 | −62.8 ± 55.8 | +2.8 ± 64.3 | 73.2 / 16 |
| Q5 | +202.2 ± 52.5 | −109.4 ± 56.8 | 155.7 / 17 |

On the five target contrasts this gives a descriptive sum of squared standardized residuals of **6.80**, or **6.48** with Gaussian lines. Q5 even changes sign after subtracting the inferred drift. The poor fits on the controls show the cost of the assumed linear drift and interpolated common response. A slow shift of electronics, a pulse-dependent spectrum and error of the interpolated response can each enter these numbers. The data reject the common-exposure law with constant run offsets at conditional spectral precision. They leave the physical cause of the excess unresolved. [Five-spin result and Q6 diagnostic](records.py)

## Reproduction

The live case reads bundled reductions using standard Python. Refitting the compact data uses the parent study’s scientific environment. To rebuild from voltages, use the twelve HDF5 files identified in the manifest and the parent centres for the disjoint control fits. [Dependencies](../../temperature/requirements.txt) · [Archive and file IDs](https://zenodo.org/records/8233351)

~~~sh
python3 -S -m simulator check --case spin-matched-exposure --table
python3 -m quantum.energy_exchange.simultaneous_drives.exposure.drift.shots --source build/spin-temperature --out build/spin-drift
python3 -m quantum.energy_exchange.simultaneous_drives.exposure.drift.analysis --data build/spin-drift
python3 -m quantum.energy_exchange.simultaneous_drives.exposure.drift.figure --out build/spin-drift/matched_spins.png
~~~
