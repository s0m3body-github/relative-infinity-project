# How much phase does a spin acquire when both neighbors are driven?

Wu and colleagues measured silicon spin Q3 with a Hahn echo while driving Q2, Q4 or both. At the largest common drive setting they measured **148.615 ± 0.636 mrad per gate**. Calibrating on the two separate drives gives **152.014 mrad**. An equal time-sharing rule gives **76.007 mrad**. The data exclude that specific allocation of the computational resource. Smaller differences are sensitive to microwave calibration and to how uncertainties are shared between the scans. [Wu et al., Fig. 4](https://doi.org/10.1038/s41567-026-03466-2) · [Publisher’s source workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41567-026-03466-2/MediaObjects/41567_2026_3466_MOESM3_ESM.xlsx) · [Comparison figure](../../../foundations/local_dynamics/neighborhood_tests.png)

## A prediction made from the separate drives

In the local frame of the chip, the first and last control pulses define the interval. Q3’s relative spin phase is measured against the programmed microwave analysis phase. Let p and q be the signed phases per gate induced by Q2 and Q4 separately. If their delivered dispersive energy shifts add, the two diagonal spin updates commute. Their relative phases multiply as exp(ip) exp(iq), giving unwrapped phase **p + q**. The standard reference sums the two microwave-induced frequency shifts over the pulse. The earlier Hajduch composition result fixes a common energy-to-phase conversion under independent composition and a joint energy-spread bound. Applying it here also assumes additive energy shifts at the target. Microwave amplitudes are calibrated device settings. [Composition derivation](../../../foundations/local_dynamics/budget_composition/README.md) · [Local phase calculation](phases.py)

One competing finite rule gives the region one service slot per update. A single requested drive receives every slot. When two drives request the same number of slots during the same fixed interval, alternate them while preserving each drive’s phase per served slot. Over an even block this gives **(p + q)/2**. Its extra phase relative to the additive law is −(p + q)/2, with sign and normalization fixed entirely by the single-drive controls. This counterexample tests the physical claim that mutually exclusive service slows the induced spin phase in direct proportion to served time. It leaves implementations with independent supplies or a different clock response open. [Equal-slot calculation and tests](../../../simulator/test_neighborhood_measurements.py)

The public Fig. 4d sheet provides eight Q2-only and ten Q4-only settings and seven simultaneous settings. We use only the individual drives to interpolate each signed phase between adjoining points in **amplitude squared**, the leading dependence of the ac Stark shift. All nonzero joint settings lie inside both calibration scans. Zero applied amplitude uses zero induced phase. The published phase uncertainties come from fits to the measured fringes. The previously discussed 0.05 point is retained. The partitions are retrospective and every simultaneous phase is held out of the primary calibration. [All 25 workbook rows](data/phase_per_gate.csv) · [Data archive](https://doi.org/10.5281/zenodo.21507661)

| Drive amplitude | Both measured | Sum of separate drives | Measured minus sum | Conditional standard error of difference |
|---:|---:|---:|---:|---:|
| 0.00 | 0.436 | 0.000 | +0.436 | 0.726 |
| 0.05 | 3.802 | 5.314 | −1.511 | 1.735 |
| 0.10 | 17.670 | 18.859 | −1.188 | 1.399 |
| 0.15 | 39.288 | 43.624 | −4.336 | 1.034 |
| 0.20 | 69.463 | 72.010 | −2.547 | 0.700 |
| 0.25 | 105.267 | 107.162 | −1.895 | 1.413 |
| 0.30 | 148.615 | 152.014 | −3.398 | 1.151 |

All phase entries are in mrad per gate. Each reused single-drive point creates covariance between forecasts. With interpolation matrix W and independent errors on the original fits, the residual covariance is **C = diag(σ²ⱼₒᵢₙₜ) + W diag(σ²ₛᵢₙgₗₑ) Wᵀ**. The primary statistic is **χ² = 39.58 for seven readings**, above the 95% threshold 14.07. Equal splitting gives χ² ≈ 15,330 using its own covariance. Interpolation linear in voltage gives 39.38 for the additive forecast. Individual signed power-law fits of the form cAᵅ give α = 2.036 and 1.892 and a joint forecast χ² of 56.75. Even the single-drive fits have excess scatter at their printed errors, with χ² of 34.81 for six degrees of freedom and 22.24 for eight. The authors’ visual agreement on the phase scale and effective gate correction can coexist with a discrepancy on the smaller fit-error scale. [Full covariance and alternate calibrations](records.py)

## What can be inferred about an additional computational phase?

For a smooth interaction invariant under reversing either voltage, a leading mixed term that vanishes on both single-drive axes is proportional to A₂²A₄². Write its value at equal amplitude 0.30 as qₘ. The local joint gap can contain a term ℏ qₘ (A₂ A₄ / 0.30²)² Z₃/(2τ), with the sign set by the readout convention and τ the effective gate interval. All qₘ give identical single-drive predictions. A common energy-to-phase law therefore leaves both the sign and size of this added energy undetermined. Ordinary two-tone amplitude distortion has the same leading dependence. For example, a fractional change of the Q2 voltage proportional to A₄² changes its quadratic Stark shift by a term proportional to A₂²A₄².

Under independent input fit errors the fitted qₘ is **−4.37 ± 1.04 mrad/gate**. It still leaves χ² = 21.93 for six degrees of freedom. As a prospective-use check within this published record, fitting the three lowest nonzero joint settings and forecasting 0.20, 0.25 and 0.30 gives χ² = **20.80** for three readings. An empirical constant offset applied only when both drives are active gives **0.85** on those same three readings. Both forecasts propagate the single-drive controls shared across the split. The offset describes the data over this range. Its microscopic origin remains undetermined. The paper reports ac Stark shifts, microwave heating and changes in optimal drive amplitudes. Its five-qubit randomized gate fidelities are a different observable. [Independent high-setting forecasts](records.py) · [Experimental control analysis](https://arxiv.org/abs/2507.11918)

A second calculation permits arbitrary correlations among all 25 marginal Gaussian fit errors. Taking simultaneous marginal intervals at 3.09023 standard errors and adding interpolation half-widths conservatively gives an outer 95% range of **−8.87 to +2.08 mrad/gate** for qₘ. For a constant fraction of the additive phase under simultaneous driving, the corresponding range is **0.9429 to 1.0140**. Both ranges assume correct marginal errors and the stated interpolation. They include zero extra phase and full simultaneous operation, respectively. There is also a single consistent choice of all 25 true phases that realizes exact addition. An exact rational calculation constructs it with changes smaller than 2.371 quoted errors in every input. Any equal-slot choice requires at least one change larger than 60.36 quoted errors, already from the 0.30 setting. This check uses the same corrected single-drive phase wherever it recurs. Separating a smaller computational effect from drive distortion would require an independent calibration of the fields delivered simultaneously at Q3. The existing electron-trap measurement provides a separate differential-rate constraint in its own apparatus. [Electron-drive controls](../../../clocks/process_rates/README.md)

The detuning reversal now tests the dispersive sign on six held-out drive sweeps across Q3 and Q4. The even response fitted on Q3 predicts the wrong sign on Q4 at the highest held-out amplitude. [Two-spin detuning and independent heating control](detuning/README.md)

## Reproduction

The extractor verifies the publisher’s XLSX by SHA-256 and preserves the original phase and error fields. It rounds programmed amplitudes to twelve decimal places to remove binary spreadsheet noise, including the shared 0.30 setting. The extractor, implementation checks and live case use Python’s standard library. The measurement command returns exit status 1 at the quoted-error criterion.

```sh
python3 -S -m quantum.energy_exchange.simultaneous_drives.extract build/published-local-evidence/wu-source-S.xlsx build/wu-phase/phase_per_gate.csv
python3 -S -m unittest simulator.test_neighborhood_measurements.SimultaneousDriveTests
python3 -S -m simulator check --case simultaneous-qubit-phase --json
```
