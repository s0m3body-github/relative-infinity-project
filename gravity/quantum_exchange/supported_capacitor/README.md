# Which information does a supported capacitor need?

One exact energy balance can include the finite supply, switch, membrane, support and both electrical modes. If a calibrated gate delivers a known gravitational source per joule, conservation for every state of this model fixes the same gravitational coefficient for the mechanics and the undriven microwave mode. Moving the bookkeeping boundary alone admits distinct coefficients. This reduces the number of independent gravitational assumptions *within the connected device*. The electrical observations below supply a test of its matter model at one gravitational potential. [Derivation, finite event and counterexamples](source_law.md)

The cold device defeats a single-gap prediction even after the unknown gap size and microwave gain are eliminated. The separate warm device permits an absolute low-drive forecast from static tuning. A third micromirror with optical readings shows that electrical capacitance can also depend on whether the mechanical motion follows the probe. Spatially distributed energy and relative phase distinguish preparations with identical totals. These are candidate variables for particular observations. A simpler theory than conventional electromechanics or quantum dynamics would still need to derive some of the common inputs independently. [Micromirror data and absolute bound](mirror.md) · [Choice of variables and independent phase test](variables.md) · [Study protocol](protocol.md)

![Ratios of transformed cold frequency shifts, with repeat ranges, and three held-out warm laser sweeps with predictions](results/membrane_checks.png)

On the left the two predictions for each bias magnitude must coincide in the single-gap model. The bars span plotted repeat combinations. On the right the lines predict laser displacement from the static force and the dots are measured amplitudes.

## A cold device with two frequencies and no displacement calibration

Depellette et al. attach a gold sphere to a membrane and vary a gate bias. In Fig. 6 the cryogenic microwave sideband gives a mechanical resonance near 1660 Hz, while a network analyzer gives the cavity resonance near 5050 MHz. The authors infer the 915 nm gap by fixing the effective gate voltage division at 0.14 from a different device. Their 0.55 MHz/nm transduction is fit to the cryogenic frequency readings. The shared archive contains 79 mechanical and 84 microwave marker centers from four plotted passes. Forty bias settings occur in both panels; −9 V occurs only in the microwave record. Raw data are available from the authors on request. The tests here use the plotted observations, excluding the fitted lines. [Published study](https://doi.org/10.1063/5.0318944) · [Authors' version used for extraction, Figs. 3, 4 and 6](https://arxiv.org/abs/2512.19191v2) · [Cold markers and acquisition order](../measured_response/membrane.csv)

For a harmonic spring of stiffness k with effective gate capacitance εS p²/(d−x), use the voltage-controlled mechanical potential kx²/2 − C_g(x)(V−V₀)²/2. The constant p represents voltage division. For a stable equilibrium at u = x/d < 1/3 and a weak microwave probe with constant inductance and C_r = C_sh + C_mov,0/(1−u), let ρ be the moving capacitance fraction at u = 0. The two ideal observables satisfy

    u(1−u)² = γ(V−V₀)²,      γ = εS p²/(2kd³),
    (f_m/f_m*)² = 1 − 2u/(1−u),     (f_c*/f_c)² = 1 + ρu/(1−u).

The starred quantities are the unsoftened mechanical and undeflected microwave frequencies. Replacing d by sd and p by s^(3/2)p at fixed k gives the same voltage predictions at fixed ρ. Independent displacement in metres would break this degeneracy. Eliminating u shows that f_c⁻² is affine in f_m², so an even stronger test eliminates both unknown intercepts and the slope. For Y = f_c⁻² or f_m² define R(a) = [Y(+a)−Y(0)]/[Y(−a)−Y(0)]. Frequencies are the stated absolute references plus the plotted shifts. Both channels must give the same R(a).

| Bias magnitude | Mechanical R, range over repeats | Microwave R, range over repeats |
| --- | ---: | ---: |
| 10 V | 0.424 [0.387, 0.462] | 0.680 [0.645, 0.718] |
| 15 V | 0.530 [0.499, 0.563] | 0.796 [0.757, 0.835] |
| 20 V | **0.670 [0.663, 0.678]** | **0.892 [0.878, 0.906]** |

The central values use mean shifts at each voltage. The brackets enumerate every choice of plotted repeats at the three voltages and carry no confidence level. A change in overall gain, nominal gap, or common charge-offset voltage cannot repair this discrepancy under the stated physics. The archival polarity asymmetry was already known. An exploratory order test goes further. At +12 V versus −8 V even the closest repeats place the mechanical frequency **7.30 Hz higher** and the cavity frequency **2.00 MHz lower**. At +20 versus −18 V these separations are 11.20 Hz and 1.60 MHz. Both reversals survive allowing each marker to move one drawn radius in either direction (2.44 Hz and 0.71 MHz). An increasing single-valued transfer between these two observed frequencies cannot pass through those intervals. History, charge variation, different sampled regions of the surface, uncertainty beyond repeat scatter and readout systematics remain possible. The panels do not count hidden dimensions. [Ratios](results/cold_contrasts.csv) · [All repeat-separated order reversals](results/cold_order_reversals.csv)

For a voltage-only forecast, fit V₀, γ and the mechanical baseline to the |V| ≤ 10 V mechanical readings. Freeze these and fit ρ and the cavity baseline to the inner cavity readings. Each individual voltage mean has equal weight within its channel. On the 20 higher-voltage settings the plate model gives RMS **8.35 Hz and 3.17 MHz**, with signed mean predicted-minus-measured errors −7.10 Hz and +2.23 MHz. Separate three-coefficient voltage quadratics give **3.31 Hz and 0.67 MHz** on the same withheld data. Supplying the withheld *mechanical* reading to the exact cavity relation still yields a 3.99 MHz RMS cavity error. Full polarity splits, a first-order microwave response and a voltage-squared control are retained. [Parameters](results/cold_parameters.csv) · [All scores](results/cold_scores.csv) · [Pointwise predictions](results/cold_predictions.csv)

## Does static softening predict a driven laser displacement?

The room-temperature device in the same paper has a laser vibrometer and different electrodes and environmental conditions from the cold run. Fig. 3 locates its mechanical resonance in the displacement spectrum at 13 gate voltages. Fig. 4 records the displacement amplitude while the drive frequency rises through resonance at 4 V DC bias. The paper gives the 0.25 and 5 V drive endpoints and identifies 4 V as the first strongly nonlinear sweep. We assign the 20 plotted colors successive 0.25 V steps in publication order. Each contains 71 measured vertices. No calibration coefficients pass between the devices here. [Static readings](data/warm_static.csv) · [Driven laser readings](data/warm_driven.csv) · [Paper and voltage conventions](https://arxiv.org/abs/2512.19191v2)

Fit the first 11 static readings (0–25 V). At the held-out 27.5 and 30 V the predictions lie above the plotted mechanical shifts by 18.65 and 99.58 Hz. The authors suggest that discharge could affect the highest voltage. For the actuator, differentiating the same gate force with respect to V at fixed displacement gives a drive acceleration per applied volt,

    A/V_ac = 2d (2π f_m*)² γ |4−V₀|/(1−u(4))².
    |x(f)| = A / [(2π)² sqrt((f₀²−f²)² + f² Δf²)].

The fitted offset is 6.95 V. Use 1.95 kHz as the nominal mechanical scale for the driven run. The 708 nm gap comes from reported high-drive contact saturation of this same device, independent of the seven low-drive target amplitudes. It depends on the contact interpretation. Take the stated AC voltage as its sinusoidal amplitude. Only the normalized *shape* of the lowest sweep (0.25 V) sets f₀ = 1951.52 Hz and width Δf = 7.06 Hz. The static calibration predicts **0.06346 m/s² per V**. The amplitude scale of the lowest laser sweep separately implies **0.06907 m/s² per V**.

| Drive range | Sweeps | Static-force RMS | Mean prediction minus laser |
| --- | ---: | ---: | ---: |
| 0.50–2.00 V, held-out low drive | 7 | **8.62 nm** | −0.54 nm |
| 2.25–3.75 V | 7 | 52.19 nm | −21.67 nm |
| 4.00–5.00 V | 5 | 244.25 nm | −167.23 nm |

The seven main sweeps contribute 497 correlated amplitude points and peak between 66 and 280 nm. At 2 V the predicted peak is 233 nm against 280 nm measured, a larger discrepancy than the average over frequencies. Calibrating the gain on the first laser sweep gives 8.36 nm RMS on the seven instead. Individual linewidths on these sweeps are 5.52–5.88 Hz. Applying the alternative 2.04 kHz spring reference raises the predicted acceleration to 0.06689 m/s² per V. Including the two highest static voltages raises it to 0.18905 at the original frequency. Multiplying or dividing the primary drive amplitude by √2 raises low-drive RMS to 31.06 or 29.02 nm. High-drive departures are expected from detuning, nonlinear contact and damping. This comparison tests the force scale within a stated range and exposes its calibration dependence. A gravity readout would require a separate measurement. [Static forecasts](results/warm_static_predictions.csv) · [Gain sensitivities](results/warm_parameters.csv) · [Per-sweep shapes](results/warm_shape.csv) · [All scores](results/warm_scores.csv) · [Pointwise errors](results/warm_predictions.csv)

## Reproduction

Run from the project root. The source and variable witnesses use the standard library. The analyses used Python 3.12, NumPy 1.26.4, SciPy 1.16.3 and Matplotlib 3.11.2. The distributed CSVs suffice to rerun them. To repeat extraction from the two papers use Poppler's pdftocairo and the exact PDF revisions below. Both extractors verify checksums before reading paths.

```sh
python3 -m gravity.quantum_exchange.supported_capacitor.source
python3 -m gravity.quantum_exchange.supported_capacitor.variables
python3 -S -m unittest simulator.test_supported_capacitor
python3 -m gravity.quantum_exchange.supported_capacitor.membrane
python3 -m gravity.quantum_exchange.supported_capacitor.mirror
python3 -m gravity.quantum_exchange.supported_capacitor.figure
python3 -m quantum.energy_exchange.cavity_memory.analyse --out build/supported-capacitor/phase-replay
```

```sh
curl -fLsS https://arxiv.org/pdf/2512.19191v2 -o build/supported-capacitor/membrane.pdf
curl -fLsS https://mdpi-res.com/d_attachment/micromachines/micromachines-14-00040/article_deploy/micromachines-14-00040-v2.pdf -o build/supported-capacitor/mirror.pdf
python3 -m gravity.quantum_exchange.supported_capacitor.extract build/supported-capacitor/membrane.pdf
python3 -m gravity.quantum_exchange.supported_capacitor.mirror --extract build/supported-capacitor/mirror.pdf
```

[Source checks](source.py) · [State variable checks](variables.py) · [Membrane fits](membrane.py) · [Micromirror extraction and predictions](mirror.py)
