# What the microwave measurements rule out

**25 December 2026 · [Method and coordinates](hoi-protocol.md) · [Measured residuals](mirror-hoi.json) · [Power and noise checks](mirror-noise.json) · [Back to the simulator study](README.md)**

The stationary linear oscillator accounts for much of the low-power spectral shape once the line and linewidths are supplied. It cannot saturate with power. Its deterministic coherent output also misses both measured photon correlations. The two-level calculation is a conventional reference with separate assumptions. The two devices below are different. None of these measurements tests a freely recoiling body or a clock made from sixteen encounters.

## Transmission through one artificial atom

[Hoi et al., Fig. 1C and Fig. 2](https://arxiv.org/pdf/1201.2269) report the transmission of a microwave line coupled to a superconducting artificial atom. The supplied transition, relaxation and pure dephasing frequencies in MHz are 5120, 41 and 1. Both descriptions give a weak coherent transmitted power fraction of 0.00216, consistent with the reported extinction above 99%. Extinction includes power missing from the coherent transmitted mode. It is insufficient to determine reflected power by itself.

With normalized detuning x, coherent amplitude scale r₀ and saturation s, the two-level reference is t = 1 − r₀(1 − ix)/(1 + x² + s). The linear model has no s and uses the exact oscillator detuning. The [equations and units](../../../../../simulator/hoi.py) also specify the one-way radiative coupling. A loss term in the linear field calculation represents dephasing only in the coherent amplitude.

At the stated N = 1 at −128 dBm, all [41 transmittance markers](hoi-fig1c.csv) give RMS errors of **0.67185** for the linear receiver and **0.03009** for the two-level reference. The descriptive cutoff is 0.05. Allowing 0.02 absolute plotting error at each point still leaves 0.65584 RMS for the linear model. Using the SI conversion reduces the reference error to 0.01358. No measured point has been clipped.

The rates imply a population lifetime of 3.882 ns and a coherence lifetime of 7.403 ns in the reference. The recorded excitation populations and lifetimes are conditional calculations. There is no independent population or lifetime score here. For the classical receiver the [single-pulse trajectories](mirror-field.json) give stored energy, its peak and six decay samples in model units.

## Correlation is a more demanding measurement

The primary [published observations](https://arxiv.org/pdf/1201.2269#page=2) are at 55 MHz bandwidth. The two measurements use different drive powers. Each must agree within two quoted errors. The modelled jitter averages the values at −10, 0 and +10 ns.

| Channel | Observed g²(0) | Coherent linear field | Two-level, printed N | Two-level, SI power |
|---|---:|---:|---:|---:|
| Reflected, −132 dBm | 0.51 ± 0.05 | 1 | 0.45566 | 0.46530 |
| Transmitted, −129 dBm | 2.31 ± 0.09 | 1 | 2.76157 | 2.46081 |

With printed N = 0.4 and 0.8 the coherent model misses by +9.80 and −14.56 quoted errors. The reference misses the transmitted point by +5.02. **The registered result is a shared discrepancy.** These statements refer to a particular linear coherent model and a specified filtered reference.

Using the paper's definition N = P / [h f (Γ₁/2π)] on its printed dBm, transition and rate gives **0.45362 and 0.90509**. This changes neither observed point. The cold reference now lies within two quoted errors in both channels. The printed figures and powers have finite precision. Independent line attenuation and source calibration would be needed to choose a conversion from the apparatus alone.

The [follow-up](noise-protocol.md) crosses three power conventions with three noise treatments. With common 50 mK Markov inputs and SI powers the predictions are 0.53085 and 2.31474. Temperature was inferred from correlation measurements. The near agreement cannot count as a blind prediction. All three SI variants lie inside the two-error screen. None of the other six variants does.

For reproducibility, the [primary solver](../../../../../simulator/hoi.py) recursively solves normally ordered moments of a resonant filter driven by the two-level output. In Γ₁ units the filter amplitude decays at κ = 55/82. The [matrix calculation](microwave.py) solves all 36 real moment entries together and propagates the state conditional on one count. The two calculations agree to 2.23 × 10⁻¹⁵ in the jitter averages. For reflected N = 0.4 the ideal broadband prediction is zero, the filtered prediction 0.23558 and the jitter average 0.45566. The [thermal control](noise.py) includes both correlations of the incident field with the source and filter diffusion. Its no-drive equilibrium check recovers the thermal intensity and g²(Δt) = 1 + exp(−2π BW |Δt|). These are checks within one collaboration.

## A separate test of the line shape

[Hoi et al., Eq. 1, Fig. 2 and Table I](https://arxiv.org/pdf/1210.4303) give a second sample. The [2,010 plotted readings](hoi-fig2.csv) are voltage magnitude and phase, 201 markers per channel at each of five powers. With the published 7100, 73 and 18 MHz parameters the linear model's weakest-curve RMS errors are 0.01669 and 2.6715°. The corresponding two-level errors are 0.01721 and 2.6668°. Both pass the descriptive 0.05 and 3° limits. These parameters came from the spectra.

A second retrospective calculation uses **only the −141 dBm magnitude** to fit the three line parameters with the weak Lorentzian. It gives 7101.34936, 75.20535 and 17.41296 MHz. We kept these values for every phase and higher-power magnitude. No phase correction or per-curve calibration enters.

| Drive (dBm) | Linear magnitude RMS | Reference magnitude RMS | Linear phase RMS | Reference phase RMS |
|---:|---:|---:|---:|---:|
| −141 | 0.01476 | 0.01447 | 2.324° | 2.264° |
| −129 | 0.02925 | 0.01293 | 3.182° | 2.082° |
| −123 | 0.08505 | 0.01107 | 6.912° | 1.803° |
| −117 | 0.15862 | 0.01649 | 12.225° | 1.263° |
| −110 | 0.24346 | 0.00072 | 17.155° | 0.339° |

The saturated reference transfers much better. The fitted curve is a calibration and the target spectra were known before the calculation. The marker count describes sampling density. Individual statistical uncertainties and their covariance were unavailable, so these RMS limits cannot establish statistical exclusion or a Level 4 result.

## Simulator entries

The historical command retains 261 comparisons. The optional [combined register](mirror-noise.json) has 265 cases under either preparation. It preserves all earlier outcomes and these four additional decisions.

| Case | Linear oscillator | Two-level reference |
|---|---|---|
| `hoi-coherent-power` | Gap | Pass |
| `hoi-weak-magnitude` | Pass | Pass |
| `hoi-weak-phase` | Pass | Pass |
| `hoi-photon-correlations` | Gap | Gap |

The CLI uses the historical candidate column name. Here the candidate is the specified linear point oscillator. [Reproduction commands](runs.md) include the complete register, these individual cases and the extraction of the measured markers.
