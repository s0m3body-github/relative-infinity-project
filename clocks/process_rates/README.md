# What existing electron-trap measurements say about a local process budget

Two electron-trap experiments varied microwave power and measured the response at different frequencies. This note uses their existing records to refine the local-budget hypothesis. The strongest positive result concerns axial motion. The inferred magnetic moment has no resolved dependence on either peak transition probability in the recovered data.

The [finite phase update and optical clock test](../phase_updates/README.md) derive the differential response of two specified carriers and use the 190-day cavity/iodine comparison to bound its size in the Paris microwave clocks.

## A finite model of what the apparatus can see

Take two defined acquisition settings, 0 and 1. For each channel i, let Rᵢ denote its inferred frequency at setting 1 divided by its frequency at setting 0. For a physical oscillator this can be formulated as a ratio of finite accumulated phases per calibrated reference interval. In these papers the data products are fitted resonance centres, or ratios derived from them. The authors interleaved measurements and corrected instrumental shifts. The plotted records are not simultaneous raw cycle counts.

If processes A and B record positive cycle counts in each of two common local intervals j = 0, 1, their ratio change obeys 1 + D = (A₁ B₀)/(A₀ B₁). Each interval starts and ends at local events. Its duration cancels. Partial boundary cycles require recorded phase or a counting uncertainty. The same ratio underlies the following comparison of inferred frequencies.

Write Rᵢ = s hᵢ (1 − ℓᵢ) with positive factors. Here s is a rate multiplier common to the compared channels, hᵢ is an ordinary channel-specific response, and ℓᵢ parameterizes a proposed change in the fraction of updates available to that channel. If retained updates are integers kᵢ out of nᵢ scheduled updates, 1 − ℓᵢ can be represented by kᵢ/nᵢ or by the ratio of two such fractions when calibrated at setting 0. Applying this microscopic interpretation to a fitted line centre needs a dynamical law. The directly testable identity is

    1 + D = Rₐ/R꜀ = (hₐ/h꜀) (1−ℓₐ)/(1−ℓ꜀).

It holds for a finite change in power, for any positive common factor. Under the additional assumption hₐ = h꜀, D = (ℓ꜀−ℓₐ)/(1−ℓ꜀). With general hᵢ, the experiment constrains the product. Even perfect knowledge of D cannot separate its two factors. Both power settings also have to represent corresponding changes for the two acquisition protocols. A drive-power ratio is an instrument control. Peak transition probability is a different measured proxy and carries no calibration to a fraction of universal capacity.

## 2008 Harvard campaign reported in 2011

Section VI.C interleaved control and changed-power sweeps and monitored individual line centres. Detuning differed by channel. Table IV gives the following fractional changes in parts per billion (ppb, 10⁻⁹ of the indicated frequency). The original four values and uncertainties appear in [hanneke_controls.csv](hanneke_controls.csv). [Hanneke, Fogwell Hoogerheide and Gabrielse, Fig. 14 and Table IV](https://cfp.physics.northwestern.edu/documents/ElectronMagneticMomentMeasurements.pdf)

| Readout | Control change | Shift ± quoted uncertainty (ppb) |
| --- | --- | --- |
| Cyclotron | Double anomaly drive power | −0.18 ± 0.13 |
| Anomaly | Double anomaly drive power | +0.11 ± 0.35 |
| Cyclotron | Halve cyclotron drive power | +0.13 ± 0.19 |
| Anomaly | Double cyclotron drive power | +0.38 ± 0.35 |

Only the two doubled-anomaly rows share the same nominal power contrast. From the rounded central values, the ratio of their two response factors changes by **+0.29 ppb**. The exact calculation divides 1 + 0.11 × 10⁻⁹ by 1 − 0.18 × 10⁻⁹. Projecting each input’s ±2.25-standard-error interval through the monotone ratio gives an outward-rounded interval **[−0.791, +1.371] ppb**. Under Gaussian marginal errors the union bound gives at least 95% simultaneous coverage for the two inputs without specifying their correlation. Coverage is conditional on the quoted errors accounting for the relevant uncertainty. The two cyclotron-power rows use different-sized changes. Combining them into a common contrast would require a further power law.

## Fan’s 2022 campaign

We recovered numerical coordinates and error bars from the vector graphics of thesis Figs. 4.27–4.31. There are **4 and 7 plotted records** in the two cross-channel power sweeps, **11** in the axial calibration, and **15** paired magnetic-moment records. The two magnetic-moment plots have the same set of unique (ordinate, error-bar) pairs. They supply two covariates for the same 15 observations. Fig. 4.30 contains two distinct markers at the nominal power of approximately one. Both are retained. The relative power on each axis is normalized to the applicable spectroscopy power. The response unit below is ppb per one nominal-power increment. [Xing Fan, *An Improved Measurement of the Electron Magnetic Moment*, §§4.4.1–4.4.2](https://cfp.physics.northwestern.edu/documents/2022_Fan_Thesis.pdf)

| Power varied | Readout | Reconstructed slope ± conditional standard error | Published slope, when labelled |
| --- | --- | --- | --- |
| Cyclotron drive | Anomaly frequency | −0.00432 ± 0.00398 | −0.0043 ± 0.0039 |
| Anomaly drive | Cyclotron frequency | +0.00890 ± 0.00938 | +0.0088 ± 0.0093 |
| Anomaly drive | Axial frequency | **+1.004 ± 0.059** | Used for drive calibration in Eq. 4.71 |

The axial shift is a clearly resolved response to increasing drive. Fan used it to infer a trap-electrode voltage and axial oscillation amplitude using the conventional coupling. A common multiplicative factor alone cannot reproduce both total anomaly-drive slopes under their stated power normalization. Their difference is **+0.995 ppb per nominal power**, with a conservative Gaussian interval [0.841, 1.150] using ±2.25 marginal errors and no assumed cross-slope covariance. The two linear slopes come from different scans and power ranges, with overlap up to roughly 32 nominal units. This comparison assumes linearity over the fitted ranges. The positive axial shift already has a conventional explanation. Subtracting an effect calibrated from that same axial shift would give no independent budget residual.

For the 15 magnetic-moment records near 150 GHz, we fitted an intercept and both peak transition probabilities together. The response is absolute g/2 minus 1.00115965218059, in parts per trillion (ppt, 10⁻¹²). Holding the other predictor fixed, increasing the cyclotron peak probability by 0.10 gives a fitted change of **+0.017 ± 0.058 ppt**. Increasing the anomaly peak probability by 0.10 gives **+0.0007 ± 0.0201 ppt**. The joint fit has χ² = 10.132 for 12 degrees of freedom. A constant has χ² = 10.215 for 14. Both slopes are consistent with zero. These are within-campaign associations over the recorded ranges. A probability increment of 0.10 means ten percentage points. The input probabilities are inferred from spectroscopy and treated as fixed. The plotted vertical errors are treated as independent standard uncertainties. Full cross-run covariance and uncertainties in the horizontal coordinates are unavailable from these figures. The full eleven-field covariance in the earlier electron study describes different summaries. We keep the campaigns, acquisition protocols, and the eleven-field fit separate.

## Evidence record and reproduction

| File | Content |
| --- | --- |
| [fan_power.csv](fan_power.csv) | Relative detuned drive power, shift and plotted error in ppb for Figs. 4.27 and 4.30. The readout is the other resonance. |
| [fan_axial.csv](fan_axial.csv) | Fig. 4.29 relative anomaly power and fractional axial frequency shift with its plotted error (ppb). |
| [fan_peaks.csv](fan_peaks.csv) | Figs. 4.28 and 4.31 paired cyclotron and anomaly peak transition probabilities, common absolute g/2 offset and plotted error (ppt). |
| [fan_published.csv](fan_published.csv) | Four fit coefficients and standard uncertainties printed in the source plots. These are cross-checks on the plotted data. |
| [Results](results/weighted_fits.csv) | Intercepts, slopes, standard errors, units, χ² and degrees of freedom. Also supplied are the [joint fit covariance](results/joint_covariance.csv) and [finite contrasts](results/contrasts.csv). |

From the project root run `python3 -m clocks.process_rates.hajduch_measured_load`. To regenerate the three numerical output tables in a separate directory, run `python3 -m clocks.process_rates.hajduch_measured_load --output build/hajduch-load-results`. The script uses exact rational operations on the recovered decimals. Integer square-root enclosures give the requested precision for numerical standard errors. The finite linear solves have at most three unknowns. The fitted uncertainty describes the stated statistical assumptions and is distinct from arithmetic rounding.

To reproduce the figure extraction, download the [source PDF](https://cfp.physics.northwestern.edu/documents/2022_Fan_Thesis.pdf) and run `python3 -m clocks.process_rates.extract_fan SOURCE.pdf OUTPUT_DIR`. The extractor checks SHA-256, uses Poppler’s `pdftocairo` to read PDF pages 159, 161 and 163, calibrates the axes from labelled grid values, and reads each marker centre and both ends of its vertical error bar. Values are rounded to four decimals for stable interchange. This is the precision of the stored digitization, not of the experiment. The source PDFs for both campaigns are identified by content hashes in [the source register](../../quantum/electron_current/inputs/sources.csv). All four single-predictor slope estimates and their numerical standard errors reproduce the published labels to within 0.034 of the respective published standard error.

## Motion relative to the cosmic microwave background

Tobar et al. compared a cryogenic sapphire oscillator and a hydrogen maser at the Paris Observatory from 2002 to 2008. The rotation and orbit of Earth change the laboratory speed relative to the cosmic microwave background (CMB). Equation 8 gives the fractional beat variation in their sign convention as P_KT times the change in u = |v_CMB|²/c². The published sidereal and annual estimates were (−1.7 ± 4.0) × 10⁻⁸ and (−23 ± 10) × 10⁻⁸. Their combined estimate (−4.8 ± 3.7) × 10⁻⁸ includes zero within two standard errors. These numbers are the authors’ fits to the beat frequency. The combined value summarizes the same observations. [Tobar et al., Eq. 8 and §§ III–V](https://arxiv.org/pdf/0912.2803) · [Published coefficient table transcribed for this study](tobar_boost.csv)

A finite candidate can now be written at the level of the actual observable. For two settings with difference Δu, assume each oscillator's calibrated frequency multiplier is Rᵢ = s(1 + kᵢ Δu), with each bracket positive. This assumes an affine response in u for each oscillator after ordinary shifts have been corrected. The exact fractional shift in the sapphire/maser ratio is

    D = (k_sapphire − k_maser) Δu / (1 + k_maser Δu).

No synchronized distant clocks enter the ratio. Finite rational inputs suffice to evaluate it. Equal channel coefficients give D = 0 at every sampled speed, even if the common multiplier s varies. When |k_maser Δu| is small, the coefficient of the measured waveform is k_sapphire − k_maser in the authors’ sign convention. Under this approximation their combined fit gives an approximate Gaussian 95% interval [−12.1, +2.5] × 10⁻⁸ (rounded outwards) for that difference. The published coefficient alone cannot constrain arbitrary nonlinear responses. This conditional identification introduces no fitted universal speed or energy scale. The remaining theoretical question is whether the local update law independently fixes the two coefficients.

## Implications for the wider model

The recorded frequencies constrain a differential response. Translating it into a budget requires an independently fixed mapping from energy redistribution to retained updates and an independent ordinary-response calibration. The same requirement applies to the project's motion tests. The sapphire-oscillator/maser comparison constrains a boost-dependent response; the archived NPL/PTB record constrains the specified directional waveform. Neither observable directly supplies the size of a universal computational budget. Existing results and uncertainties should be exhausted for each specified coupling before considering a new measurement. [Boost-dependent oscillator comparison](https://doi.org/10.1103/PhysRevD.81.022003) · [Project reanalysis of the NPL/PTB clock archive](../../synthesis/relativity/five_component_relativity_evidence.md#independent-fit-to-the-npl-and-ptb-ytterbium-clocks)

The [two-page brief](Hajduch_Measured_Process_Rates.pdf) includes a figure of the two anomaly-drive scans on their own scales. Regenerate it with `python3 -m clocks.process_rates.draw` (Matplotlib) and `typst compile --root . clocks/process_rates/brief.typ clocks/process_rates/Hajduch_Measured_Process_Rates.pdf`. The plot uses the rounded output tables solely for display.
