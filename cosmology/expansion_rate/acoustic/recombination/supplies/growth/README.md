# Can the sky tell which way an atomic clock will drift?

A proposed field makes the electron heavier early in the universe. As the field oscillates, some of its energy can gather around growing concentrations of matter. Galaxies trace those concentrations. The microwave light passing them bends. An atomic clock today is sensitive to something quite different about the same field, namely whether electron mass is rising or falling at this moment. We calculated all three readings with one specified interaction. The two sky measurements permit clock drifts of opposite sign. [Original field and clock calibration](../README.md) · [Equations and survey calculation](methods.md)

**The expansion-rate calibration changes the verdict.** We reserved ten long-wavelength DESI readings and used all ten baseline ACT lensing bands. With the high local expansion rate, the low-density field and ordinary constant-mass electrons both pass the galaxy test and both miss the lensing threshold. The red-giant distance calibration brings both lensing predictions inside the threshold. Independently calibrated ordinary cosmology also passes. The measurements give us a way to narrow the field proposal. They supply no preference for adding this field to explain the expansion-rate discrepancy. [DESI public spectra](https://data.desi.lbl.gov/doc/releases/dr1/vac/full-shape-bao-clustering/) · [ACT public lensing likelihood](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_lh_info.html)

| Distance calibration and electron model | DESI galaxy χ² | ACT lensing χ² |
| --- | ---: | ---: |
| High rate, 13.1 Myr field, coupling 16 | 9.13 | **20.53** |
| High rate, constant electron mass | 9.46 | **21.29** |
| Red-giant rate, same field and coupling | 7.79 | 14.26 |
| Red-giant rate, constant electron mass | 7.83 | 14.27 |
| WMAP calibration, constant electron mass | 7.41 | 13.64 |

Each column has ten scored values and a 95% upper threshold of **18.31**. The scores include correlated calibration errors. The distance ruler used to set the initial field shares galaxies with DESI. Primordial controls came from a WMAP reduction assuming ordinary recombination. We therefore interpret the columns separately, conditional on those calibrations. At ACT's effective angular multipole 123, for example, the high-rate field gives **1.611** and fixed electrons give **1.629**, against **1.368 ± 0.070** measured in units of $10^7 C_L^{\kappa\kappa}$. Their signed residuals are +0.244 and +0.261. [Every signed reading](bands.csv) · [Data, nuisance fits and uncertainty propagation](methods.md#what-the-surveys-measure)

![ACT lensing bandpowers at the high expansion rate and two clock predictions that fit the red-giant calibration and the sky measurements.](growth-and-clock.png)

## Which information can be discarded?

Consider three possible periods, **13.1, 131 and 1,311 million years**. Keep the high expansion rate and every other external input fixed. With coupling 16, use the middle period's predictions for all three. The largest error is less than **0.040** units of joint DESI measurement noise and **0.239** units of ACT measurement noise. This reduces three forecast tables to one for these two instruments at that tolerance.

Decrease the coupling to one. The field must then contain much more energy to produce the early electron mass. Now **each pair** of ACT forecasts is separated by more than **4.00** units of measurement noise. The closest possible single forecast for the two extreme periods must miss at least one by **4.186**. At a tolerance of one, the lensing prediction requires three distinguishable messages, or two fixed-length bits. If one allows a new overall lensing amplitude for each comparison, the largest separation falls from 8.372 to about 2.08. Much of the period information comes from the independently calibrated strength of clustering. [Exact rational calculation for the archived spectra](resolution.py) · [Metric and domain](methods.md#how-many-forecast-tables-are-needed)

## Two allowed skies with different clocks

On the red-giant distance scale, set the primordial amplitude one correlated calibration step below its central value. Keep that setting and the field mass and coupling fixed. Change the expansion rate from **70.4005 to 70.4045 km/s/Mpc**, well inside its external uncertainty of ±1.94. These particular inputs were selected by scanning clock predictions after the survey comparison. At finer resolution they predict **+2.72 and −6.33 × 10⁻¹⁷/year**. The clock measured **−3.1 ± 3.4 × 10⁻¹⁷/year**. Both predictions pass the two sky checks and lie within 1.96 quoted clock errors. Their sky forecasts differ by less than **0.00083** units of DESI noise and **0.0050** units of ACT noise at either resolution. Assigning them a single clock reading must miss at least one by **4.52 × 10⁻¹⁷/year**, larger than the quoted clock uncertainty. [Both forecasts, original scan and resolution repeats](clock-examples.json) · [Yb⁺/Cs measurement](https://doi.org/10.1103/PhysRevLett.126.011102)

The example identifies a limit of what can be learned from these two surveys. Their records allow a common low-density growth history to the accuracy tested. The clock still needs independent information about the present oscillation phase. The scalar mass, coupling and quiet initial state were assumptions. A local Hajduch exchange that sets any of them independently and predicts a signed drift would give the clock a new job as a test of the law. [What today's clock measures and how finely a known phase must be stored](../derivation.md#how-much-phase-does-the-clock-need) · [Published work on this class of coupled scalars](https://arxiv.org/abs/2502.04432)

A subsequent independent comparison gives +0.37 ± 2.22 × 10⁻¹⁷/year. The negative red-giant trial misses by 3.03 standard errors under the primary clock calibration. Allowing free offsets when the reference frequencies change admits both trials. [Local propagation, dated clocks and material-force check](../local_clocks/README.md)

## Reproduction

The following commands use the standard library from the project root. The lensing case returns exit code 1 for the high-rate discrepancy.

~~~sh
python3 -S -m unittest simulator.test_field_growth
python3 -S -m simulator check --case desi-electron-field-growth --json
python3 -S -m simulator check --case act-electron-field-lensing --json
python3 -S -m cosmology.expansion_rate.acoustic.recombination.supplies.growth.resolution
~~~

The measured arrays, fitted training shapes, cosmological responses and covariance matrices are in the compressed forecast archive. The native solver can regenerate them from the two public survey files. [Archived inputs and forecasts](forecasts.json.gz) · [Build and analysis commands](methods.md#rebuild-from-the-public-files) · [Original selection protocol](protocol.md)
