# Which parts of the Moon predict its laser echoes?

On 48 nights in 2025 Apache Point measured ranges to five lunar reflectors. Of the 286 two-way normal points, 79 returns on 25 nights fell between two Apollo 15 returns. A rigid Moon misses those same-night range differences by **20.13 m**. Allowing a fluid core to exchange angular momentum with the mantle brings the error to **0.810 m**. Adding a delayed mantle tide brings it to **0.2575 m**. The target set before opening the ranges was **0.100 m**. Historical JPL DE421 gives **0.0846 m** on the same observations. Hajduch and GR give identical predictions when they use the same material model and weak-field transport. [Frozen protocol](protocol.md) · [Dated observations](data/observations.csv) · [ILRS lunar data](https://ilrs.gsfc.nasa.gov/science/scienceContributions/lunar_data.html)

![2025 equal-night range errors for the four material descriptions and DE421, with signed errors on the individual reflector returns](lunar_rotation.png)

| Model | 2019–2020 diagnostic | 2021–Jan 2024 diagnostic | 2025 forecast |
| --- | ---: | ---: | ---: |
| Rigid Moon | 17.14 m | 20.03 m | 20.13 m |
| Delayed mantle tide alone | 17.18 m | 20.01 m | 20.04 m |
| Fluid core alone | 0.718 m | 0.746 m | 0.810 m |
| Delayed mantle tide and fluid core | 0.117 m | 0.198 m | 0.2575 m |
| Historical DE421 orbit and orientation | 0.0623 m | 0.0529 m | 0.0846 m |

The mantle alone changes the 2025 mean square error by −3.72 ± 2.65 m² relative to the rigid Moon, with months as clusters. Its early fit stopped when further trial steps failed to lower the objective. The remaining linearized change reached 5.1 cm on individual early ranges. The large improvement from adding the core and the further gain from adding the mantle to that core are both resolved on the paired nights. [Calibration history](data/mantle.json) · [Paired comparisons](records.py)

## What was measured and predicted?

The observer is the Apache Point station clock. For each target between successive Apollo 15 observations on the same UTC night, subtract the time-interpolated Apollo 15 range and convert two-way time to metres with c/2. Errors are prediction minus measurement. The score gives each night equal weight. The calculations use the same transmit times, station weather, reflector locations, two-leg light calculation and TDB coordinate as the [rigid study](../rotation/README.md). CDDIS supplied 57 monthly files across the five targets. There is one normal point per distinct observing run. The forecast program received only the 2025 times, target IDs and weather before its output was sealed. [Station-file hashes](data/archive.json) · [Range forecasts](data/forecasts.csv) · [Frozen calibration and forecast hashes](data/freeze.json)

All dynamical fits used the same 3,676 returns on 503 nights through 2018. They adjusted the initial relative position, velocity, mantle attitude and spin, plus a shared range bias. DE421 supplies initial estimates, the externally driven Earth–Moon barycentre and planetary forcing. The JPL comparison uses its historical translation and orientation throughout. The four primary predictions retain the same truncated permanent figure torques from Earth and Sun, orbit convention and elastic displacement of the optical targets. The GRAIL potential Love number measures gravitational response. The separate displacement Love numbers set the motion of the reflector sites. [Early combined fit and covariance](data/both.json) · [DE421 lunar parameters](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/a_old_versions/de421_lunar_ephemeris_and_orientation.pdf)

## Material assumptions

For each tide-raising body, the equilibrium change in inertia divided by lunar mass times radius squared is −k₂(m/M)(R/d)³(nnᵀ − 1/3), with the unit direction n expressed in the mantle frame and the last term denoting one third of the identity. GRAIL spacecraft tracking gives k₂ = 0.02405 ± 0.00018. The mantle uses the first-order delayed tensor D(t) − τ dD/dt and evolves its angular momentum, including the changing inertia. The same quadrupole supplies the terrestrial force and the Earth and Sun torques. On 1,551 early DE421 dates the RMS truncation error of the tensor is 1.29% of the RMS lag effect. This measures the approximation at the fitted lag on that history. [Material equations](physics.py) · [GRAIL gravity solution](https://doi.org/10.1002/jgre.20097) · [Delay check](uncertainty.py)

The fluid rotor has polar inertia 0.0007 of the total and boundary flattening 0.00037977, as in DE421. Its starting spin comes from propagating the DE421 epoch core spin with the historical mantle from 1969 to the 2006 start. Only the external forcing continues to use ephemeris data after initialization in the candidate's rotation solve. Core and mantle receive opposite torques. The viscous term dissipates energy proportional to the squared spin difference. Our pressure term uses the core's axial spin in place of JPL's mantle axial spin. With this choice the pressure term conserves rotational energy in the isolated two-rotor equations. The combined early fit gives **τ = 0.09496 ± 0.00045 days** and **kᵥ/C = (1.351 ± 0.018) × 10⁻⁸/day**. The errors cluster early residuals by month and condition on the permanent moments, boundary shape, core seed and forcing. The two fit coefficients have correlation 0.033. [Fit](fit.py) · [Mechanical tests](test_physics.py) · [JPL equations 43–58](https://ssd.jpl.nasa.gov/doc/Park.2021.AJ.DE440.pdf)

## What still limits the forecast?

On the 2025 returns, holding the combined orbit and using JPL's reflector orientation gives **0.0888 m**. Holding the combined orientation and using the JPL orbit gives **0.2578 m**. The remaining discrepancy follows the orientation used to locate the reflector. These two substitutions reuse the same returns. The mean signed errors of the combined solution are −2.8 cm for Apollo 11, −3.3 cm for Apollo 14, +6.3 cm for Lunokhod 1 and +0.6 cm for Lunokhod 2. Absolute two-way ranges for the combined model have an equal-night RMS of 0.374 m in one-way equivalent distance. [Mixed-model times](data/hybrid_times.csv) · [Uncertainty results](data/uncertainty.json)

Three additional early refits isolate specific assumptions. A core with conservative pressure exchange and zero friction, plus the delayed mantle, gives **0.801 m**. A core with friction and an instantaneous mantle tide gives **0.781 m**. Replacing the independently rotating region by a uniform liquid shell from 240 to 330 km at 5.1 g/cm³ gives **11.39 m**, with friction at its lower bound. Weber et al. inferred the interface radii, 240 ± 10 and 330 ± 20 km, from Apollo seismic reflections and assumed the liquid density. The central shell has 0.000305 of the total polar inertia. This comparison also assumes the solid inner region shares the mantle's motion and retains the historical flattening and core spin initialization. The result tests that combination. [Supplementary forecasts](data/controls.csv) · [Control freezes](data/control_freeze.json) · [Apollo seismic study](https://doi.org/10.1126/science.1199375)

Adding the mantle to the core reduces 2025 mean square error by 0.589 ± 0.069 m² using ten calendar-month clusters. The combined model exceeds DE421 by 0.0591 ± 0.0093 m². Halving the time step and forcing grid shifts individual combined contrasts by 0.94 mm RMS at fixed parameters and 2.83 mm after an early refit. Increasing GRAIL k₂ by its quoted error shifts them by 8.39 mm RMS at fixed state. The conditional early-calibration contribution is 11.9 mm at the median. Of 286 normal points, 32 lack an explicit standard uncertainty in their station comments. All enter the range sample. For 73 of the 79 differences all three standard errors are available, giving a median of 5.24 mm. Shared Apollo 15 anchors produce correlations as high as 0.864. The covariance archive keeps unknown elements missing. [Calibration derivatives](data/sensitivities.npz) · [Shared measurement and calibration covariances](data/bracket_covariance.npz)

The 2026 two-station test adds the interaction of Earth’s bulge with the lunar figure and checks relativistic precession independently. [Apache Point and Grasse forecast](../attitude/README.md)

## Reproduction

The live case uses standard Python. The dynamics use the [rotation environment and DE421 kernel paths](../rotation/README.md#reproduction). Run from the project root with OPENBLAS_NUM_THREADS=1. The repository includes all calibrations. To refit an individual model, run the fit module with `--variant mantle`, `--variant core` or `--variant both`. The control fits use `--variant both --control` with `instant-tide`, `pressure-only` or `seismic-shell`. The refined joint fit uses `--step .25 --spacing .125`. The archive command verifies the public CDDIS SHA-512 entries during retrieval.

```sh
python3 -S -m simulator check --case lunar-interior-rotation --table
python3 -m gravity.orbits.lunar_echo.interior.archive --download
python3 -m gravity.orbits.lunar_echo.interior.forecast --out build/lunar-interior/reproduction
python3 -m gravity.orbits.lunar_echo.interior.controls --calibrations gravity/orbits/lunar_echo/interior/data --out build/lunar-interior/reproduction
python3 -m gravity.orbits.lunar_echo.interior.archive --observations --out build/lunar-interior/reproduction
python3 -m gravity.orbits.lunar_echo.interior.uncertainty --out build/lunar-interior/reproduction
python3 -m unittest gravity.orbits.lunar_echo.interior.test_physics
```
