# Can the rotating Moon predict its own laser echoes?

Evolving a rigid Moon from its measured mass moments gives a **20.03 m error in the 2021–January 2024 same-night reflector differences**. The JPL DE421 orbit and orientation give **5.29 cm** on the same station-clock records. Replacing only the rigid model’s reflector orientation with JPL’s takes the error down to **46.2 cm**. The rigid description fails the frozen 10 cm criterion. GR with the same rigid matter, forces and light propagation gives the same failure. The historical JPL control includes a deformable mantle and fluid core. [Frozen protocol and calibration](protocol.md) · [Dated forecasts](data/forecasts.csv) · [JPL lunar model](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/a_old_versions/de421_lunar_ephemeris_and_orientation.pdf)

![Signed reflector differences in metres for the rigid solution and centimetres for the historical JPL model](reflectors.png)

## Which measurement tests rotation?

Apache Point records a two-way station time. For an echo from another reflector at time t, subtract the linear interpolation between the two Apollo 15 echoes that surround it that night. Convert both measured and predicted times to one-way equivalent metres with c/2. This removes a common constant and linear range drift within the bracket. Signs throughout are prediction minus measurement. The score averages squared errors within each UTC night and gives each night equal weight. [Normal-point reduction](../normal_points.py) · [Live scoring and per-reflector signed errors](records.py)

| Orbit and orientation at the reflector | 2019–2020 diagnostic | 2021–15 Jan 2024 frozen forecast |
| --- | ---: | ---: |
| Evolved orbit and rigid rotation | 17.14 m | 20.03 m |
| Historical orbit and rigid rotation | 17.00 m | 19.83 m |
| Evolved orbit and historical rotation | 0.411 m | 0.462 m |
| Historical orbit and historical rotation | 0.0623 m | 0.0529 m |
| Historical model with early reflector-coordinate corrections | 0.0557 m | 0.0479 m |

The 2019–2020 sample supplies 298 differences on 62 nights. The fresh sample contains **691 normal points on 90 nights**, yielding **358 differences on 80 nights**. Later per-reflector mean rigid errors are +4.32 m for Apollo 11, −0.72 m for Lunokhod 1, +6.31 m for Apollo 14 and +0.24 m for Lunokhod 2. Their individual RMS errors are 21.84, 10.17, 24.11 and 1.82 m. The fresh absolute range RMS is 20.38 m for the rigid solution and 0.0917 m for DE421. The two mixed rows change one input to the light-time calculation. The evolved orbit retains the gravitational forces from the rigid body's orientation throughout. [Station records](data/observations.csv) · [Calculated two-leg times](data/forecasts.csv)

## Material state and calibration

The observer is the Apache Point station clock. The orbit and spin evolve in TDB days from J2000 + 2286. DE421 supplies initial estimates, Earth–Moon barycentre, planetary forcing and geophysical parameters. The fit uses 3,676 returns through December 2018 for the initial relative position, velocity, orientation, spin and one common range zero. The six orientation and spin corrections are expressed in the body's principal axes. The computational prediction uses the smooth weak-field branch with unit post-Newtonian coefficients, universal optical transport and ordinary rigid-body angular momentum. The candidate reads the orientation kernel at its initial epoch. Light hits a different lunar surface point at every reflection, computed from the resulting rotation. [Fit and joint covariance](data/calibration.json) · [Geophysical parameters, Table 2](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/a_old_versions/de421_lunar_ephemeris_and_orientation.pdf)

The published inertia ratios and C₂₂ determine A, B and C in units of lunar MR². The measured ratios include earlier laser-ranging calibration. In the body frame the permanent mass harmonics supply both the force on Earth and a torque on the Moon. At degree two the latter is 3GM n × (I n)/r³. The degree-three and degree-four torques use the angular gradient of their respective potentials. The state satisfies d(Iω)/dt + ω × Iω = N, with a quaternion rotation driven by ω. The Earth and Sun exert torques. The orbit retains the earlier equilibrium tides, secular recession and barycentric relativistic point forces. The rotation has fixed inertia and no internal core motion. The orbit and reflector use the same evolving axes. [Force and torque](physics.py) · [Coupled integration](propagation.py) · [Reference force, rotation and tidal equations](https://ssd.jpl.nasa.gov/doc/Park.2021.AJ.DE440.pdf)

An exact pair of finite positive sources shows why the exterior moments alone leave material information undetermined. Keep a unit dumbbell along x. Place an additional unit of mass on six axis sites and eight cube directions on a sphere, with weights 1/15 and 3/40 per site respectively. The odd moments vanish. The second and fourth directional moments are isotropic, with ⟨x²⟩ = 1/3, ⟨x⁴⟩ = 1/5 and ⟨x²y²⟩ = 1/15. Changing the sphere radius from one to two preserves the exterior coefficients through degree four. It increases the polar inertia of the complete body from 5/3 to 11/3. At rest in the same leading external tidal field the second body's angular acceleration is 5/11 of the first. [Exact rational calculation](source.py)

## How large are the competing effects?

The median formal error of a fresh difference is **3.18 mm** assuming independent parent normal points. The NASA record 11 gives shot scatter. For every fresh point the station separately gives the uncertainty of the normal point in its comments. Two differences sharing an Apollo 15 anchor are correlated. Their measurement covariance is W diag(σ²) Wᵀ, where each row of W contains the two negative interpolation weights and one unit entry. Initial orbit, attitude, spin and zero also correlate the forecasts. Clustering early residuals by calendar month gives a median conditional contribution of **1.26 m** per fresh difference. The archived derivatives and 13-parameter covariance reproduce the joint contribution W D C Dᵀ Wᵀ. This calculation holds the material inputs fixed. Halving the propagation step and forcing grid changes the fresh differences by 0.59 mm RMS at the same parameters and 1.03 cm after a separate early refit. [Derivatives](data/sensitivities.npz) · [Refined fit](data/refined_calibration.json) · [Forecast construction](forecast.py)

A coordinate control fits a constant 3-D correction for each of the four other reflectors using only early bracketed residuals on the historical ephemeris. Apollo 15 defines the coordinate reference. This gives the last row in the table. These fitted displacements can absorb other site-dependent errors. Murphy et al. give independent 2.6, 3.0 and 2.5 cm uncertainties for the Lunokhod 1 east, north and vertical coordinates. A displacement of length ε at each endpoint can change a range difference by at most 2ε to first order. [Early coordinate corrections](data/coordinate_control.json) · [Reflector locations and uncertainties](https://arxiv.org/abs/1009.5720)

On 1,551 pre-2019 dates, inserting the historical rotation and its derivative into the rigid Euler equation gives acceleration residuals of 0.55, 0.96 and 0.59 milliarcseconds/day² along the three body axes. Including the instantaneous Earth- and Sun-raised equilibrium inertia tide yields 0.38, 1.32 and 0.41. Halving the derivative interval changes these results by less than 0.007 milliarcseconds/day² RMS per axis. This diagnostic compares equations on the historical solution. It retains a discrepancy on all axes. The laser data here do not identify a unique contribution from mantle deformation, tidal lag, core coupling or the other terms in the historical solution. [Torque calculation](torque_balance.py) · [Axis results](data/torque_balance.json)

## Archive cross-check

NASA announced an Apache Point reprocessing through mid-January 2024. The current CRD2 station files for our fresh interval were produced on **23 June 2025**. All 691 distinct measurements are in that release. EUROLAS and the Paris Observatory provide additional copies. Two October 2022 Paris epochs shifted by five seconds in the revised reduction, within the same two observing sessions and with the same durations. Each exposure enters the score once. The last observation inside the frozen window is on 15 January 2024. [NASA announcement](https://earth.gsfc.nasa.gov/geo/projects/sgp/apache-point/updates/complete-dataset-apache-point-lunar-laser-ranging-station) · [ILRS archive access](https://ilrs.gsfc.nasa.gov/science/scienceContributions/lunar_data.html) · [Paris observations and format](https://polac.obspm.fr/llrdatae2.html) · [Source hashes and overlap](data/archives.json)

All 4,296 exposures in the previous release match by station run and observing interval. The NASA reprocessing adds one early exposure. At **4,251 identical epochs** the time change is 0.88 mm RMS and reaches 24.1 mm. For **45 retimed exposures** we subtracted the change in the historical prediction between the two epochs. Two changes reach **4.44 m** on 6 November 2017 and **3.48 m** on 21 January 2019. The original signed JPL errors were approximately −1 mm and −26 mm on these exposures. Neither date enters the fresh sample. The original calibration and diagnostic scores use the previously archived release. [Run-by-run reprocessing check](data/reductions.json) · [Original APOLLO release](https://zenodo.org/records/7818557)

The [deformable mantle and fluid-core study](../interior/README.md) tests the two material effects separately and together on the 2025 Apache Point observations.

## Reproduction

The live case uses standard Python. To regenerate the forecasts, install this study's requirements and supply the DE421 kernels at the paths used in the [parent study](../README.md). Run from the project root. CDDIS uses public anonymous FTPS. The monthly files are checked against the archive's published SHA-512 entries. The study includes the frozen calibration. The reproduction used OPENBLAS_NUM_THREADS=1 for the orbit fits.

```sh
python3 -S -m simulator check --case lunar-rigid-rotation --table
python3 -m gravity.orbits.lunar_echo.rotation.cddis
python3 -m gravity.orbits.lunar_echo.rotation.archive --out build/lunar-rotation/reproduction
python3 -m gravity.orbits.lunar_echo.rotation.fit --out build/lunar-rotation/fit.json
python3 -m gravity.orbits.lunar_echo.rotation.fit --step .25 --spacing .125 --out build/lunar-rotation/refined.json
python3 -m gravity.orbits.lunar_echo.rotation.forecast --calibration build/lunar-rotation/fit.json --refined build/lunar-rotation/refined.json --observations build/lunar-rotation/reproduction/observations.csv --out build/lunar-rotation/reproduction
python3 -m gravity.orbits.lunar_echo.rotation.reductions --out build/lunar-rotation/reproduction/reductions.json
python3 -m gravity.orbits.lunar_echo.rotation.torque_balance --out build/lunar-rotation/reproduction/torque_balance.json
python3 -m unittest gravity.orbits.lunar_echo.rotation.test_physics
```
