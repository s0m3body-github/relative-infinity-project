# Mercury's orbit from Earth

On two smooth mesh families the general Hajduch edge law gives Mercury’s Schwarzschild advance at first curvature order. It gives **42.98 arcseconds per Julian century** for the Sun's spherical relativistic contribution. In a separate calculation we propagated Mercury and predicted **220 later Deep Space Network range measurements** with a **1.99 m RMS error**. General relativity gives the same forecast with the same planetary forces and calibrations. The original linear clock rule gives **8.52 km RMS** under otherwise matched assumptions. The derivation and the range reconstruction test different parts of the claim. [Field derivation and finite-cell limitation](field.md) · [Dated observations](data/messenger.txt) · [Signed residuals and computed light times](results/ranges.csv)

A second route derives the orbital coefficient from a material rate, two-ended light transport and coherent motion. It gives 42.9806 arcseconds per century for reciprocal transfer and 46.5623 for two checks on the same orbit. [Derivation and scope](../../../foundations/local_dynamics/contact_clock/derivation.md#what-a-moving-clock-predicts)

## What follows from the field equation

All 15 unrestricted edge directions enter the local calculation. Their ten metric combinations give the Einstein tensor on every algebraic curvature input on both tested tilts. Five further combinations require explicit edge corrections, even in vacuum. Solving the selected static spherical equations with a Newtonian mass and a distant clock gives $N^2=g^{RR}=1-2GM/(Rc^2)$. The point-particle action then gives the Schwarzschild test orbit. The $u^2$ clock coefficient measured by Mercury follows from those equations. An actual finite solar mesh would still require consistent global boundary and source data, stability during the trajectory and a refinement error on a physical record. [Exact calculation](field_limit.py) · [All-edge certificate](data/field.json) · [Physical assumptions](field.md)

Park and colleagues fitted MESSENGER radio ranging together with an independent Cassini constraint on spatial curvature. They inferred $\beta-1=(-2.7\pm3.9)\times10^{-5}$. The smooth Hajduch branch and GR both give zero, a prediction-minus-fit residual of $+2.7\times10^{-5}$, or 0.69 quoted errors. The original clock rule gives $+0.5$ and a leading advance of 35.82 arcsec per century. Park's total advance along Mercury's mean orbit plane was $575.3100\pm0.0015$ arcsec per century. Its inferred solar gravitoelectric term was $42.9799\pm0.0009$. Planetary perturbations supply most of the total. These two rates, the published parameter fit and our ranging analysis reuse Mercury tracking. [Park et al.](https://dspace.mit.edu/entities/publication/376acd74-0228-439d-ba96-2fef07d91acf) · [Breakdown in Table 3](https://fileserver-az.core.ac.uk/download/pdf/83235115.pdf#page=6) · [Earlier calibrated clock rule](../../static_fields/finite_gravity_candidate.md#what-existing-observations-say-about-the-rules)

## The measurement and forecast

The public JPL table contains 813 round-trip light times from 13 stations, from 4 April 2011 to 18 March 2015. The radio signal left a terrestrial station, was returned by MESSENGER and was timed on Earth. JPL adjusted the range to Mercury's center using a Doppler-derived spacecraft orbit. The release includes the tracking team's corrections for the radio path through the atmosphere and solar plasma and for electronic delays. Its stated typical station calibration uncertainty is 7 ns per pass, with about 2 ns of receiver noise. In one-way equivalent distance their quadrature is about 1.09 m. Spacecraft reconstruction and propagation introduce other correlated errors. The team released one reduced range per pass. [JPL observation file and calibration notes](https://ssd.jpl.nasa.gov/dat/planets/messenger.txt) · [Station coordinates](https://ssd.jpl.nasa.gov/dat/planets/stations_19jul2013.txt) · [DSN light-time formulation](https://descanso.jpl.nasa.gov/monograph/series2/Descanso2_all.pdf)

We set the time split at 1 January 2014. The first 593 passes, ending 14 November 2013, determine Mercury's three initial position components, three velocity components and one constant range bias. Each force model gets its own seven parameters, unweighted across passes. From 27 January 2014 through 18 March 2015 the 220 measured values only enter scoring. This is a retrospective holdout. Earth orientation and JPL's spacecraft-to-center and media calibrations are inputs also on the later dates. We have not reconstructed MESSENGER's trajectory from raw Doppler. [Reconstruction](ranges.py) · [Initial-state fit and propagation](tracking.py)

The observing station moves during the round trip. We use its dated crustal coordinates and velocity, historical Earth orientation, and the station's topocentric TT–TDB conversion. We subtract the specified 77 microseconds from the **reception epoch** for the 370 affected Goldstone records. Each leg has its own epochs, endpoint positions and gravitational propagation delay. The solar term includes the usual near-conjunction denominator correction. Small-body and Mercury self-delays, Earth loading and solid Earth tides are omitted. For the primary forecast the initial-state fit uses the linear sensitivity of range to target position. The final score solves both light paths again on the newly propagated trajectory. The full and linearized ranges differ by at most 5 mm for the two fixed-law runs. All quoted range residuals are **predicted minus measured**, multiplied by $c/2$ to give metres. [Tracking protocol and light time](ranges.py) · [Per-pass results](results/ranges.csv)

We integrate Mercury in barycentric TDB coordinates. The Sun, the seven other planets, the Moon, the Pluto system and 343 asteroids follow JPL's DE430 trajectories and use its mass parameters. Mercury's motion is integrated with the point-mass parametrized post-Newtonian equations, Newtonian asteroid gravity, the solar quadrupole and solar spin. The initial reference trajectory comes from DE430. Subtracting a smooth reference from the integrator state also subtracts its second derivative from the acceleration, leaving the equation for the complete orbit unchanged. Both fixed-law cases use $\gamma=1$. Hajduch supplies the spherical $\beta=1$. The many-body terms, solar spin force, shared matter and radio propagation are conventional inputs. The original rule is tested by changing $\beta$ to 1.5 in the Mercury propagation while preserving the same forcing ephemeris. DE430 used MESSENGER's first orbital year, before any forecast dates. DE421 predates the orbital tracking campaign. DE440 used the campaign and provides a check of the range reconstruction. [DE430 model and data span](https://tda.jpl.nasa.gov/progress_report/42-196/196C.pdf) · [DE421](https://tda.jpl.nasa.gov/progress_report/42-178/178C.pdf) · [DE440](https://doi.org/10.3847/1538-3881/abd414)

| Orbit or calibration | Early RMS (m) | Later signed mean (m) | Later RMS (m) |
| --- | ---: | ---: | ---: |
| DE421 as published, before the orbital campaign | 251.95 | +110.47 | 242.34 |
| DE430 as published, using the first orbital year | 36.13 | −9.31 | 40.79 |
| Hajduch smooth exterior, independent solar shape | 0.75 | −0.16 | 1.99 |
| GR, same forces, initial-state calibration and solar shape | 0.75 | −0.16 | 1.99 |
| Original linear clock rule, separately calibrated initial state | 3,262.80 | −595.75 | 8,515.97 |
| Common exterior, solar shape also calibrated on early passes | 0.55 | −0.05 | 0.94 |
| DE440 as published, including the later campaign | 1.44 | +1.12 | 1.68 |

![Three time series of signed range residuals. The corrected orbit follows the later observations to metres, while the original linear clock rule misses by kilometres.](results/mercury_ranges.png)

## Can a tracking station's delay explain the linear-clock failure?

Each of the 13 stations in the forecast interval gives a much larger RMS error for the original linear clock rule. The range is **2.71–13.52 km** across stations for that law and **0.41–3.09 m** for GR. The full data give **8,515.97 m** and **1.99 m** respectively. Both used the same independent solar shape, other bodies, propagation model and early tracking data. Each law had its own initial Mercury state and one fitted range bias. The 220 later passes across stations share the same orbit and spacecraft corrections. [JPL times and delay calibrations](https://ssd.jpl.nasa.gov/dat/planets/messenger.txt) · [Per-station results](results/station-controls.csv)

We also allow *each* station its own arbitrary additive delay and linear trend in the range residual. On each transmitter/receiver pair take the first and last forecast visits and the interior visit nearest their calendar midpoint. The dates alone choose the triple. With residuals r and w = (t₂−t₁)/(t₃−t₁), the combination D = r₂ − (1−w)r₁ − wr₃ cancels every such trend exactly. The absolute weights sum to two. At least one of the three corrected passes must therefore still be wrong by at least |D|/2, even if the offset and drift could be chosen after seeing all the readings.

Station 35 gives **D = −27,735.17 m** for the linear clock rule and **−3.45 m** for GR on 22 October 2014, 14 January 2015 and 14 March 2015. The old rule leaves an error of **at least 13.86 km** on one of those three passes. Even the weakest of the 13 station bounds exceeds **206 m** for that law. The largest absolute GR contrast anywhere is 5.43 m. The arithmetic uses exact fractional timestamps and range differences from the archived forecasts and JPL measurements. The lower bound concerns the residual left after any such correction. Spacecraft orbit reconstruction, shared planetary inputs and changes in the solar propagation model have separate systematics. Park et al.'s global fit also gives a second-order gravity coefficient near GR’s value. It reuses Mercury tracking. [Dates and both signed contrasts](results/station-controls.csv) · [Exact calculation](station_calibration.py) · [Park et al.](https://dspace.mit.edu/entities/publication/376acd74-0228-439d-ba96-2fef07d91acf)


The empirical distinction is visible even after allowing the original model a fitted range bias of about −1.13 km. The fixed modern branch uses −0.77 m. Its largest later residual is 5.24 m. Dropping the 343 asteroid forces and refitting the initial state increases the later RMS to 37.76 m. An integration using the older DE421 major-body inputs without direct asteroid forces gives 34.82 m. The direct DE440 range reconstruction across all 813 passes gives 1.51 m RMS. The two matched modern model residuals and their direct difference are retained at every date. [Numerical results and controls](results/summary.json)

## How much does the Sun's shape matter?

Independent solar oscillation measurements give $J_2=(2.18\pm0.06)\times10^{-7}$ and angular momentum $(1.900\pm0.015)\times10^{41}\ {\rm kg\,m^2/s}$. We use their central values in the primary orbit. Moving the common $J_2$ down and up by one quoted error and refitting the seven training parameters gives later RMS errors of **2.84 m and 1.31 m**, respectively. Holding $\beta=\gamma=1$, the early-pass sensitivity plus the independent shape prior gives $J_2=2.2664\times10^{-7}$, 1.44 quoted solar errors above the prior center. A fresh orbit at this value forecasts the later passes to **0.94 m RMS**. This additional training calibration is shared with GR. The average and RMS over dates describe forecast accuracy. The points share orbital and instrumental errors. [Pijpers, helioseismic measurements](https://arxiv.org/pdf/astro-ph/9804258) · [Shape calibration](solar_shape.py)

We also let $\beta$ vary while keeping $\gamma=1$ and the shape fixed. The early passes alone give $\beta-1\simeq-7.8\times10^{-5}$ at the central shape. Grouping the training residuals by calendar month gives a conditional standard error of $0.9\times10^{-5}$. Grouping by quarter gives $0.8\times10^{-5}$. At the lower and upper independent shape values the estimates move to $-13.1$ and $-2.5$, respectively, in units of $10^{-5}$. The central-shape fitted-$\beta$ orbit scores 0.96 m on the later passes. The large shape dependence, fixed planetary ephemeris, fixed spin and light-time model limit any gravity inference. Park's joint ephemeris result with Cassini supplies the primary parameter comparison. [Fit and cluster calculation](tracking.py) · [All sensitivity results](results/summary.json)

Halving both the integration step limit and the perturbing-body interpolation spacing from the primary settings changes the fixed prediction by at most 0.09 m across the 813 dates. Doubling both changes it by at most 0.15 m. These are empirical resolution checks of the orbital integrator. A full Hajduch field-to-range error bound remains unknown. The [horizon study](../../../foundations/process_budget/horizons.md) tests a separate question about directed propagation in strong fields.

## Reproduction

The lightweight simulator cases run from the project root using the standard library. The range case re-scores the independently archived computed clock durations against the original JPL text, using the published DE430 range as a common zero. Its criterion is improvement over the unadjusted pre-holdout DE430 forecast. The orbital integration below regenerates the clock durations. The perihelion case scores the published dimensionless $\beta-1$.

~~~sh
python3 -S -m simulator check --case mercury-range --table
python3 -S -m simulator check --case mercury-linear-clock --json
python3 -S -m gravity.orbits.mercury.station_calibration > build/mercury-station-controls.csv
python3 -S -m simulator check --case mercury-perihelion --json
python3 -S -m unittest simulator.test_mercury
~~~

For the rational edge calculation use the [vacuum-wave dependencies](../../vacuum_wave/requirements.txt). For the range work use the [astronomy requirements](requirements.txt) and Python 3.12. The input directory holds the unedited JPL observations, station coordinates and mass-parameter headers. The project keeps the large ephemeris files under build/. [DE421 header](https://ssd.jpl.nasa.gov/ftp/eph/planets/ascii/de421/header.421) · [DE430 header with asteroid masses](https://ssd.jpl.nasa.gov/ftp/eph/planets/ascii/de430/header.430_572) · [DE440 mass parameters](https://ssd.jpl.nasa.gov/astro_par.html)

~~~sh
python3 -m venv build/mercury-field
build/mercury-field/bin/pip install -r gravity/vacuum_wave/requirements.txt
build/mercury-field/bin/python -m gravity.orbits.mercury.field_limit --out build/mercury/field.json
cmp build/mercury/field.json gravity/orbits/mercury/data/field.json
build/mercury-field/bin/python -m unittest gravity.orbits.mercury.test_field_limit
python3 -m venv build/mercury-env
build/mercury-env/bin/pip install -r gravity/orbits/mercury/requirements.txt
py=build/mercury-env/bin/python
work=build/mercury
mkdir -p "$work"
planets=https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets
curl -fLsS "$planets/a_old_versions/de421.bsp" -o "$work/de421.bsp"
curl -fLsS "$planets/de430.bsp" -o "$work/de430.bsp"
curl -fLsS "$planets/de440s.bsp" -o "$work/de440s.bsp"
ast=https://ssd.jpl.nasa.gov/ftp/eph/small_bodies/asteroids_de430/ast343de430.bsp
"$py" -m jplephem excerpt 2011/1/1 2016/1/1 "$ast" "$work/asteroids.bsp"
"$py" -m unittest gravity.orbits.mercury.test_tracking
"$py" -m gravity.orbits.mercury.ranges --kernels "$work" --out "$work"
track() { "$py" -m gravity.orbits.mercury.tracking --kernels "$work" --input "$work" "$@"; }
track --out "$work/final" --profile-beta
track --out "$work/lower" --j2 2.12e-7 --profile-beta
track --out "$work/upper" --j2 2.24e-7 --profile-beta
track --out "$work/fine" --step 0.375 --spacing 0.125
track --out "$work/coarse" --step 1.5 --spacing 0.5
track --out "$work/without" --omit-asteroids
track --out "$work/early" --background de421
"$py" -m gravity.orbits.mercury.solar_shape --kernels "$work" --input "$work" --nominal "$work/final" --lower "$work/lower" --upper "$work/upper" --out "$work/shape"
"$py" -m gravity.orbits.mercury.report --nominal "$work/final" --shape "$work/shape" --control low-J2 "$work/lower" --control high-J2 "$work/upper" --control fine "$work/fine" --control coarse "$work/coarse" --control no-asteroids "$work/without" --control DE421 "$work/early" --out "$work/results"
"$py" -m gravity.orbits.mercury.figure "$work/results/ranges.csv" "$work/results/mercury_ranges.png"
~~~
