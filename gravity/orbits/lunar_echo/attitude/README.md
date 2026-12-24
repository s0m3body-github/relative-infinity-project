# Two stations measure the Moon’s orientation in 2026

The [combined rotation on the original 358 contrasts](rotation.md) now has its own simulator case. It retains the failed rigid calculation and the separate adverse 2025 campaign.

Earth’s equatorial bulge twists the Moon because the lunar mass distribution departs from a sphere. Adding this interaction to the mantle and core model brings the error on a new set of reflector differences from **24.66 to 7.76 cm at Apache Point** and from **28.50 to 8.42 cm at Grasse**. With the relativistic spin term also enabled, the frozen forecasts give **7.78 and 8.45 cm**. Both meet the 10 cm criterion. Historical JPL DE421 gives **6.01 and 5.69 cm** using the same telescopes, reflectors and light-time calculation. [Forecast protocol](protocol.md) · [Frozen predictions](data/forecasts.csv) · [NASA and international lunar laser ranging data](https://ilrs.gsfc.nasa.gov/science/scienceContributions/lunar_data.html)

![Laser range errors by observation date and equal-night errors by torque model at Apache Point and Grasse](station_residuals.png)

## Which change predicts the measured ranges?

The comparison is target range minus a linear interpolation between the two neighboring Apollo 15 returns that night. A constant station delay cancels exactly. Squared signed errors are averaged first within each UTC date and then across dates, giving each night the same influence. Each range is the one-way equivalent of a two-way station-clock time. The fitted Apache bias enters the early state calibration. The archived time columns contain the physical clock model at each station. The bracket weights sum to zero, so adding a constant calibration to all three times gives the same scored result. Timestamps, reflector IDs, telescope configuration, and weather were available before scoring. The six dynamical forecasts, DE421, orientation substitutions and time-step controls were written and hashed before the 2026 travel times were extracted. The observations were already public when this retrospective forecast was made. [Forecast digests](data/freeze.json) · [Complete observation selection](data/observations.csv) · [Evaluation](records.py)

| Early calibration and later propagation | Apache Point, cm | Grasse, cm |
| --- | ---: | ---: |
| Previous mantle and core | 24.66 | 28.50 |
| Earth J₂ interacting with the lunar figure | 7.76 | 8.42 |
| Relativistic precession alone | 24.66 | 28.50 |
| Both terms, primary | **7.78** | **8.45** |
| Precession with reversed sign, alone | 24.66 | 28.52 |
| Both terms with reversed precession | 7.73 | 8.38 |
| Primary orbit with historical JPL orientation | 6.28 | 5.79 |
| JPL orbit with primary orientation | 7.70 | 8.31 |
| Historical DE421 orbit and orientation | 6.01 | 5.69 |

Changing only the sign of precession in the two combined calibrations moves individual predictions by 0.94 and 0.95 mm RMS. Halving the time step and forcing-grid spacing at fixed parameters moves them by 0.89 and 0.87 mm. The observations support the extended-figure interaction. They have little leverage on the spin-transport sign. Substituting historical JPL orientation brings both errors within 0.3 cm of the full JPL calculation. The smooth Hajduch exterior and GR share the gravitational and optical coefficients in these six models. DE421 uses a different, historical dynamical solution. [Force and torque implementation](physics.py) · [DE421 ephemeris and lunar orientation](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/a_old_versions/de421_lunar_ephemeris_and_orientation.pdf)

The earlier Apache Point campaign motivated this change. Revisiting its 79 already scored contrasts gives 25.75 cm for the previous model, 10.07 cm for the figure interaction, 10.10 cm for both terms and 8.46 cm for DE421. The combined model still misses 10 cm on those 2025 observations. [Signed 2025 diagnostic](data/diagnostic_2025.csv) · [Original 2025 test](../interior/README.md)

## Two independent torque switches

Let \(r\) be the Earth–Moon distance, \(n\) the unit direction from Earth to Moon, \(p\) Earth’s pole, \(z=n\cdot p\), and \(I\) the trace-free part of the Moon’s inertia in units of \(M_M R_M^2\), all vectors expressed on the same axes. Define the terrestrial quadrupolar potential \(\Phi_2=GM_E J_2 R_E^2(3z^2-1)/(2r^3)\). Taylor expansion across the Moon gives the interaction per unit lunar mass
\[
U=-\frac{R_M^2}{2}\sum_{ij} I_{ij}\partial_i\partial_j\Phi_2
=-\frac{GM_E J_2 R_E^2 R_M^2}{4r^5}
[6p\cdot Ip-60z\,p\cdot In+(105z^2-15)n\cdot In].
\]
The trace cancels because the external potential is harmonic. Varying the relative displacement gives the relative acceleration, with the recoil factor \((M_E+M_M)/M_E\). Varying the mantle orientation gives the torque. The delayed tide contributes its instantaneous inertia to the interaction, held fixed in this virtual displacement. The body-frame equations allocate the external figure torque to the mantle and transmit torque to the core through the existing core boundary law. Earth’s orientation remains an external input. Tests compare both variations with finite differences and compare the potential with direct averaging over two separated point masses. [Virtual-work checks](test_physics.py) · [Previous material assumptions](../interior/README.md)

For the second switch we implement the Earth-to-Moon velocity and Earth-to-Moon and Sun-to-Moon position vectors in equation 44 of Park et al. With \(\gamma=1\), the printed body-frame angular velocity is \(L\,3\mathbf v_{EM}\times(GM_E\mathbf r_{EM}/r_{EM}^3+GM_S\mathbf r_{SM}/r_{SM}^3)/(2c^2)\). Equations 43 and 45 add \(\nu\times H\) to each body-frame momentum derivative. The material quaternion advances with the mantle spin. Reversing this addition tests its sign in our axes. A single gyroscope’s active parallel transport uses inward gravitational acceleration and its own velocity. Applying that result to two extended bodies in a geocentric frame requires additional frame and material assumptions. [Park et al., equations 43–45](https://ssd.jpl.nasa.gov/doc/Park.2021.AJ.DE440.pdf) · [Active gyroscope transport](../../geodetic/README.md)

Every revised model refits the same 3,676 Apache Point transmissions through 24 December 2018 on 503 nights. The fifteen parameters are the starting orbit, mantle attitude and spin, a station bias, a mantle lag and a core-friction multiplier. Each variant keeps the same historical core spin seed. GRAIL supplies the potential Love number, DE421 the permanent moments and Earth’s \(J_2=0.001082625305\). The strengths of the two new interactions are fixed. The primary fit gives a lag of \(0.09610\pm0.00037\) day and friction \(1.0245\pm0.0099\) times the historical value, with early calendar-month cluster errors conditional on the adopted material model. [Primary calibration and full parameter covariance](data/combined.json) · [Independent GRAIL gravity determination](https://doi.org/10.1002/jgre.20097)

## Telescopes, errors and shared anchors

The 37 available monthly target files in the January–October archive edition yield 112 green Apache Point returns on 19 dates and 269 infrared Grasse returns on 21 dates. Of these, 33 and 128 from other reflectors have both Apollo 15 anchors, on 9 and 14 dates respectively. The latest selected returns are 3 July and 17 July. Both stations use transmission epochs and report station-system corrections as applied, with refraction still to be modelled. We use 532.0 and 1064.2 nm, the reported surface meteorology interpolated in time, dated terrestrial station positions and IERS Bulletin B orientation. Some Grasse sessions span most of a calendar day. The extractor resolves seconds of day against both session boundaries. [Archive inventory and hashes](data/archive.json) · [ILRS format](https://ilrs.gsfc.nasa.gov/data_and_products/formats/crd.html) · [Biskupek, station positions and velocities, Tables 6.1–2](https://dgk.badw.de/fileadmin/user_upload/Files/DGK/docs/c-742.pdf) · [IERS optical path delay](https://iers-conventions.obspm.fr/content/chapter9/icc9.pdf)

All 33 Apache differences have three quoted parent uncertainties. Their median propagated measurement error is 5.79 mm. The Grasse files give shot scatter and counts. They supply no separate uncertainty for these normal points. Dividing shot scatter by the square root of the number of photons and propagating it gives a **photon-counting-only** median of 4.90 mm. Shared early-fit uncertainty contributes a median of 10.60 mm at Apache and 9.74 mm at Grasse. The covariance archive gives the complete calibration covariance across both stations, the within-station anchor weights and the measurement covariance where known. This derivative calculation uses the two-leg line of sight at the primary bounce point and holds station and material inputs fixed. Uncertainty in measured Earth orientation or telescope calibration is outside that matrix. [Joint calibration and measurement covariances](data/covariance.npz) · [Propagation calculation](uncertainty.py)

The primary model’s mean-square reduction against the previous model is 0.0548 ± 0.0227 m² at Apache and 0.0741 ± 0.0190 m² at Grasse, using paired nights. Clustering by calendar month gives standard errors of 0.0137 and 0.0278 m², from five and six months. The primary model’s excess over DE421 is 0.00244 ± 0.00168 and 0.00390 ± 0.00122 m² using paired nights. The two stations view the same Moon and share the early fit. [Per-station statistics](records.py)

## Reproduction

The two live cases use the bundled records and standard Python. To regenerate trajectories, use the parent rotation study’s scientific environment and DE421 kernels. The archive verifies the NASA checksums during download. The forecast needs the five new early calibrations and the existing control. Later archive revisions can be identified against the bundled hashes. [Dependencies and kernel paths](../rotation/README.md#reproduction)

The reproduction used Astropy 7.2.4, NumPy 1.26.4, SciPy 1.16.3, Numba 0.68.1, jplephem 2.24 and astropy-iers-data 0.2026.11.23.0.35.53. The Bulletin B file eopc04.1962-now had SHA-256 fff45b0b3e7aba9e17173200f493ebc1fa50779ca2a6417b902ace25dcc0a90c.

~~~sh
python3 -S -m simulator check --case lunar-axis-apache --table
python3 -S -m simulator check --case lunar-axis-grasse --table
export OPENBLAS_NUM_THREADS=1
python3 -m gravity.orbits.lunar_echo.attitude.archive --download
for variant in figure precession combined reversed combined_reversed
do
    python3 -m gravity.orbits.lunar_echo.attitude.fit "$variant"
done
python3 -m gravity.orbits.lunar_echo.attitude.forecast
python3 -m gravity.orbits.lunar_echo.attitude.archive --observations
python3 -m gravity.orbits.lunar_echo.attitude.uncertainty --data build/lunar-attitude
python3 -m gravity.orbits.lunar_echo.attitude.diagnostic --out build/lunar-attitude/diagnostic_2025.csv
python3 -m unittest gravity.orbits.lunar_echo.attitude.test_physics
~~~
