# What Cassini's echoes say about a steady extra pull

NASA timed radio pulses from an Earth station to Cassini and back. The spacecraft's position relative to Saturn was estimated separately using Doppler and onboard optical observations. We reconstructed both radio legs for **196 published entries** from 2004–2014. Six initial Saturn orbit corrections and one radio delay were calibrated on the 110 entries before 2011, with 11 early sky directions as additional controls. We then predicted the 86 later entries, comprising 84 distinct station/time tags. The first direction measurement after the cutoff is also retained with its two signed angular residuals. [JPL range and spacecraft positions](https://ssd.jpl.nasa.gov/dat/planets/cassini_range_avg.txt) · [JPL radio-interferometric directions](https://ssd.jpl.nasa.gov/dat/planets/vlbaobs.txt)

The trial adds a universal relative acceleration $-\lambda\mathbf r$ to the planetary equations. It uses $\lambda=(2.18\pm4.03)\times10^{-27}$ s⁻² from the published Mars supplementary precession. The nominal reference uses zero extra tide and the same early orbit and delay calibration procedure. Both use a conventional relativistic ephemeris for the common gravity, station motion and radio path. The earlier finite radial derivation permits a linear term and leaves its coefficient open. This comparison tests a particular Mars-calibrated member of that family. The Mars estimate came from a global ephemeris using overlapping solar-system data and was published after the cutoff. The split holds out dated Cassini readouts from our Saturn calibration. [Mars-to-Saturn transfer](../README.md) · [Original Mars estimate](https://arxiv.org/abs/1306.5534) · [Historical DE421 solution](https://ipnpr.jpl.nasa.gov/progress_report/42-178/178C.pdf)

| One-way-equivalent metres, later 84 tags | Mars-calibrated extra pull | Zero extra pull |
| --- | ---: | ---: |
| Median absolute residual | **60.84** | **58.01** |
| Mean signed residual, prediction minus observation | −19.10 | −15.96 |
| RMS residual | 128.08 | 126.51 |
| Tags within 180 m | 77 | 77 |

Both miss the project's **30 m median-error target**, chosen from the tracking paper's late-era scatter. Across these tags the two predictions differ by **4.11 m RMS** and at most **8.54 m**. The late median error before any early Saturn correction was **290.45 m**. The early refit helps the forecast substantially. The extra inward pull supplies no robust improvement. Changing ordinary background assumptions can reverse the sign of a freely fitted tide. [All 196 signed ranges and 24 angular components](results/signed.csv) · [Fits and shared calibration changes](results/fits.json) · [Year and model sensitivity](results/sensitivity.csv)

![Cassini range residuals through the early fit and the later forecast. The upper scale is linear within 60 m and logarithmic beyond. The bottom panel shows the direct difference between predictions.](results/forecast.png)

## What is measured and calibrated

JPL provides a corrected round-trip time in seconds, the reception UTC and station, and the Saturn-relative position and velocity at a nearby TDB reflection epoch. The archive documents the plasma, terrestrial atmosphere and spacecraft transponder corrections. It gives no error for an individual reduced range. Three station/time tags occur twice with different reductions. Both enter the calibration with half the total tag weight. We average their signed residuals per tag before scoring the later median and RMS. The simulator also prints each original entry separately. The angular controls have separate published uncertainties in right ascension and declination. We convert the right-ascension time to angle and project it by $\cos\delta$. There is no supplied joint range or astrometric covariance. [Unedited range file](data/cassini_range_avg.txt) · [Unedited sky file](data/vlbaobs.txt)

Hees and colleagues worked with an earlier set of 166 orbit segments. They rejected 35 with residuals larger than 180 m and used 15, 11 and 30 m scatter scales in successive eras for the remaining 131. Their before-launch spacecraft-delay constraint was ±10 ns, equivalent to ±1.499 m in one-way range. We use these as calibration scales. The published 30 m is an RMS on a screened sample, so our median criterion on unscreened future records is an engineering comparison, with no associated significance level. Every released record remains available. The published MOND measurement $Q_2=(3\pm3)\times10^{-27}$ s⁻² describes a **trace-free** quadrupole aligned with the Galaxy. The isotropic $\lambda$ here contributes equal gradients in all directions. [Hees et al., data selection, fit and force law](https://arxiv.org/pdf/1402.6950)

The fit uses Huber loss on each early range with transition at 1.5 times its era scale. Sky errors and the radio-bias constraint have quadratic loss. Repeated tag weights sum to one. The fitted parameters are Saturn's three barycentric positions in km and three velocities in km/Julian year at 2007-01-01 00:00 TDB, plus a common bias in metres. The external Mars uncertainty is shared by all predictions. Varying it by one quoted error and repeating both orbit and bias fits moves a held-out prediction by up to 15.79 m. [Live fitting code](fit.py) · [Both coefficient vectors](results/fits.json)

## The radio path and the planetary response

We solve each leg from the receiving station's rotating Earth position, the Saturn system barycentre and the released spacecraft state propagated to reflection. The nominal delay includes mass-dependent Shapiro terms, station motion and the topocentric TT–TDB rate difference. The calculation uses the dated station coordinates for DSS-65. At Goldstone DSS-24/25/26, subtract the listed 77 µs from the receive time to get antenna arrival. Restore twice this nominal path delay to the modeled equipment-to-equipment round-trip time. Omitting the latter gives a station-group offset near **23.08 km**. The archive explicitly identifies the receive delay. The equal uplink convention is inferred from the station layout and checked on the early data. The separate DSS-25/Juno study documents the historical 154 µs round-trip convention and its dependence on hardware and radio band. An additional common offset for the three affected stations fits just **+3.92 m** for the early zero-tide solution. [Station conventions and coordinates](https://ssd.jpl.nasa.gov/dat/planets/stations_19jul2013.txt) · [Independent DSN station-delay measurement](https://ipnpr.jpl.nasa.gov/progress_report/42-217/42-217B.pdf) · [Two-leg calculation](light.py)

We propagate the linear perturbation of ten gravitationally interacting bodies about their dated DE421 positions. These are the Sun and nine planetary-system barycentres, including Pluto and the Earth–Moon barycentre. The force on each system from the trial is $-\lambda(\mathbf x_i-\mathbf x_{\rm cm})$, so the added relative acceleration of each pair is exactly $-\lambda(\mathbf x_i-\mathbf x_j)$. The Jacobian of the Newtonian mutual forces propagates orbit corrections and the trial force together. Project Saturn at reflection and Earth at transmission and reception through the implicit light-time equations. The optional isotropic constant-curvature metric adds a direct path and station-clock change below $3\times10^{-9}$ m per $10^{-27}$ s⁻² here. The dominant signal is orbital. In the constant-curvature interpretation the axial tide is $k=-\lambda$ and the continuum cosmological term would be $\Lambda=-3\lambda/c^2$. The finite patch uses independent boundary units. Identifying either coefficient with a cosmological measurement would require a physical transfer law. We hold the spacecraft trajectory relative to Saturn and Earth’s offset from the Earth–Moon barycentre fixed. The differential calculation omits asteroid and relativistic force derivatives and lacks the full global ephemeris covariance. The DE421 baseline itself contains conventional relativistic dynamics. [Ephemeris used](https://ipnpr.jpl.nasa.gov/progress_report/42-178/178C.pdf) · [Coupled force and readout derivatives](response.py)

The model output stores the observed and predicted **excess over the same nominal DE421 range** in one-way metres, $c\,\Delta t/2$. This avoids rounding away metre signals when displaying ranges of order a trillion metres. The raw measured round trips remain in seconds. Each angular residual is in milliarcseconds. The complete finite geometry and fit use floating-point astronomy. The separate local-clock proof uses rational enclosures. [Dated transfer columns and reduction baseline](data/design-de421.csv) · [All scored and calibration records](results/signed.csv)

## How well is the extra force identified?

The freely fitted early coefficient is **−28.84** in units of $10^{-27}$ s⁻². Leaving out one early calendar year at a time gives −40.99 to −19.59, with a year-deletion jackknife scale of 17.10. Fitting one additional solar mass parameter gives **+12.03**. Freeing the common radio bias gives **+106.64**. Thus a formal error conditional on one set of fixed background parameters would understate the model dependence. Earth’s extra six orbit parameters, an independent Galactic quadrupole parameter, the separate cable-group correction, range-only controls, and a conventional least-squares fit to all the early outliers are included in the sensitivity file. The ordinary least-squares forecast has errors over a kilometre. [Calibration and sensitivity table](results/sensitivity.csv) · [Free tide under each assumption](results/fits.json)

The 2013 median errors reach 105.4 and 97.3 m. These common discrepancies exceed the force signal. Using the newer DE440s ephemeris gives 19.5 and 16.7 m for the full late median. DE440 already incorporates later Cassini tracking and supplies a retrospective reconstruction check. The scored reference remains the pre-cutoff DE421. Reducing the ephemeris-force interpolation grid from two days to half a day changes either nominal later prediction by less than 0.00004 m. Independent numerical checks differentiate the full pair forces, hide the measured durations while reconstructing the radio paths, and recover the same early robust fit using a separate optimizer. [DE440 fit and its Cassini data](https://ssd.jpl.nasa.gov/doc/Park.2021.AJ.DE440.pdf) · [Numerical controls](test_numerical.py)

## Reproduction

The archived transfer columns let the standard library reread every measurement, fit the orbits and rerun the forecast offline. The simulator returns status 1 for the two missed targets. The analysis command also writes the sensitivity table and signed predictions.

~~~sh
python3 -S -m unittest simulator.test_free_clock
python3 -S -m simulator check --case cassini-echo-tide --json
python3 -S -m gravity.orbits.linear_tide.cassini.analyse --out build/cassini/replay
~~~

To regenerate the transfer from the ephemeris, use the [Mercury astronomy environment and JPL kernel download](../../mercury/README.md). The optional modern and finer-grid reductions reproduce the two additional control rows in the shipped sensitivity table. The numerical test below uses the same DE421 kernel under build/mercury. For the unedited files the SHA-256 digests are recorded alongside the model kernel.

~~~sh
py=build/mercury-env/bin/python
mkdir -p build/cassini
"$py" -m gravity.orbits.linear_tide.cassini.reduce --kernel build/mercury/de421.bsp --out build/cassini/de421.csv
"$py" -m gravity.orbits.linear_tide.cassini.reduce --kernel build/mercury/de440s.bsp --step 4 --out build/cassini/de440s.csv
"$py" -m gravity.orbits.linear_tide.cassini.reduce --kernel build/mercury/de421.bsp --step 0.5 --out build/cassini/fine.csv
"$py" -m gravity.orbits.linear_tide.cassini.analyse --design build/cassini/de421.csv --modern build/cassini/de440s.csv --finer build/cassini/fine.csv --out build/cassini/rebuilt --plot
"$py" -m unittest gravity.orbits.linear_tide.cassini.test_numerical
~~~

| Input | SHA-256 |
| --- | --- |
| cassini_range_avg.txt | af02124b540d51c97cbfc4b065c907e256210e5a487ea5f540a0fda7a4fdfed5 |
| vlbaobs.txt | 1dd130e59918d5db82aa83525869a3f1d66110e320524387fc0a41434a736d84 |
| de421.bsp | 08b20db2ae22488650641c5a9033e5bfda4b1c4b440cfeaf20f621cfa18ecdb3 |
