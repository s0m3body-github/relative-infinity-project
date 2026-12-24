# Can the white dwarf in J0348 explain the radio discrepancy?

**A field that carries only a change in clock rate loses too little orbital energy.** Its independently fixed strength gives −40.18 femtoseconds per second for the change in this binary’s orbital period. Radio observations give −218.24 ± 7.00 after correcting for the system’s motion. Even the closest ends of the calibration and measurement ranges miss by **160.18 fs/s**. This tests the specific scalar radiation law whose strength was fixed by ordinary attraction. [Derivation of the one-sixth power](../../kick/README.md) · [Final radio measurement](https://doi.org/10.3847/2041-8213/adc25e)

The newer Hajduch rule also carries the direction of material stress. It and GR give **−241.08 fs/s** on the same new optical calibration. They predict too much decay by **22.83 fs/s** at the central values. Their wider forecasts reach the measured band. The original 2013 optical mass still gives −259.30 fs/s and fails its frozen test. This experiment distinguishes the two Hajduch rules. The two directional calculations make the same leading prediction here. [Original optical campaign](https://arxiv.org/abs/1304.6875) · [Original mass and Double Pulsar control](../observations.md)

| Radiation law and mass input | Central forecast (fs/s) | Forecast over stated inputs (fs/s) | Forecast minus measurement (fs/s) |
| --- | ---: | ---: | ---: |
| Clock-rate field, refitted spectra | −40.18 | −43.50 to −36.99 | +178.06 |
| Directional Hajduch, refitted spectra | −241.08 | −261.00 to −221.96 | −22.83 |
| GR, identical spectra and mass inputs | −241.08 | −261.00 to −221.96 | −22.83 |
| Directional Hajduch or GR, published 2013 mass and ratio | −259.30 | −278.76 to −240.62 | −41.06 |

The radio comparison band is −232.81 to −203.68 fs/s. For the new optical rows, the calculation varies temperature and surface gravity together on the measured spectral contour, then allows two local stellar-table errors and two velocity-ratio errors. These allowances test feasibility. A separate joint likelihood measures how much the optical and radio readings pull against each other. [Statistical assumptions and individual controls](method.md#how-much-agreement-do-the-data-permit)

![The hydrogen lines and the surface gravity recovered from each night, with the orbital decay and independent parallax for both radiation laws.](results/j0348-optical-radio.png)

## What the starlight measures

The widths and depths of the hydrogen absorption lines constrain the companion’s temperature and surface gravity. The 25 selected VLT exposures give **10,229 ± 52 K** and **log g = 5.880 ± 0.065** in the chosen one-dimensional hydrogen atmosphere. The two observing nights separately give 5.877 and 5.880. Allowing extra curvature in the continuum gives 6.000 and predicts withheld wavelength bins almost equally well. The stars used to calibrate the spectrograph, the exposure selection and the optical fit all precede the radio comparison. [Measured spectral bins](results/line-bins.csv) · [Atmosphere grid](https://warwick.ac.uk/fac/sci/physics/research/astro/people/tremblay/modelgrids/)

With a published convection correction and helium white-dwarf evolutionary tracks, the fitted mass is **0.16473 solar masses**. One explicit spectral solution at 10,180 K and log g = 5.770, with velocity ratio 11.421, predicts **−231.42 fs/s** without shifting the stellar track. The best-fit optical solution still favours faster decay. Fixing both the reconstructed central velocity ratio and the central track and demanding the exact radio mean would require 0.15518 solar masses. That choice costs 116 in scaled spectral χ² on the cool branch. [Fits, alternative continua and tracer uncertainties](results/fits.json) · [Stellar mass calibration](https://doi.org/10.26093/cds/vizier.35570019)

A second published atmosphere calculation tests how much the mass depends on the stellar model. On the common gravity range, the Warwick spectra predict held-out optical bins better than OpenWD by 41–45 in total χ². OpenWD’s best linear-continuum fit reaches its grid boundary, log g = 6.0. With a quadratic continuum it gives 6.273 and an uncorrected-track decay of −271.05 fs/s. The independent alternative increases the shared central discrepancy. [Comparison on identical photons](method.md#comparison-with-an-independently-computed-atmosphere) · [OpenWD model grid](https://github.com/kareemelbadry/OpenWD)

## Can a distance determine which mass is right?

Brightness supplies an angular radius. Sloan gives **0.1729 ± 0.0078 microarcseconds** and Pan-STARRS gives **0.1752 ± 0.0049**, conditional on the fitted atmosphere and extinction law. Gaia DR4 supplies an independent signed parallax of **−0.073 ± 0.723 milliarcseconds**. Combining angular radius and surface gravity with the radio decay predicts **+0.516 mas** for the directional law and **+0.301 mas** for the clock-rate field. Both lie within one Gaia standard error. This calculation uses the apparent radio derivative and evaluates Galactic acceleration at each trial distance. It bypasses the white-dwarf cooling tracks. [Catalogue reductions and derivation](method.md#an-independent-geometric-reading) · [Gaia source record](results/gaia-dr4-cone.csv)

The two *mass* interpretations, 0.172 and 0.155 solar masses, are harder to separate. At fixed measured angular radius and gravity their parallaxes differ by only **0.0260 mas**. Even with perfect parallax, the present optical uncertainty in angular radius times the square root of surface gravity is **7.4%**, larger than the **5.3%** separation. An orbital inclination determined independently of the decay would bypass the atmosphere and cooling physics. The targets at the central velocity ratio are **40.16° and 41.88°**. [Precision budget and orbital inputs](method.md#what-another-observation-would-need-to-resolve)

Radio follow-up gives an independent check on the two proposed inclinations. Across 8,121 plotted arrivals the expected waveform separation is only 0.033 formal errors. MeerKAT changes its preferred tilt under a different emission geometry. The projected orbit inferred at Parkes also differs from the earlier calibration. [Published timing and polarization data](inclination/README.md)

## Reproduction

The three measurement cases run offline with standard-library Python. The scalar timing case returns status 1 for the measured gap.

```sh
python3 -S -m unittest simulator.test_j0348_spectra
python3 -S -m simulator check --case j0348-spectrum-decay --json
python3 -S -m simulator check --case j0348-spectrum-scalar-decay --table
python3 -S -m simulator check --case j0348-geometric-parallax --json
```

For the raw reduction, install NumPy, SciPy, Astropy and Matplotlib in a research environment. The reproduced versions were 1.26.4, 1.16.3, 7.2.4 and 3.11.2. The archive uses Unix `uncompress`. The Galaxy calculation uses Git, GNU Make and a C++ compiler. Run from the project root. The first command recovers the raw ESO frames. The second downloads the calibration frames, catalogues, atmospheric grid and pinned Galactic potential to the build directory.

```sh
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.stress.archive --out build/directional-stress --calibrations
OPENBLAS_NUM_THREADS=1 python3 -m gravity.compact_binary.strong_fall.moving_shell.stress.spectra.study --out build/j0348-spectra
python3 -m gravity.compact_binary.strong_fall.moving_shell.stress.spectra.plot --out build/j0348-spectra
```

The independent atmosphere check downloads the authors’ 1.36 GB OpenWD LTE archive and verifies its SHA-256. It reads the published optical spectra on the common gravity range.

```sh
OPENBLAS_NUM_THREADS=1 python3 -m gravity.compact_binary.strong_fall.moving_shell.stress.spectra.openwd --out build/j0348-spectra
```

[Research protocol](protocol.md) · [Calibration and scoring details](method.md) · [Input checksums](results/input-sha256.csv) · [Full simulator replay](results/verification.json)
