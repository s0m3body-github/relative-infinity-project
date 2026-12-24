# Can one stellar return time explain both eclipse clocks?

The light from J1539 measures the hot white dwarf’s surface gravity. The times of J0651’s eclipses measure how fast its orbit shrinks. Both tests used to exclude the finite stellar response across their original input ranges. A return time calculated from a star’s static response now gives an attainable result on both original protocols. How much stress the stars retain matters more than how many oscillations we track. The later J0651 mass measurement rules out one fixed choice of that share. [Frozen comparison before scoring](protocol.md) · [Earlier J1539 test](../../../hot_star.py) · [Original survey clock](../../../observations.md)

![J1539 measured gravity and model intervals, alongside the J0651 secondary-velocity windows required by timing.](eclipse-clocks.png)

## What changes in the finite law?

When the orbit deforms a star, some of the changing stress contributes to outgoing radiation immediately. The rest returns to the coupled orbit after the material responds. Let `q=M₂/M₁`. The candidate already used on other binaries gives the delayed amplitude fraction \(\beta=(1-q)^2/[4(1+q)^2]\). This uses a common exchange time, impedances proportional to the masses and a quarter times the squared reflection coefficient. These are physical assumptions. The comparison also uses circular orbital energy balance and the leading directional quadrupole strength shared with GR. The stellar mass, the response time and the storage fraction enter separately. [Original junction rule](../../../impedance.md) · [Directional radiation](../../../../README.md)

For a star of mass \(M\), radius \(R\), dimensionless moment of inertia \(k_I\) and apsidal constant \(k_2\), the return time is

\[
 \tau=2\pi\sqrt{\frac{R^3}{GM}\frac{2k_2}{3k_I}} .
\]

The same mass-normalized quadrupole stress excites and reads out the modes. The static compliance then fixes their mean squared period. Taking a single return at its square root is a further dynamical hypothesis. For the archived index-1.5 stellar profile the multiplier of \(\sqrt{R^3/(GM)}\) is 4.29311, compared with 7.02481 for the earlier uniform star. Both white dwarfs use the same dimensionless profile. Their masses and radii set their individual times. The evolved-helium profile and the full 97-mode comparison remain controls. [Static derivation and independent stellar inputs](../method.md) · [Archived profiles](../data/kernels.json)

At the orbital quadrupole frequency \(\Omega=4\pi/P\), each star has a complex return \(z_j=\exp(-i\Omega\tau_j)\), or a positive normalized mixture of such returns. The radiation power relative to the prompt value is \(T=|H|^2\), where
\[
 H=1-\beta+\beta\frac{qz_1+z_2}{1+q}.
\]
All mixtures lie in the unit disc. The triangle inequality and its reverse give the sharp interval \(\max(0,1-2\beta)^2\le T\le1\). Its endpoints can be realized by suitable phases or mixtures. This bound needs no limit on the number or duration of the returns. [Calculation and finite error bounds](clocks.py)

## J1539 surface gravity

The eclipse shape supplies \(q=0.395^{+0.043}_{-0.031}\), \(R_1/a=0.139\pm0.003\) and \(R_2/a=0.280\pm0.004\). Ground-based eclipse times supply the period and decay. Inverting the power prediction makes the inferred surface gravity proportional to \(T^{-1/5}\) at fixed shape, period and decay. The atmosphere spectrum gives \(\log_{10}g=7.75\pm0.06\) in cgs units. Its two-error interval is **7.63–7.87**. The photometric shape fit used here excludes the spectral gravity likelihood. [Burdge et al., spectrum and eclipse shape](https://arxiv.org/pdf/1907.11291) · [Shaw et al., ground-based ephemeris](https://arxiv.org/abs/2411.02238)

| Same central shape and measured decay, zero tidal allowance | Predicted \(\log_{10}g\) | Prediction minus spectrum |
| --- | ---: | ---: |
| Half stored, original uniform-star times | 7.99917 | +0.24917 |
| Half stored, one static time per star | 7.95151 | +0.20151 |
| Quarter stored, one static time per star | 7.88605 | +0.13605 |
| Mass-ratio share, original uniform-star times | 7.83486 | +0.08486 |
| Mass-ratio share, all 97 modes | 7.83431 | +0.08431 |
| Mass-ratio share, one static time per star | **7.83435** | **+0.08435** |
| Prompt GR | 7.82366 | +0.07366 |

At the central shape only 4.7022% of the amplitude enters storage. Even complete phase opposition leaves at least 82.0755% of the prompt power. Allow every positive return, the two-error timing uncertainties, external drift and 0–10% tidal decay. The result is **7.81448–7.84086**, wholly inside the original spectral interval. The earlier half-storage model misses even at its most favorable shape, with a lower limit of 7.91665. Across *all* two-marginal-error shapes the new outer bound is 7.74507–7.91194. The original criterion asks whether an allowed shape reaches the measurement. With a fixed quarter, \(R_1/a=0.142\) and the other nominal inputs give 7.86760. [Inputs, signed comparisons and replay](replay.json)

## J0651 survey clock

Four early eclipse groups set the initial clock. The Zwicky Transient Facility archive provided 1,475 fluxes, of which 1,340 on 539 nights enter the timing fit. The measured period change is **−8.9867 ± 0.1031**, in units of \(10^{-12}\) s/s. Night resampling and the largest reported sensitivity shift give the scored interval **−9.5225 to −8.4557**. The original test explicitly fixes a quarter of the amplitude in storage and permits zero to synchronous tidal feedback. Its broad mass inputs are \(0.26\pm0.04\) and \(0.50\pm0.04\) solar masses. [Four early eclipse groups](https://arxiv.org/abs/1208.5051) · [ZTF exposures and calibration](../../../observations.md#the-reserved-eclipse-clock)

| Same central radii, zero spin feedback | Original masses 0.26, 0.50 | Allowed masses 0.34, 0.58 |
| --- | ---: | ---: |
| Quarter stored, uniform-star times | −4.0103 | −6.6013 |
| Quarter stored, one static time per star | −5.9551 | **−9.1893** |
| Prompt GR | −8.1891 | −11.6558 |

The old fixed-quarter law cannot reach a rate faster than −7.6541 in the entire original box. The revised return gives a witness at the upper two-error mass corner with central radii and zero spin. GR has its own passing example at 0.277 and 0.520 solar masses with zero spin. These examples establish the original range-intersection criterion. The nominal fixed-quarter prediction still misses by +3.0316. The masses that pass were identified after the survey was known. The unmeasured joint probability of the two mass offsets cannot be inferred from their marginal errors. The eight later figure arrivals give a joint squared residual of 10.05 against 15.51. The eleven journal-table arrivals still give 29.32 against 19.68 at the original central masses. The two reductions share the early clock. [Signed rates and controls](replay.json) · [Independent eclipse reduction](../README.md)

Brown et al. report tighter masses of \(0.247\pm0.015\) and \(0.49\pm0.02\) Suns. With unchanged radius and spin allowances the fixed-quarter, single-return model spans at most **−7.5149 to −4.0523** over this entire two-error box. Even restoring all 97 oscillations leaves a gap of at least **0.8897** to the survey interval. The Brown fixed-quarter discrepancy has its own entry in the parity register. A common static response alone does not determine the phase of an arbitrary spectrum. For example, at a chosen forcing period one can put a fraction \((\tau/L)^2\) of the weight at a whole number of forcing periods \(L\ge\tau\), and the rest at zero delay. This passive distribution has the same second moment and prompt phase. The 97-mode exclusion applies to the specified stellar profile. [Brown et al., Table 1](https://arxiv.org/pdf/1604.04269#page=13) · [Measured calibration register](../../../../../../../../../synthesis/counterexamples/priority.csv)

The **same mass-ratio rule used for J1539** gives **−8.6722** at the pre-existing GR example of 0.277 and 0.520 Suns, with zero spin. GR gives −8.9309 there. At a second, velocity-linked calibration within one published marginal error, the primary weighs 0.262 Suns, the companion 0.50450 Suns, and synchronous spin is assumed. The secondary mass and both radii then follow from the measured primary velocity and eclipse geometry. Using the stellar profile’s own inertia gives **−8.5491** and GR gives **−8.8412**. Every positive return with those static stellar responses lies between −8.8412 and −8.5460. Holding the older inertia coefficient at 0.2 gives −8.5366 and −8.8283. These share and spin assumptions are explicit. The observed clock does not determine either one independently. [Linked orbit and existing calibrations](../../../impedance.md) · [Full spectral comparison on the same linked orbit](../README.md)

## How much information can the clock discard?

For each tabulated dimensionless period \(t\), take \(r=\tau/\sqrt{R^3/(GM)}\) and \(x=\Omega\sqrt{R^3/(GM)}\). The error in the complex return when replacing the whole spectrum by \(r\) is bounded by the smaller of
\[
 \sum_t w_t\min(2,|x|\,|t-r|),\qquad
 |x|\,|\mathbb{E}(t-r)|+\tfrac12x^2\mathbb{E}[(t-r)^2].
\]
The first bound follows from the unit-circle chord. The second follows by expanding the exponential around \(r\) and bounding its second derivative. Both increase with \(|x|\). Weight the two stars’ errors by their fractions of the stored amplitude to obtain \(\delta\). Then \(|\Delta T|\le2\delta\). For \(\beta<1/2\), \(|\Delta\log_{10}g|\le 2\delta/[5\ln(10)(1-2\beta)]\). The software adds an outward \(10^{-12}\) amplitude allowance. [Calculation](clocks.py)

For J1539 the central change in gravity is 0.000044 dex. Its bound is 0.000110 dex there and **0.000190 dex throughout the shape box**. For J0651 the fixed-quarter rate changes by 0.00154 at the central calibration. Across the original box the change is at most **0.0642** in the timing units, and across the Brown box it is at most **0.0512**. One number per star suffices for these clock comparisons under the archived material profile. The derivation allows phase and first-moment errors, and it makes the remaining material uncertainty visible. [Numerical bounds and full-suite hashes](replay.json)

## Published Doppler measurements and a discriminating observation

**J1539.** The Keck paper plots 12 line velocities for each star with asymmetric marginal errors. We extracted all 24 points from the author PDF. Half the difference of bins six steps apart removes each star’s unknown constant velocity. The signs follow Extended Data Figure 4. We undo a nominal 1.20 smearing gain and apply the illuminated-secondary factor \(1-0.68(R_2/a)(1+q)\) once. A throughput of 0.80 and a range of 0.60–0.76 for the illumination coefficient are sensitivity controls. We score each of the 12 contrasts against twice its propagated asymmetric rectangular width. The coadds overlap, and the published bars do not give their covariance. These widths serve as a reproducible tolerance. The spectrum used for gravity comes from the same exposure campaign. [Burdge et al., methods and Fig. 4](https://arxiv.org/pdf/1907.11291#page=24) · [Vector extraction](digitize.py) · [24 velocities and bar ends](velocities.csv)

| Bins 3 minus 9, divided by two (km/s) | Observed | One propagated rectangular width | Finite | GR |
| --- | ---: | ---: | ---: | ---: |
| Primary | −291.41 | [−528.61, −69.09] | −285.22 | −278.28 |
| Secondary | +564.34 | [+455.79, +679.98] | +530.28 | +517.39 |

Both models and the earlier half-storage model pass all twelve tolerances. The finite centre-of-mass amplitudes are 342.26 and 866.48 km/s, and GR gives 333.94 and 845.42. The authors report corrected amplitudes of \(292^{+254}_{-283}\) and \(961^{+178}_{-139}\) km/s. The reported velocities reuse the lines in this table. The calculation carries the eclipse-shape, timing, inclination and tidal ranges separately. [Signed contrasts and calibration sensitivity](spectra.py)

The public Keck archive returns 342 blue-arm records in the stated time and sky box. Of these, 328 match the 52-second shutter, grism, target setup and binning, with 134, 104 and 90 exposures on June 17, July 12 and July 13 UT. The authors’ observing table labels the first night June 16 and reports 317 spectra. A 329th target exposure requested 52 seconds and recorded 51. Using shutter midpoints in barycentric dynamical time, we checked every possible choice of eleven omitted exposures for each pair, under equal weighting. At quadrature, the 2019 ephemeris gives throughput **0.7892–0.8134** if the exposure centres span one third of an orbit, and **0.9022–0.9187** if the complete shutters span one third. The updated ephemeris and the short exposure are separate controls. For both conventions every predicted contrast remains within 0.69 propagated widths on both primary models. The released paper and archive omit the exact 317-frame selection, coadd weights and line-fit covariance. Flux and line weights can change these throughput bounds. [Keck query and BJD conversion](archive.py) · [All identifiers and shutter midpoints](exposures.csv) · [Keck field definitions](https://koa.ipac.caltech.edu/UserGuide/results.html) · [Finite deletion bound](shutter.py)

**J0651.** At the central eclipse geometry, \(K_1=616.9\) km/s, \(i=84.4^\circ\), and with the profile’s spin inertia, the observed timing allows a secondary centre-of-mass speed of **318.74–346.65 km/s** for the mass-ratio model, **313.40–342.54** for GR and **359.93–388.54** for the fixed quarter. These are inverse timing forecasts across zero-to-synchronous spin. An independent optical measurement between 313.40 and 318.74 km/s at that geometry could distinguish GR from the mass-ratio law. Changing \(K_1\) and \(i\) to their four two-error corner combinations moves the mass-ratio lower edge from 303.96 to 329.14 km/s and the GR edge from 297.46 to 324.61. A useful measurement must carry their covariance with the eclipse geometry. The published Keck faint-secondary recovery and real-residual injections remain the independent optical check. [Velocity inversion and monotonicity bound](../../../../../../../j0651/secondary/orbit.py) · [Independent optical reduction](../../../../../../../j0651/secondary/quadrature/README.md)

## Reproduce

~~~sh
python3 -S -m unittest simulator.test_eclipse_shape simulator.test_binary_delay simulator.test_binary_impedance simulator.test_stellar_overlap simulator.test_binary_structure
python3 -S -m simulator check --case j1539-junction-surface-gravity --json
python3 -S -m simulator check --case j0651-quarter-stellar-clock --json
python3 -S -m simulator check --case j1539-keck-line-velocities --json
python3 -S -m simulator parity --preparation ideal --json
python3 -S -m simulator parity --preparation stage-survival --json
~~~

The simulator uses the two archived CSVs and Python’s standard library. To regenerate them, `digitize.py paper.pdf` uses Poppler’s `pdftocairo` on page 26 and writes the velocity CSV to stdout. `archive.py --fetch build/eclipse-shape/headers.csv` uses the public Keck TAP service and Astropy (replayed with 8.0.3) to write the exposure CSV to stdout. The code uses the named target position, Keck I site coordinates, midpoint UTC, and the built-in solar-system ephemeris. The new comparisons preserve all 241 preceding reports in both preparations. [Keck TAP documentation](https://koa.ipac.caltech.edu/UserGuide/PyKOA/notebooks/TAP%2B_LRIS_Synchronous.html) · [Full-suite and input hashes](replay.json)
