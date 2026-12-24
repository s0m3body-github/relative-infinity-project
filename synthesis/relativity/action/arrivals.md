# Why the same pulsar gives two clock delays

**The original fit fixed orbital deformation to zero.** We retrieved [Cameron et al.'s six-year timing release](https://doi.org/10.26185/647e84c9b6a9b). Its parameter file specifies `DTHETA 0 0`. On these 23,627 arrival times, each ppm of omitted apparent deformation shifts the fitted clock delay by **−1.0515 µs** in the linear approximation. A single orbit can therefore give different readings in two otherwise similar radio timing analyses.

[Data preparation](cameron.py) · [Least squares](arrivals.py) · [Compressed timing estimates and covariance](profiles.json) · [Worker calculation](archive.py) · [Results](../../../build/double-action/action-archive-result.json) · [Orbital and distance calibration](j1757.md)

## A worked prediction

Take the [same solution 2 example](j1757.md#a-concrete-shared-state) at 13.85 kpc with the earlier shape 0.905. Fix its masses, spin, shape, proper motion and distance. Propagate its spin phase back from the midpoint of the later campaign to the earlier reference epoch. At MJD 58499.132 the apparent deformation is 6.12465 ppm, changing to 6.02475 ppm at MJD 59081. Hold the underlying clock modulation fixed at this accuracy. The reference changes only the comparable-mass advance. Both use the same emission and propagation assumptions.

| Fitted reading | Published | Alternating | Signed errors | GR advance | Signed errors |
|---|---:|---:|---:|---:|---:|
| Six-year γ with zero deformation, µs | 3587.2 ± 1.5 | 3588.113 | +0.609 | 3588.117 | +0.611 |
| Six-year shape | 0.905 ± 0.009 | 0.90557 | +0.063 | 0.90557 | +0.063 |
| Six-year amplitude, µs | 5.10 ± 0.18 | 5.07574 | −0.135 | 5.07576 | −0.135 |
| Six-year fitted decay, fs/s | −5294 ± 5 | −5287.910 | +1.218 | −5287.945 | +1.211 |
| Nine-year γ, µs | 3593.1 ± 3.3 | 3594.553 | +0.440 | 3594.556 | +0.441 |
| Nine-year apparent deformation, ppm | 5.0 ± 2.3 | 6.02475 | +0.446 | 6.02478 | +0.446 |
| Nine-year fitted decay, fs/s | −5282 ± 2 | −5284.725 | −1.363 | −5284.760 | −1.380 |

Sources are [Cameron et al., Table 4](https://arxiv.org/pdf/2305.14733#page=13) and [Singha et al., Table 2 and Fig. 4](https://arxiv.org/pdf/2606.23926#page=5). Directly using 3594.553 µs for the six-year fit misses by +4.90 errors. Its fitted shift is −6.440 µs. Omitting deformation also biases the fitted period derivative by −3.185 fs/s. The [original unshifted epoch test](j1757.md#keep-one-observer-correction-over-8200-orbits) remains separate. These data have a known change in estimator, so both readings stay live with their corresponding observation models.

The distance was selected from the timing-compatible ranges. The earlier central shape was examined after the later centre proved adverse. Both choices are disclosed because this is an existence example. The inference is conditional on the [shared assumptions and distance alternatives](j1757.md). The common value of the physical clock is a model prediction. The difference between the two reductions has a measured basis, but these overlapping data cannot establish an absolute chronology or select a unique physical law.

## What was measured again

Use the released Green Bank (23,170 arrivals) and Parkes (457) timing files, DE435, observatory clock corrections and TT(TAI). Retain 15 observing groups and 14 fitted offsets. Apply each group EFAC and the global EFAC once from the timing file. The parameter file repeats group factors. The linearized DDH design has 32 columns including phase when deformation is fixed, 33 with deformation free. Solve a column-normalized singular-value decomposition with the quoted errors. Compare the published fixed fit first.

| Reduction | γ in µs | Apparent deformation in ppm | Shape | Decay in fs/s | Weighted RMS in µs |
|---|---:|---:|---:|---:|---:|
| Released ephemeris | 3587.209 ± 1.461 | Fixed at 0 | 0.90518 ± 0.00926 | −5293.80 ± 4.98 | 28.775 |
| Local fit, fixed | 3587.458 ± 1.462 | Fixed at 0 | 0.90449 ± 0.00925 | −5294.09 ± 5.00 | 28.898 |
| Local fit, free | 3600.663 ± 5.930 | 12.559 ± 5.466 | 0.90332 ± 0.00926 | −5287.55 ± 5.75 | 28.895 |

The local fixed result is close to the archived one. The exact residuals differ. PINT 1.1.5 converts the published TCB file approximately to TDB and warns about `DILATEFREQ Y` and the unrecognized `EPHVER 5`. The clock correction files and timing implementation may also differ from the historical analysis. In these time units the constant TCB/TDB rate change on γ is below 0.00006 µs. The free result is our local reanalysis, with formal white-noise errors. The χ² improvement is 5.280 for one extra parameter. Omitting the last of six 365.25-day blocks gives 25.34 ± 7.69 ppm, a substantial sensitivity to the time span. Do not assign a new detection to the six-year result.

**Derivative checks.** Compare each design column to symmetric finite differences of the forward binary delay at the same emission times, repeating at half step. On these data the installed DDH shape column is larger than the direct derivative by 203025.447, the reciprocal of the solar time in seconds. The deformation column is larger by 1.65066246, the reciprocal eccentricity. In the installed source the shape derivative retains an extra division by solar time and the derivative of $\sqrt{1-[e(1+\delta_\theta)]^2}$ omits a factor of $e$. The two derivative errors rescale fitted parameters even if the residuals remain small. The calculated columns in this study use the forward differences, checked against both expected factors. The external package is unmodified. At the two step sizes the relative differences were below $2\times10^{-9}$ for both columns. The amplitude, clock, decay, axis and eccentricity derivatives also pass. Re-evaluating the nonlinear timing residuals after either linear update gives a weighted norm discrepancy below 0.004 and maximum below 0.0068 µs after removing constant phase. These are local numerical checks.

For the free fit let $C$ be the full covariance and $\theta$ the apparent deformation. The errors in γ and θ have correlation +0.9691. Fixing θ to zero shifts the expected estimate of each retained quantity $q$ by $-C_{q\theta}\theta/C_{\theta\theta}$. This follows by minimizing the same quadratic form with one coordinate fixed. Per ppm the four coefficients are −1.05146 µs, +0.00009324, −0.002106 µs and −0.51999 fs/s in the table order. The γ coefficient ranges from −1.130 to −0.958 across the six year deletions. The effect survives substantial changes in the observation schedule.

## Distributed transfer test

For each of 108 stellar structures per law and spin choice test 513 shape values and nine polarization settings, at the same two illustrative distances as the [epoch study](j1757.md). Preserve its later joint contour, marginal and decay screens. Apply the earlier five-dimensional profile on γ, deformation, shape, amplitude and apparent decay, using the full submatrix after the other parameters are fitted. Use 11.0705 as the nominal five-dimensional 95% χ² threshold. Separately require agreement within two quoted errors of all four earlier fixed-estimator readings and keep the original <24 ppm limit. The earlier fixed and free fits reuse the same data. The profile, component scores and later contour are screens with no combined confidence interpretation.

| 13.85 kpc, 498,636 settings per row | Later passes | Also pass unshifted earlier γ | Pass main profile and earlier projected readings | Also pass all sensitivity profiles |
|---|---:|---:|---:|---:|
| Alternating, geometry 2 | 174,524 | 0 | 174,524 | 159,656 |
| Alternating, geometry 4 | 174,125 | 0 | 174,125 | 164,558 |
| GR advance, geometry 2 | 174,515 | 0 | 174,515 | 159,941 |
| GR advance, geometry 4 | 174,134 | 0 | 174,134 | 164,728 |

Geometries 1 and 3 fail the later measurements. The worked example gives χ² distance 3.195 versus 3.180 for the GR advance, and at most 8.608 across all nine profiles. The sensitivity profiles use raw errors, Green Bank alone and the six year deletions. At 8.50 kpc the corresponding alternating geometry 2 count surviving every screen is 162,866. All 108 interior settings have an earlier-centre example for each favoured spin solution at either distance. The later-centre failures remain.

The earlier fit profiles over the other timing parameters. This tests five projections of a shared state. It leaves the entire sky-track and orbital time series unconstrained by that state in the fit. Changing aberration within each observing campaign, pulse-profile evolution, red noise and a joint covariance with the later analysis remain open. The [subsequent fit](tracks.md) ties the orbital elements and evolving beam orientation across dates and tests [the effect of simultaneous radio observations](receivers.md). The [nine-year data availability statement](https://arxiv.org/pdf/2606.23926#page=14) identifies additional material available by request. No request was sent.

## Reproduce the arrival analysis

Use the [source archive](https://doi.org/10.26185/647e84c9b6a9b), [JPL DE435](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de435.bsp) and [IPTA clocks](https://github.com/ipta/pulsar-clock-corrections/tree/c805c2f6cdf671cbe70f314df735c4dfa108a704). The [fetcher](fetch.py) checks [digests](inputs.sha256) for all seven files. Use the existing J0348 PINT environment with Astropy 7.2.4 and NumPy 2.5.5. The second stage checks the reproduced profiles against those used by the workers. Near-identical parameter orderings can differ in floating-point roundoff.

~~~sh
python3 -S -m synthesis.relativity.action.fetch
export OPENBLAS_NUM_THREADS=1
build/j0348-inclination/venv/bin/python -B -m synthesis.relativity.action.cameron
build/lunar-rotation/env/bin/python -B -m synthesis.relativity.action.arrivals
build/lunar-rotation/env/bin/python -B -m synthesis.relativity.action.verify action-archive
~~~
