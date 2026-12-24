# Can the same wave account for three observatories?

**16 December 2026.** The [earlier GW170817 test](../../../foundations/local_dynamics/contact_clock/waves/measurement.md) predicts Hanford's signed strain projections from Livingston and Virgo. Here the original source direction, data, filter and noise windows stay fixed. Only the time required for the disturbance to cross the detector network changes in the main scan. The companion study removes the optical position from filter construction.

## A result with a useful limitation

For the common weak shear prediction the light-speed delay passes, and zero delay misses, at the optically measured position. This result persists in every one of 1,089 sampled detector calibrations in the original three bands. The comparison cannot fix the speed uniquely. It addresses propagation of a wave between observatories. The change in the near field of a body, a static clock reading and a wave arriving from the distant universe are distinct experiments.

![Station-to-station delay scan](../../../build/causal-parity/timing.png)

| Fixed response and delay | Three bands | Six bands | Twelve bands |
|---|---:|---:|---:|
| 95% pointwise threshold | 14.58 | 27.70 | 64.59 |
| Two shear components at c, same as the GR reference | 1.33 | 15.16 | 41.85 |
| Same, including a single round trip in each arm | 1.32 | 15.17 | 41.85 |
| Same shear with instantaneous propagation across Earth | 22.97 | 40.97 | 141.62 |
| Pure vector pair at c | 23.38 | 39.16 | 90.04 |
| Breathing mode at c, Livingston only | 30.86 | 54.90 | 85.22 |
| Zero Hanford signal | 67.05 | 153.66 | 299.60 |

Smaller squared discrepancy is better. The primary three signed Hanford differences, **observed minus predicted**, are (+0.994, −2.540), (+0.979, −1.953) and (+0.689, +1.347) in the original complex filter units, after background subtraction. Preserve those signs, the full cross-band covariance and the pooled null of the original study. The vector control represents the pure two-component vector polarization subspace. This test cannot exclude arbitrary mixtures with additional polarizations.

Use $s=c/v$ to scale the geometric inter-site light times. The part of the tensor grid passing every frequency split consists of **three disconnected ranges**.

| Nominal s, mesh 0.005 | Also passes for every sampled calibration |
|---|---|
| 0.465–0.580 | 0.490–0.535 |
| 0.920–1.095 | 0.945–1.075 |
| 1.275–1.430 | 1.320–1.375 |

The same band-limited data can add nearly in phase at different offsets. Keep every accepted grid point. A filled interval through rejected values would misstate this result. The intersections are descriptive. The three frequency partitions share observations, and no combined 95% interval or confidence for a selected minimum follows. The external astronomical flight time and possible difference in electromagnetic emission epoch do not enter this fit.

## Physical assumptions and reduction

The [reciprocal material stress](../../../gravity/compact_binary/strong_fall/moving_shell/stress/derivation.md) motivates two freely propagating transverse shear components. The project still assumes linear far-field transport and the [arm readout](../../../foundations/local_dynamics/contact_clock/waves/derivation.md). For an incident waveform common to all stations, eliminate both unknown components independently at each frequency using the two donor antenna responses. At $s=1$ the angular and timing responses coincide with the calibrated long-wavelength GR calculation. This agreement implements the same detector transfer and cannot select the physical origin of those components.

Use the [LIGO–Virgo cleaned 4,096 Hz records, release P1700349](https://dcc.ligo.org/LIGO-P1700349/public) and the [optical position](https://doi.org/10.1126/science.aap9811). This research uses data from the Gravitational Wave Open Science Center, a service of the LIGO Laboratory, the LIGO Scientific Collaboration, the Virgo Collaboration and KAGRA. See [GWOSC acknowledgements](https://gwosc.org/acknowledgement/). The [spectral reduction](spectra.py) reads all three original HDF5 files with the existing digest, timing, data quality and injection checks. It reproduces all 621 complex station-band values from the event and 68 off-event windows within 2 × 10⁻¹⁰ in the archived units. The stored array is the filter product before frequency summation. The 65–85 Hz fit uses only Livingston. The scored data cover 90–230 Hz. These are retrospective analyses of a known event.

Let $d_i$ be the site delay relative to the geocentre at light speed. [The scan](arrival.py) changes the two donor products by

$$\exp[2\pi i f(s-1)(d_i-d_H)] .$$

The reference epoch stays tied to the same Hanford reading. Project the two donors on the Hanford antenna, retaining both signs. The single-reflection sensitivity also scales the projected direction within each arm while keeping the photon speed fixed. This is a response sensitivity for the released calibrated data, without any new cavity or electronics calibration. The scalar control keeps the original one-donor comparison. Pure tensor and vector responses use different two-dimensional antenna bases as in [null-stream polarization tests](https://arxiv.org/abs/2003.07375).

Start with the three intervals split at 120 and 160 Hz, with 230 Hz included. Divide each into two and four equal parts for the checks. For each fixed response and delay, estimate the noise covariance $S$ from 68 disjoint matched background windows. Subtract the corresponding mean from the event and use $(1+1/68)S$. The pointwise threshold for $d$ real components is $67d F_{d,68-d}(0.95)/(68-d)$. This calculation depends on stationarity and a multivariate normal approximation. The original full calibration sensitivity adds first-order gain and phase perturbations as rank-one terms.

Separately, apply one complex gain per instrument to the entire event and the controls, recalculate the background covariance, and retain every outcome. Use the [reported calibration scales](https://arxiv.org/pdf/1710.05832#page=4) as a sensitivity box of ±7% and ±3° for each LIGO detector and ±10% and ±10° for Virgo. Sample the centre, all 64 corners and 1,024 seeded Sobol points. Keep the low-frequency template fixed. These samples neither bound all possible calibration functions nor constitute a posterior. At the primary split the light-speed squared discrepancies span 0.860–2.401, while zero delay spans 18.476–30.484. The six-band pure vector control at c passes for two sampled calibrations and misses nominally. Keep that exception.

## Can the direction be recovered from the wave data alone?

The [second input](sky_input.py) starts from the same raw strains. Its filter uses the detector-frame Livingston time, no geometric correction and the inverse of the sum of the three station noise spectra. It uses no source coordinates. Refit the lower band with the unchanged search limits around the known event epoch. The detector-frame filter has chirp mass 1.20185804 solar masses, local time 14.417287 s in the event window and phase −2.978877 radians. These nuisance values define a projection.

For each trial direction the [sky calculation](sky.py) aligns the other stations to Livingston and forms a unit null vector normal to both antenna columns. It therefore avoids dividing by a particular donor determinant. Recalculate the matched background covariance in three and six bands for each direction, two polarization choices and $s$ equal to 0, 0.9, 1 or 1.1. Compare two longitude-shifted equal-area spherical lattices of 196,608 points. Record the measured optical direction separately, its rank, the fraction of directions passing the same pointwise rule and the angular distance to the best grid point. A small null alone need not imply signal detection or localization. Report the accepted sky fraction alongside the optical score.

For reproduction first follow the [original strain protocol](../../../foundations/local_dynamics/contact_clock/waves/measurement.md#reproduce-the-strain-reduction). From the root the frozen strain environment can rebuild both arrays. Verify the input digests before using a rebuilt archive with the queue.

~~~sh
OPENBLAS_NUM_THREADS=1 build/contact-wave/env/bin/python -B -m synthesis.relativity.transfer.spectra
OPENBLAS_NUM_THREADS=1 build/contact-wave/env/bin/python -B -m synthesis.relativity.transfer.sky_input
MPLBACKEND=Agg build/contact-wave/env/bin/python -B -m synthesis.relativity.transfer.figure
~~~

[Campaign, checks and handoff](README.md) · [Measured delay profiles](../../../build/causal-parity/transfer-arrival-result.json)
