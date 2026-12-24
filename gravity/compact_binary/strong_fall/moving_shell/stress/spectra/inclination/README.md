# Can radio measurements settle the mass of J0348’s white dwarf?

The lighter white dwarf would bring both orbital-decay calculations closer to the observed clock. It would also require a slightly different viewing angle. We tested that second consequence using the shape of the radio pulse and the extra time the pulse spends passing the white dwarf. **The published radio data leave both mass interpretations open.** We also found a separate, measurable problem transferring the fitted orbit between observatories. [Earlier stellar bound](../../delay/structure/overlap/README.md) · [Research protocol](protocol.md)

| Input or reading | 0.172 solar masses | 0.15510 solar masses | Independent check |
| --- | ---: | ---: | --- |
| Orbital tilt at published velocity ratio | 40.20° | 41.92° | The ratio contributes 0.33° and 0.35° of uncertainty |
| Third light-delay harmonic | 41.52 ns | 42.95 ns | Published timing fit gives 69 ± 53 ns |
| Effelsberg polarization χ², 28 degrees of freedom | 52.37 | 52.56 | Magnetic angle free at each tilt |
| MeerKAT polarization χ², 534 degrees of freedom | 850.75 | 855.48 | Eight frequency bands, one angle zero per band |
| MeerKAT χ² with separate angle zeros for the two emission regions, 526 degrees of freedom | 754.19 | 751.62 | The preference changes sign |

The velocity ratio is 11.70 ± 0.13 in the published optical analysis. The project's separate fit to the 25 velocities gives 11.685 ± 0.165 and the previously reported 40.16° and 41.88°. The lighter mass is a hypothesis suggested by the decay discrepancy. The two gravity calculations share the leading light-delay law used here. [Published optical velocities and radio timing](https://arxiv.org/abs/1304.6875) · [Updated mass function](https://doi.org/10.3847/2041-8213/adc25e) · [Input propagation](results/geometry.json)

![The largest remaining pulse-delay difference is at conjunction. Changing the radio-beam model reverses the preferred mass. The Parkes projected orbit differs from the older orbit by more than the timing-convention correction.](results/inclination.png)

## What the radio pulse tells us

Across the **8,121** plotted timing residuals, the expected separation of the two predicted waveforms is **0.033 standard errors** after fitting telescope offsets and the lowest orbital harmonics using the plotted diagonal errors. Even placing every pulse at the most informative phase gives less than 0.090 under those error assumptions. At conjunction the lighter mass adds 4.172 ns to the part of the signal that survives the orbital fit. At the opposite point it subtracts 1.057 ns. Twelve harmonics give a uniform error below 0.0024 ns for the difference between the two curves. The project's published-measurement score uses the authors’ 69 ± 53 ns amplitude. The plotted residuals and that score share the same arrivals. [Published figure and timing fit](https://arxiv.org/pdf/1304.6875#page=40) · [Finite bound and plotting controls](method.md#the-parts-of-the-delay-an-orbit-can-absorb) · [Individual telescope results](results/timing.json)

**41 independent UTMOST arrivals** are publicly available with their observing frequencies, telescope clock corrections and fitted ephemeris. Refitting both candidate masses with a free orbital decay leaves a separation of 0.00017 standard errors at the actual observing dates. The recovered weighted timing scatter is 46.9 µs. This campaign supplies an independent check on the whole timing procedure. [Released arrivals and ephemeris](https://github.com/Molonglo/TimingDataRelease1/tree/e6c36c26b54749d89d29c148da98f0919b3ce5a8/pulsars/J0348%2B0432) · [Clock-file check and timing fit](method.md#an-independent-telescope-with-actual-arrival-times)

The published Effelsberg illustration fixed the viewing angle at its optical value. Freeing the magnetic angle gives nearly identical fit quality at the two trial tilts. MeerKAT’s stronger signal exposes a weakness of the assumed beam shape. With one polarization angle zero per band, the heavier mass fits better by 4.73 in χ². Giving the earlier and main emission components separate angle zeros favours the lighter mass by 2.57. Both models leave excess scatter. A noiseless heavy-mass signal generated from the fitted single-beam model costs the light hypothesis only 0.42 in χ² when its magnetic geometry is refitted. Inferring an orbital tilt from these sweeps would also require spin–orbit alignment. [MeerTime public profiles](https://zenodo.org/records/5347875) · [Beam fits and cross-telescope checks](results/polarization.json)

## The larger discrepancy is in the projected orbit

The time for light to cross the pulsar’s projected orbital radius increased by **8.62 ± 1.00 µs** between the 2013 solution and the independent Parkes wideband solution. A known difference in the timing convention predicts **+1.24 µs**, leaving **−7.38 µs** in prediction minus measurement. The conversion depends on the light delay subtracted in the old fit. The unknown true white-dwarf mass cancels from this leading difference. Switching between the two proposed masses cannot repair it. Even treating the full 7.38 µs residual as a real change in the orbit would move the predicted tilt by less than 0.003° at fixed velocity ratio. The joint CHIME and earlier-data solution shifts by +1.68 µs from 2013. Its published table leaves the Shapiro setting unspecified. [Parkes Table 2 and Fig. 7](https://doi.org/10.3847/1538-4357/aca535) · [CHIME Table 1](https://doi.org/10.3847/2041-8213/adc25e) · [Derivation and uncertainty](method.md#transferring-the-projected-orbit)

We traced the 22 Parkes timing dates to the public observing archive. On the reconstructed observing schedule, dropping the measured period derivative biases the fitted axis by −0.15 to +0.16 µs across the tested timestamp choices. These values depend on equal weights and assumed effective observing times. They identify the next reduction to replay. Fit the **same 22 arrivals** with the same clock, ephemeris, dispersion and noise model, first with the 2013 Shapiro curve enabled, then with it removed. The leading prediction for the change in fitted axis is +1.240 µs when the curve is removed. Then refit the projected axis, sky position and orbital decay jointly and check the remaining difference against the older campaigns. The original J0348 radiation failure stays in the suite for both theories. [Parkes observing manifest](data/parkes-manifest.csv) · [Date matches and alternative fits](results/parkes.json) · [Frozen radiation test](../../delay/structure/overlap/results/orbits.json)

For an independent geometrical decision, an orbital tilt with about **0.74° one-standard-error precision** would resolve the central mass difference at two errors under the published velocity and heavier-mass uncertainty budget. Scintillation measurements over both the Earth's year and the binary orbit achieved 0.3° on J0437−4715. On J0348 the time- and frequency-resolved Parkes data first need to show a repeatable scattering feature over the orbit. [Precision budget and why one uncalibrated scattering screen is insufficient](method.md#an-independent-inclination-target) · [Demonstration on J0437−4715](https://arxiv.org/abs/2009.12757)

## Replay

The two scored cases and their physical checks run offline with standard-library Python. The Parkes command returns status 1 for the recorded discrepancy.

```sh
python3 -S -m unittest simulator.test_j0348_inclination
python3 -S -m simulator check --case j0348-shapiro-inclination --json
python3 -S -m simulator check --case j0348-parkes-projected-axis --table
```

For the raw analysis use NumPy, SciPy, Astropy, Pillow, Matplotlib, PINT-pulsar 1.1.5 and Poppler. The data directory contains the MeerKAT PSRFITS profile, both timing projections, 31 Effelsberg angles, the UTMOST time and clock files and the Parkes manifest. The analysis verifies the journal PDF and DE405 kernel during download. The optional archive command regenerates the 2013 figure tables and extracts the MeerKAT member. [Sources and archive queries](sources.md) · [Study inputs](data/) · [Complete test replay](results/replay.json)

```sh
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.stress.spectra.inclination.archive --out build/j0348-inclination
OPENBLAS_NUM_THREADS=1 python3 -m gravity.compact_binary.strong_fall.moving_shell.stress.spectra.inclination.study --out build/j0348-inclination
python3 -m gravity.compact_binary.strong_fall.moving_shell.stress.spectra.inclination.plot --out build/j0348-inclination
```
