# What neighbouring regions have to tell each other

Two stars lose orbital energy as they go around one another. The earlier rule let a region tell its neighbours only how fast a clock ticks. Fixing that wave's strength by ordinary attraction left it carrying one sixth of the energy required in a circular orbit. We tried letting each region also transmit the direction in which matter pushes on its neighbours. Starting from the project's rule for two coasting bodies, **two sideways changes of shape per outgoing ray** carry exactly the usual leading quadrupole power. This requires additive conserved stress and one reciprocal light-speed field. Neither binary supplied the strength. [Local work, uniqueness and radiation](derivation.md#the-force-across-one-actual-face)

**The strongest adverse result comes from two independent pulsars together.** With the original optical mass of J0348+0432, Hajduch and GR both predict −259.30 fs/s of orbital decay. The updated radio result after external acceleration corrections is −218.24 ± 7. A single multiplier that repairs J0348 must be at most **0.96753** over the stated input ranges. The Double Pulsar, calibrated from the observed motion of both stars and its scintillation inclination, requires at least **0.98871**. The simpler option of changing one universal radiation strength fails this test. [Signed comparisons and systematics](observations.md) · [Outward joint bound](results/study.json)

![The allowed radiation strengths from the two pulsars are disjoint at the original optical mass. The alternative stellar grid extends the allowed range. Optical velocities from two nights follow the orbital phase.](results/binary-calibrations.png)

The original VLT frames now yield a separate mass calibration of 0.16473 solar masses. It predicts −241.08 fs/s for the directional law and GR. The scalar field misses the timing band by at least 160.18 fs/s. The independent Gaia DR4 distance test remains much less precise. [Raw line fits, survey photometry and geometric test](spectra/README.md)

The white dwarf's mass is the important qualification. The reanalysis recovers its measured speed from 25 selected spectra. A different published stellar grid gives a central mass of 0.1692 solar masses. Moving the measured temperature, gravity and velocity ratio within their stated sensitivity ranges gives a specific forecast of −232.10 fs/s inside the timing band. The two central mass interpretations differ in radius by about 5%. The available parallax, tidal brightness variation and radio propagation delay cannot distinguish them. The 34 spectroscopic exposures, both raw FORS2 detectors, their calibration associations and the public mass grid are indexed for independent work. [Optical evidence](observations.md#what-the-public-optical-measurements-decide) · [Raw exposure manifest](raw-frames.csv) · [Calibration manifest](raw-calibrations.csv)

The source-delay extension tests a material cycle in the same two radiating components. J0651 survey photometry and the independent J1539 spectrum exclude two proposed shares. [Finite response, archive and comparison](delay/README.md)

## What one clock would read

Send a flash from the centre of a hollow, settled shell. While the flash is travelling, transfer the same energy between two material stores, first early and then late in the flight. The shell's own mass changes the clock calibration in both runs. Suppose attaching a moving test layer adds its measured local energy at the shell's gravitational clock rate. Dividing a layer into thinner pieces must give the same total. This fixes the radial inertia in the exponential exterior. Under the assumed quiet spherical boundary, the early pulse lengthens the echo by **0.00471143** empty round trips per unit drive and the late pulse by **0.00157186**. The later-minus-earlier derivative is **−0.00313957**, distinguishable from either earlier surface-storage forecast. These are first variations for a specified simulated material. [Layer composition and finite clock error](derivation.md#what-fixes-the-radial-inertia-of-the-shell) · [Original two pulses](../kick/README.md)

A remaining theoretical conflict has a finite test. Put three stations at equal steps along a radial light ray and measure their circumferences. In the proposed exponential exterior the middle circumference is smaller than the average of its neighbours. At the specified load and spacing the normalized second difference is **+0.00015695**. Ordinary spherical vacuum gives zero. Making the weak shear rule obey the usual nonlinear positive-energy focusing condition would exclude this shell geometry. Deriving one stable law that yields both the measured weak radiation and the proposed strong clock remains open. [Three-station protocol and exact obstruction](derivation.md#a-finite-obstruction-to-joining-the-two-calculations)

## Reproduction

Run from the project root. The study and measured cases use the standard library. The J0348 primary case exits with status 1 while the optical calibration misses the timing. The two earlier scalar failures and the eleven-eclipse control remain live.

```sh
python3 -S -m unittest simulator.test_directional_stress
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.stress.study --out build/directional-stress
python3 -S -m simulator check --case j1738-directional-radiation --table
python3 -S -m simulator check --case j0651-directional-eclipse --json
python3 -S -m simulator check --case j0737-two-orbits --json
python3 -S -m simulator check --case j0348-optical-decay --json
```

Add `--plot` to the study command in a Python environment with Matplotlib to reproduce the figure. The optical extraction uses `pdftotext`. The ESO recovery downloads both detectors for every published velocity, checks each compressed FITS file with `uncompress`, and records its SHA-256. The optional calibration lookup retrieves the original ESO association tables and their download URLs. The ordinary measurement replay reads the bundled tables offline.

```sh
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.stress.optical --recover build/directional-stress
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.stress.archive --out build/directional-stress --calibrations
```

[Protocol](protocol.md) · [Mathematical derivations](derivation.md) · [Individual measurement inputs and alternative calibrations](observations.md) · [Numerical outputs](results/study.json)

With Astropy installed, run `python3 -m gravity.compact_binary.strong_fall.moving_shell.stress.raw_clock --out build/directional-stress` after recovering the ESO frames to reproduce the optical phase check. [Archive recovery summary](results/archive-summary.json) · [Barycentric convention sensitivity](results/raw-clock.json)
