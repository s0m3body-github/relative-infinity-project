# Can the faint star in J0651 decide the radiation test?

**The Keck spectra independently recover the bright star’s orbital speed. The faint star’s speed is still unresolved.** In two nights of fifteen-second exposures we measure a primary semi-amplitude of **616.6 ± 13.9 km/s**, consistent with the published MMT measurement of **616.9 ± 5.0 km/s**. The error on the new value groups spectra taken during the same orbit. On the faint star, 305 and 331.1 km/s give practically the same fit. The mass needed to test the revised Hajduch radiation law therefore remains an open measurement. The Keck values here are our reanalysis of public detector records. [Hermes et al., Table 1](https://doi.org/10.1088/2041-8205/757/2/L21) · [Keck archive](https://koa.ipac.caltech.edu/UserGuide/public_data.html) · [File manifest](data/keck-files.csv)

![Independent primary speed measurements with errors, alongside the secondary speeds compatible with the measured orbital decay for three proposed emission rules.](results/velocity-test.png)

The right panel holds the primary velocity, inclination and fractional radii at their central calibrations. Its intervals cover zero to synchronous tidal feedback. The wider stellar uncertainty calculation below has a different scope.

The follow-up fit uses the 691 original Gemini exposures and carries the errors of both velocities. At 346.3 ± 2 km/s, a primary velocity inside one published standard error lets prompt GR reach the clock. The two fixed-geometry windows below overstate how sharply this preparation separates the laws. [Measured eclipse shapes and the revised velocity design](quadrature/README.md)

## What the spectra measure

| Telescope record | Reading | What it establishes |
| --- | --- | --- |
| Keck II ESI on 3 and 4 September 2011 | 454 spectra of 15 s, 334 outside the eclipse cuts. Primary speeds on the two nights are 600.4 ± 40.4 and 623.6 ± 10.0 km/s. | Both nights recover the bright star moving in the expected direction. The signed Keck-minus-MMT difference is −0.3 km/s. |
| Same ESI spectra, three blue hydrogen lines | Moving the trial secondary from 305 to 331.1 km/s gives Δχ² = −0.094. Resampling 22 orbital cycles gives an estimated scatter of 0.345 on that difference. | The smaller residual at 331.1 carries insufficient information to choose a speed. The individual nights prefer 700 and 305 km/s on a 0–700 km/s search. The first is a search boundary. |
| Keck I LRIS red on 8 February 2013 | 47 lamp-off science frames, 46 with at least five consecutive stellar traces, 13 with the full exposure outside eclipse. For hydrogen alpha the same velocity change gives Δχ² = −0.007 with orbital resampling scatter 0.087. | With the measured red light fraction, the two predicted spectra differ by 0.028 units of modeled noise. A narrow, deep secondary core raises this to 0.059. |
| Simultaneous LRIS blue | All 45 lamp-off science exposures yield 299 selected spatial traces. | Even granting a known bright star and arbitrary photon times within a trace, the two speeds differ by at most 0.390 units of modeled noise at the adopted continuum and line width. An unusually sharp profile raises the bound to 0.580. |

For the ordinary ESI extraction the expected separation of those two faint-star signals is 0.110 modeled noise standard deviations. An injected 331.1 km/s signal at the published blue light fraction returns exactly 331.1 in the noiseless check. Added to the real primary-subtracted spectra, it returns 495 km/s on the same scan. Freeing the light fraction, widening the aperture, allowing a curved continuum or allowing each exposure a small primary wavelength shift moves the preferred speed. All these fits and the red-arm boundary fits are retained. The red and blue arms share one night and telescope. [Blue ESI likelihood profiles and injections](results/profiles.json) · [Red Hα fits and controls](results/red-profiles.json) · [LRIS blue bounds](results/blue-bound.json)

One calibration error was visible before testing radiation. With the atmospheric cores at their tabulated coordinates the bright binary’s fitted mean velocity was −97.6 km/s. Registering the four hydrogen cores to their laboratory air wavelengths changes the ESI mean to −12.6 km/s, close to the MMT value of −7.7 ± 4.5 km/s. The fitted orbital amplitude changes by 0.14 km/s. The lower spatial aperture from the first Keck night has a signed sine coefficient of only 14.6 km/s at the orbital phase. These controls distinguish the bright star’s real motion from both a wavelength offset and unrelated light in the slit. [Grid conventions](https://warwick.ac.uk/fac/sci/physics/research/astro/people/tremblay/modelgrids/readme_elm.txt) · [NIST hydrogen lines](https://physics.nist.gov/PhysRefData/Handbook/Tables/hydrogentable2.htm) · [Exposure and arc calibrations](results/esi-exposures.csv)

## What speed would discriminate?

The two measured speeds and an eclipse inclination would give both dynamical masses. In fact the frozen radiation rules can be scored directly using those speeds, the two radii in units of orbital separation, and the tidal setting. Absolute radii, stellar evolution tracks, distance and a separately inserted value of G cancel from this representation. It still assumes the shared circular orbital dynamics and the timing study’s law for spin feedback. The central fractional radii used here were reconstructed from the published eclipse solution, which fixed the mass ratio. An independent experiment should carry their covariance with the new velocity fit. [Orbital derivation and limits](method.md#the-clock-in-velocity-units) · [Original eclipse analysis](https://doi.org/10.1088/2041-8205/757/2/L21)

| Frozen emission law | Secondary orbital speed compatible with the widened timing interval at central geometry |
| --- | ---: |
| Prompt GR | 313.62–342.54 km/s |
| Revised Hajduch law | 323.24–350.13 km/s |
| Original fixed-quarter rule | 413.36–442.43 km/s |

For example, at 315.25 km/s the fastest revised decay is −7.993 and the prompt calculation reaches −8.544, in units of 10⁻¹² s/s. The observed interval is −9.5225 to −8.4557. With the same geometry, a speed around **318.4 km/s** would select prompt emission if the total two-sided error interval lay inside 313.62–323.24. A speed around **346.3 km/s** could instead select the revised law. A measurement inside the overlap would preserve both. The old quarter rule’s much higher required speed also lies outside the original two-error stellar calibration. [Exact endpoints, equality checks and spin alternatives](results/optical-forecast.json)

When the primary velocity and inclination vary across their two-error ranges, the earlier sufficient cut is an independent **upper limit of 305.0 km/s**. It places the primary below 0.255 solar masses throughout those ranges and excludes the revision within the earlier radius and mass assumptions. The reference must also be scored on the actual measured optical inputs. At exactly 305 km/s and the central geometry even its fastest decay is only −7.995. An upper mass limit alone therefore cannot establish that the reference succeeds at every velocity below the cut. The published primary surface gravity combined with the central fractional radius gives 355 km/s, ranging from 324 to 389 from the gravity error alone. This indirect estimate shares the eclipse geometry. [Full mass-box counterexample](../../strong_fall/moving_shell/stress/delay/impedance.md) · [Velocity calculation](orbit.py)

The next observation worth scoring is an independent faint-star absorption line near both orbital quadratures. The two signals are most separated there. For reference, another double white dwarf, CSS 41177, yielded a secondary speed of 210.4 ± 6.1 km/s from its Hα line. J0651’s secondary supplies only 3.7% of the g-band light and 4.6% of the r-band light. An observing design can first inject the competing J0651 velocities at those fractions into actual noise and verify recovery on separately held nights. The most selective parts of this fixed-geometry test require optical precision of roughly 2 km/s as well as a joint eclipse-shape calibration. [Double-lined CSS 41177 measurement](https://doi.org/10.1093/mnras/stt2453) · [J0651 optical light fractions](https://doi.org/10.1088/2041-8205/757/2/L21)

## Reproduction

The orbit calculation and archived checks run with the Python standard library. The detector reductions use NumPy, SciPy and Astropy. The plot uses Matplotlib. The archive module verifies 611 FITS files totaling 1,461,507,840 bytes. The local science environment is available at `build/sirius/env/bin/python`. Both instruments use the Warwick ELM hydrogen grid. Its source archive SHA-256 is `8fd148dfdef41a2e1a582b256e0738ad215eae8703f1e21f7317139153c6afd4`. The loader also accepts a fresh grid directory under build. [Warwick spectra](https://warwick.ac.uk/fac/sci/physics/research/astro/people/tremblay/modelgrids/) · [Archive service](https://koa.ipac.caltech.edu/UserGuide/) · [Reproduction checks](results/replay.json)

~~~sh
out=build/j0651-secondary
study=gravity.compact_binary.j0651.secondary
py=build/sirius/env/bin/python
mkdir -p "$out" build/j0348-spectra
python3 -S -m "$study.archive" --out "$out"
python3 -S -m "$study.orbit" --out "$out"
"$py" -m "$study.reduce" --out "$out"
"$py" -m "$study.reduce" --out "$out" --other-trace
OPENBLAS_NUM_THREADS=1 "$py" -m "$study.spectra" --out "$out" --grid build/j0348-spectra
OPENBLAS_NUM_THREADS=1 "$py" -m "$study.red" --out "$out" --grid build/j0348-spectra
OPENBLAS_NUM_THREADS=1 "$py" -m "$study.blue" --out "$out" --grid build/j0348-spectra
"$py" -m "$study.plot" --out "$out"
python3 -S -m unittest simulator.test_j0651_secondary simulator.test_binary_impedance
~~~

This research uses the Keck Observatory Archive, operated by the W. M. Keck Observatory and the NASA Exoplanet Science Institute under contract with NASA. Programme C218E was led by S. Kulkarni and A272LA by M. Kilic.
