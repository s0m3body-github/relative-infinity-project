# Does hydrogen’s microwave resonance track solar potential?

A short-range interaction can change hydrogen’s ionization work while preserving three optical intervals and the ground-state maser to first order. It has a much larger effect on the positive energy gap from metastable 2S to 2P. At the project's test strength, it predicts increases of **61 to 85 kHz** on dates when York repeated its microwave measurement. The measured changes were **+4.13, −6.66 and +0.43 kHz**. Whether this excludes the proposed strength depends on how accurately the frequency zero transferred when the waveguides were taken out of the vacuum chamber and reinstalled. [York experiment](https://doi.org/10.1126/science.aau7807) · [Public phases and independent calibrations](https://doi.org/10.7910/DVN/MJ2RCO) · [Original interaction](../rydberg_transport/derivation.md)

Here β is the fractional response of the ground-state ionization energy to one unit of solar potential divided by the speed of light squared, at a reference distance of 1 AU and fixed local reference frequency. We investigate the same signed six-exponential interaction as the Zürich study. For β = +0.001 the predicted perihelion-to-aphelion change is **+1.085 kHz** in ionization and **+141.09 kHz** in the York line. Each late-minus-early prediction below uses the actual potential change sampled by the experiment. The constant-strength Hajduch branch and GR both predict zero for a local frequency ratio with stationary apparatus. [Earlier threshold study](../seasonal_ionization/README.md) · [Orbital, spin and finite-strength derivation](derivation.md)

![Dated York resonance differences and their predicted changes, followed by fits using different assumptions about apparatus offsets](data/york-hydrogen.png)

## Three dated comparisons

Bezginov and colleagues measured the 2S₁/₂(F=0)–2P₁/₂(F=1) interval. The 2S state lies higher. The authors report **909,871.7 ± 3.2 kHz** after absolute corrections. Their archive contains 12,516 phase measurements and associated errors at 260 start times. Retaining ordinary gas pressure, charge-exchange flow, proton deflection and quench settings selects 232 spectra containing 9,022 phases. Pairing successive opposite waveguide orientations within each setting gives **116 reversals at 18 settings on 31 dates, March 21 to July 6, 2018**. We use the centre and error of every fitted reversal. [Source files](https://doi.org/10.7910/DVN/MJ2RCO) · [Bezginov thesis, §§2.8–2.10, 4.1 and Appendix B](https://yorkspace.library.yorku.ca/items/82896308-be61-4d62-a56e-3759e22575d5) · [116 dated pairs](data/reversals.csv)

We subtract the phases at each carrier frequency, divide by two, and fit the resulting phase against frequency with its propagated uncertainty. A phase added equally to both orientations cancels. All 116 centres and their errors agree with the thesis to within **0.05 kHz**. The archive has 103 pairs on 41 carriers, 12 on 21 carriers and one on 36 carriers. The blanket description of 41 carriers in the Table B.1 caption would discard 13 valid pairs. Their centres, errors and fit statistics confirm the identification. [Reference table](data/thesis_b1.csv) · [Phase reduction](spectra.py)

| RF electric field at 4 cm, 3.22 mm/ns | Earlier → later primary pairs | Later minus March, kHz | Error from phases, kHz | Error allowing for repeat scatter, kHz | Six-term prediction at β = +0.001, kHz |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8 V/cm, March → June | 11 → 3 | +4.13 | 4.36 | 6.75 | +76.70 |
| 18 V/cm, March → May | 2 → 2 | −6.66 | 2.03 | 4.37 | +60.80 |
| 18 V/cm, March → July | 2 → 1 | +0.43 | 2.23 | 4.80 | +85.18 |

The two 18 V/cm differences share their March calibration and therefore share **2.664 kHz²** of covariance under the phase errors. Together the three differences give **χ² = 18.73 on 3 degrees of freedom** for zero, or **4.20** with the observed dispersion of each setting. The live simulator uses the phase errors and retains a gap for both theories. The enlarged errors come from multiplying each setting’s errors by the greater of one and the square root of its reduced χ² about a constant. These are descriptive estimates from the same repeats. The experiment’s published 3.2 kHz error applies to its pooled absolute frequency. Its optimized absolute average assigns zero weight to the 4 cm, 18 V/cm setting. [Calculation and full covariance](data/results.json) · [Absolute corrections and weights, thesis Table 4.1](https://yorkspace.library.yorku.ca/items/82896308-be61-4d62-a56e-3759e22575d5)

## What changes when the apparatus is reinstalled

| Allowed frequency offsets or drift | β from all relevant pairs, one standard error | Interpretation |
| --- | ---: | --- |
| One constant per setting, phase errors | −0.0000077 ± 0.0000232 | The fit leaves χ² = 148.0 for 97 degrees of freedom |
| One constant per setting, repeat scatter | +0.0000038 ± 0.0000463 | Conditional on transfer between installations |
| Also fit common linear frequency drift | −0.000292 ± 0.000186 | Time and solar potential have correlation 0.968 within settings |
| Also fit a drift proportional to RF field squared times potential | +0.000107 ± 0.000109 | Allows a seasonal change of an AC Stark correction |
| One constant per setting **and installation**, repeat scatter | **+0.000376 ± 0.000498** | The target +0.001 is 1.25 standard errors above the estimate |
| One constant per setting and acquisition day, repeat scatter | +0.00575 ± 0.01500 | Only within-day potential changes contribute |

The phase records give the sequence of separations **4, 6, 5, 4, 7, 4 cm**. The thesis describes replacing spacers and the central tube, evacuating the chamber and recalibrating the RF amplitude after changing the separation. The two repeated 4 cm settings contribute **99.7%** of the formal information on β. Allowing each setting its own frequency zero in each installation removes **99.1%** of the information with the repeat-scatter weights. Omitting the 18 V/cm setting alone gives +0.000064 ± 0.000087 with transfer assumed. Allowing independent RF or clock drifts on every date exceeds the information in this campaign. [Apparatus protocol, thesis §2.10](https://yorkspace.library.yorku.ca/items/82896308-be61-4d62-a56e-3759e22575d5) · [Offsets, information by setting and leave-one-date fits](data/results.json)

There is also a direct comparison that cancels any **common additive frequency offset** between the first and fourth installations. In both fields subtract the March frequency from the frequency in the fourth installation, then subtract the 18 V/cm result from the 8 V/cm result. May and June have different solar potentials. The measured difference is **+10.80 ± 4.81 kHz** from phase errors, or **±8.04 kHz** with repeat scatter. The target predicts **+15.89 kHz**. This gives β = **+0.000679 ± 0.000506** with repeat scatter. A common phase error can produce different frequency offsets at different line slopes, so even this cancellation has a physical assumption. [Two-field contrast](records.py)

The independent single-waveguide calibrations sampled the same 41 carriers from 908 to 912 MHz on March 27, May 12 and June 30. At half the zero-power detector signal, the median generator power required in guide A moved by **+0.050 dB** in May and **+0.214 dB** in June relative to March. Guide B moved by **+0.020 and −0.015 dB**. At 80% signal the medians are −0.067 and +0.150 dB for A, −0.125 and −0.112 dB for B. These changes measure the calibration transfer at a fixed detector signal. The experiment recalibrated the drive. The surviving error in each resonance cannot be inferred by applying these power changes a second time. At 4 cm and 3.22 mm/ns the released beam-speed file has one orientation pair, on May 18. The thesis also documents an approximately 0.8 mrad thermal phase transient after a drive change and checks the RF generator against rubidium and GPS clocks. The archive supplies the orientation phases and calibration spectra. An independent record of reversal-odd phase after each reinstallation would determine which of the offset assumptions is justified. [Measured power and speed files](https://doi.org/10.7910/DVN/MJ2RCO) · [Same-carrier interpolation](controls.py) · [Calibration ranges and sensor voltages](data/results.json)

## The material observable

The York records directly constrain the change of a hydrogen line relative to the laboratory RF reference. Expressing the fitted solar slope as the change across Earth's full orbit gives **+0.53 ± 6.54 kHz** with stable setting offsets and **+53.0 ± 70.3 kHz** with separate installation offsets. These equivalent full-orbit changes extrapolate the fitted slope. The three differences above are actual measurements. We compute solar potential from geometric Earth–Sun ranges, taking the paired start-time midpoint in Toronto local time. Reinterpreting the recorded clock as UTC moves the stable-offset β estimate by less than 0.0000001. [Geometric ranges](data/earth_sun.csv) · [JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html)

Under conservative adiabatic transport, the derivative of an energy with respect to gravitational potential gives its passive weight. Comparing the positive York excitation with equal RF-reference energy gives an excess passive weight, in units of hydrogen's mass, of **(0.71 ± 8.73) × 10⁻¹¹** with stable offsets and **(7.08 ± 9.39) × 10⁻¹⁰** with installation offsets. This interpretation shares the project's conservative-work assumption. The apparatus measured a resonance in a moving beam. Mechanical weighing and an independent active-gravity law require additional evidence. [Conversion and reference-energy assumption](derivation.md)

At the orbital level, the microwave gap shifts by **130.074401 times** the absolute ground-ionization shift for the six-term potential. Including first-order changes to the 2S magnetic contact density and 2P inverse-cube magnetic expectation gives **130.074733** at fixed spin couplings. A finite-strength bound for the central Schrödinger potential, set to zero at 1 AU, limits curvature in any two-date orbital prediction at β = +0.001 to **4.32 kHz**, and in the ground threshold difference to **9.83 Hz**. Those bounds concern the stated potential, reference point and nonrelativistic Hamiltonian. Radiative, relativistic, nuclear and frequency-reference responses need their own dynamics. [Derivation and counterexample](derivation.md) · [Finite rational bounds](finite.py)

## An independent optical comparison

Seven signed exponentials can preserve the earlier clocks, the full leading magnetic-plus-orbital York response and a nonzero first-order ionization shift. For that explicit potential the **1S–3S orbital interval** shifts by **60.08 times** the threshold change. This gives a way to test a specific surviving interaction. A finite set of bound-state lines still leaves freedom in a sufficiently flexible radial potential. The seven-term result is a first-order construction. [Spin calculation](spin.py) · [Optical transfer](optical.py)

Fleurbaey and colleagues repeated 1S(F=1)–3S(F=1) at the same nominal low pressure before and after a high-pressure campaign. They fitted the velocity distributions independently. The 648 early and 636 late runs give a corrected difference of **−5.60 ± 4.64 kHz** after retaining the shared light-shift covariance of **10.5 kHz²**. The mean is 1.21 standard errors below the common prediction. The source places all 59 measurement days between September 2016 and February 2017, spanning perihelion. It gives the ordering of the pressure blocks, but the reported block means alone do not supply their mean solar potentials. This repeat is a second live measurement case. [Journal Table I](https://doi.org/10.1103/PhysRevLett.120.183001) · [Thesis §4.3, shared covariance](https://theses.hal.science/tel-01757067v2) · [Transcribed data](data/paris_low_pressure.csv)

The independent Garching 1S–3S archive contains timestamped spectra, file-by-file and scan-by-scan centre fits, three detector channels and frequency-comb logs. The authors describe 4,450 accepted scans on 11 measurement days in March and April 2018. Their reduction varies nozzle temperature and distance, laser power and pulse chirp to constrain Doppler and light shifts. These files supply a dated optical route to the seven-term interaction. The Paris and York results above use their own experiments’ calibrations. The acquisition-date mapping for the 525 Zürich threshold estimates remains open. [Garching experimental data and file format](https://doi.org/10.5281/zenodo.4046497) · [Grinin thesis, chapters 4–5](https://edoc.ub.uni-muenchen.de/27002/) · [Zürich scan study](../seasonal_ionization/README.md)

## Reproduction

Run from the project root. The study and simulator use the standard library. The optional figure uses Matplotlib. The full project replay covers 380 implementation checks and 103 measured cases in each preparation mode. Both new cases compare signed residuals on identical observations. York retains its formal-error discrepancy and the Paris repeat passes. All 101 earlier case reports reproduce in both modes.

~~~sh
study=gravity.material_universality.charged_binding.lamb_transport
out=build/lamb-transport-reproduction
python3 -S -m "$study.study" --out "$out"
python3 -S -m unittest simulator.test_lamb_transport
python3 -S -m simulator check --case hydrogen-lamb-season --table
python3 -S -m simulator check --case hydrogen-3s-low-pressure-repeat --table
python3 -m "$study.study" --out "$out" --plot
~~~

To reconstruct the input files, supply the York thesis PDF to the extraction command below. It checks SHA-256 on the three original CC0 Dataverse files, downloads the geometric ephemeris and extracts Table B.1 with `pdftotext -layout`. Local original CSVs can be supplied with `--phases`, `--power` and `--speeds`. The Paris inputs are the two LP rows of the published tables. [Checksums and original file identifiers](extract.py)

~~~sh
python3 -S -m "$study.extract" --thesis path/to/Bezginov_Nikita_2020_PhD.pdf --horizons --out "$out/inputs"
~~~
