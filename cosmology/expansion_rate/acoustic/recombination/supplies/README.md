# Could light or an oscillating field supply the early electron’s energy?

An independent optical clock network now tests the present oscillation phase. The material around the clock changes the amplitude by at most 1.55 × 10⁻¹⁰ under the specified local law. The measured drift constrains one of the two sky-compatible histories, with a calibration dependence that the clock record quantifies. [Terrestrial transmission and measured drift](local_clocks/README.md)

The high local expansion rate and the distances between galaxies can be reconciled in one trial if the electron was about 5% heavier when the universe became transparent. That would add about 25,000 electronvolts to each electron. A lower distance scale from red-giant stars allows the usual mass. We tested two ways to supply the extra energy and used measurements outside the galaxy fit to check each one. [Distance calibrations](../../README.md) · [Earlier microwave test](../README.md)

**Ordinary thermal light is too weak.** Heating a source beside rubidium atoms from 353 to 876 K shifted the two-photon laser frequency by **+1,400 ± 310 Hz**. The finite photon calculation gives **+1,174 Hz**, using the measured optical collection and the known electron charge and mass. At the early universe’s temperature of 3,123 K the same interaction supplies **1.08 × 10⁻⁹ eV** of reversible work per nearly free electron. The target is **23.5 trillion times larger**. Even using the measured laser shift to set a generous upper strength gives only **5.28 × 10⁻⁹ eV** under the same temperature law. The atomic experiment measures a transition shift. Assigning the whole shift to a change in electron rest energy already favors the proposal. [Laboratory paper, Fig. 3](https://doi.org/10.1103/PhysRevLett.53.230) · [Energy and frequency bounds](derivation.md#what-the-light-can-supply)

**A field that oscillates can return the electron energy, but leaves matter and a clock signal behind.** We specified its mass and electron coupling, then fitted its initial displacement to the galaxy ruler. In the 13.1-million-year example the electron is **5.112% ± 1.164 percentage points** heavier at last scattering and first loses half that excess at redshift **301.5 ± 3.1**. The field persists as **0.270% of today’s matter**. In the same expanding volume, the net electron energy returned since last scattering amounts to only **0.127% of the field energy today**. Most of the growth in that volume’s stored field energy comes from the work associated with its pressure during expansion. The proposal therefore requires an independent initial field. [Six calibrations and energy accounts](oscillator-results.json) · [Coupled-field cosmology](https://arxiv.org/abs/2405.10358)

![Field density at three assumed masses compared with uncoupled survey upper limits, and the predicted clock drift across a narrow slice of the measured expansion rate.](field-and-clock.png)

## What three independent instruments record

| Published reading | Finite calculation | Standard reference | Measured |
| --- | ---: | ---: | ---: |
| Heated rubidium source, laser shift in Hz | +1,173.64 | +1,173.64 | +1,400 ± 310 |
| Unheated source, same chopper, Hz | 0 | 0 | −48 ± 215 |
| Hydrogen at redshift 4.224, change in proton/electron mass ratio, ppm | −0.0182 | 0 | −9.5 ± 5.4 statistical ± 5.3 systematic |
| Ytterbium-to-caesium clock ratio drift today, in 10⁻¹⁷ per year | −45.44 | 0 | −3.1 ± 3.4 |

Both astronomical and clock predictions use the same assumed field mass of $10^{-29}$ eV and quadratic coupling $d=16$. The corrected hydrogen spectrum and the clock reading were withheld from the galaxy calibration. The hydrogen score combines the quoted statistical and wavelength-systematic uncertainties in quadrature. The hydrogen residuals are +9.482 and +9.500 ppm. The clock residuals are −42.34 and +3.10 in the table’s units. The **nominal clock prediction misses by 12.45 measured standard errors**. The six histories below show how strongly this result depends on the specified field. [Hydrogen measurement and supplement](https://arxiv.org/abs/1501.05533) · [Clock measurement, Table I and Fig. 3](https://doi.org/10.1103/PhysRevLett.126.011102) · [Executable comparisons](records.py)

**Which detail can we discard?** For the distant hydrogen reading, every phase at the calculated endpoint energies changes the mass ratio by less than **0.20 ppm**, allowing for the propagated calibration errors. The observation has a combined uncertainty of 7.57 ppm. Today’s clock measures how fast the mass is changing and can distinguish the sign. Two independently permissible expansion rates, **73.4905 and 73.4910 km/s/Mpc**, predict **+1.21 and −2.60 × 10⁻¹⁷ per year**. Both match the measured drift. These are examples from an 81-point sensitivity scan. Its full width is 0.040 km/s/Mpc, compared with the quoted external uncertainty of ±0.81. The galaxy ruler leaves the present phase unresolved. [All 81 refits](phase-profile.json)

For the clock alone, an independently known phase can be stored in **six bits**. Dividing the repeating half-cycle into 64 equal sectors bounds the clock error from rounding at **2.23 × 10⁻¹⁷/year** at the fitted field energy. With 32 equal sectors some error is at least **4.43 × 10⁻¹⁷/year**, even using the best single reading for that sector. The clock uncertainty is **3.4 × 10⁻¹⁷/year**. The bound concerns how precisely to store a phase once it is known. Its value still needs a physical measurement. [Finite proof and error budget](derivation.md#how-much-phase-does-the-clock-need)

## How much matter did the six histories leave?

Every entry independently fits the same 138.14966 Mpc drag ruler at the central high local rate. The coupling $d$ describes how strongly displacement changes the electron mass. We chose $d=1$ as a unit benchmark and $d=16$ to explore smaller field abundances suggested by structure surveys. Both are hypotheses. The uncertainty on each predicted density propagates the external inputs. [Calibration code](fit_oscillator.py)

| Assumed mass (eV) | Period (Myr) | $d$ | Extra electron mass at last scattering | First half-return redshift | Present field density $\Omega_\phi h^2$ | Published 95% upper limit, uncoupled field |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10⁻³¹ | 1,311 | 1 | 7.64% | 13.74 | 0.00928 ± 0.00208 | 0.00063 |
| 10⁻³¹ | 1,311 | 16 | 5.09% | 13.73 | 0.000385 ± 0.000088 | 0.00063 |
| 10⁻³⁰ | 131 | 1 | 7.67% | 66.84 | 0.00937 ± 0.00233 | 0.00045 |
| 10⁻³⁰ | 131 | 16 | 5.09% | 66.67 | 0.000389 ± 0.000095 | 0.00045 |
| 10⁻²⁹ | 13.1 | 1 | 8.11% | 303.05 | 0.01094 ± 0.00269 | 0.00047 |
| 10⁻²⁹ | 13.1 | 16 | 5.11% | 301.51 | 0.000434 ± 0.000104 | 0.00047 |

The final column comes from the DESI DR1 full galaxy power spectra with Planck and ACT. It describes a field with gravitational effects alone. The coupled model changes recombination as well. The $d=1$ abundances exceed the tabulated limits by factors of 15–23. The $d=16$ central values lie below them, with uncertainty overlapping the two tighter limits. These comparisons locate the sensitive region. A coupled analysis already finds that different combinations of microwave, galaxy and supernova data favor different early electron masses. We computed the background and drag scale here. The follow-up evolves fluctuations of this same material field, scores two survey windows and retains the overlap with the original distance calibration as a limitation on a joint inference. [Coupled calculation and measured lensing](growth/README.md) [Verdiani et al., Table I](https://arxiv.org/pdf/2607.11876#page=9) · [Published coupled constraints, §§III–IV](https://arxiv.org/abs/2502.04432)

The fast $d=16$ trial also gives a signed ALMA methanol velocity slope **+0.024 × 10⁻⁷** and a Ti-minus-Pt fractional acceleration **+0.271 × 10⁻¹⁵**. At the central endpoint energies all phases keep the slope between −0.0095 and +0.0637 in the first units and the acceleration below 0.542 in the second. The observations are respectively **−1.8 ± 1.2** and **−1.5 ± 2.3 statistical ± 1.5 systematic** in those units. These checks reuse the earlier records. [Methanol and MICROSCOPE controls](../scalar/README.md)

## Public data and the next discriminator

The high-redshift hydrogen result comes from 89 transitions across 60 regions in 17 VLT/UVES exposures. The supplement lists the transitions and the dated observations. All 17 original exposure endpoints in the manifest returned files in the ESO archive check. The score uses the published fit, including its long-range wavelength correction. A new reduction can use those exposures and solar-twin wavelength controls. [Direct ESO exposure links](uves-exposures.csv) · [Observations and corrections, Tables S1–S3](https://arxiv.org/pdf/1501.05533)

The coupled follow-up tests the **scale dependence of matter clustering and microwave lensing**. The high-rate field and ordinary electrons both miss the ACT lensing threshold. Both pass on the red-giant distance scale, where two allowable inputs predict opposite clock drifts. For a different photon interaction, the conditional energy calculation identifies **2.8–6 eV (443–207 nm)** as the band in which a passive single bath with a common nonnegative response would have to provide at least 83% of the target. [Coupled sky measurements and the two clocks](growth/README.md) · [Assumptions behind the spectral bound](derivation.md#which-photons-could-pay)

The public DESI low-redshift luminous red galaxy file already gives us a practical scale check. Its 36 bins run from 0.020 to 0.200 h/Mpc for each of two angular moments, with a 72 × 72 covariance and a 72 × 1,047 survey window. At redshift 0.5 the indicative free-field Jeans scale is 0.0278 h/Mpc for the fast trial, in the second bin. The two slower trials give 0.00880 and 0.00278 h/Mpc, below the first bin. A prediction for the measured power requires accounting for the field’s earlier growth and the window. [Exact public likelihood file](https://data.desi.lbl.gov/public/dr1/vac/dr1/full-shape-bao-clustering/v1.0/data/likelihood/likelihood_spectrum-poles-rotated_syst-rotation-hod-photo_LRG_GCcomb_z0.4-0.6_thetacut0.05.h5) · [Calculation and file identification](derivation.md#the-galaxy-scales-already-available)

## Reproduction

From the project root the following commands use only the standard library and the archived forecasts. The clock drift case returns exit code 1 for the recorded nominal discrepancy.

~~~sh
python3 -S -m unittest simulator.test_electron_supplies
python3 -S -m simulator check --case rubidium-thermal-photon-work --json
python3 -S -m simulator check --case quasar-hydrogen-electron-oscillator --json
python3 -S -m simulator check --case ytterbium-drift-electron-oscillator --json
~~~

The derivation includes commands to regenerate the acoustic calibrations, the expansion-rate scan, the independent differential-equation check and the figure. [Rebuilding the forecasts](derivation.md#rebuilding-the-forecasts)
