# Hydrogen separation energy on the Sun and on Earth

How much work separates a proton and an electron when hydrogen itself supplies the clock? Two quiet-Sun spectra contain both a bound atomic line and radiation attributed to a free electron joining a proton. The 9 October 1999 scan allows a **−0.2455% to +0.2506%** change from the terrestrial ionization energy in units of the 1S–6P transition. At the terrestrial energy scale this is **−0.0334 to +0.0341 eV** out of 13.598 eV. This interval follows from energy conservation and the published spectral identifications. It requires a common wavelength transfer and control of the plasma shift. It is an interval between two observed spectral features, with no assigned coverage probability. [Solar scans and signed results](data/results.json) · [Solar continuum analysis](https://doi.org/10.1051/0004-6361:20053431) · [Terrestrial threshold](https://doi.org/10.1103/PhysRevLett.132.113001)

Earlier dated laboratory spectra constrain only differences between bound levels. The project's six-term local interaction keeps three optical gaps and the maser frequency fixed to first order, while moving the separation threshold. The solar ratio has **unit fractional sensitivity** to the threshold change for this interaction. A common rescaling of the entire hydrogen spectrum still cancels. A free-fall law for general materials and the gravitational field they produce remain open. [Earlier counterexample](../rydberg_transport/derivation.md) · [Threshold and passive work derivation](derivation.md)

The terrestrial follow-up recovers the 525 Zürich threshold estimates, resolves the field-calibration response on measured spectra, and tests four dated MIT circular-state runs. A realistic near-Earth ratio measurement needs acquisition dates and a stable local reference. [Laboratory threshold sensitivity and explicit clock choices](../seasonal_ionization/README.md)

![Two solar hydrogen spectra and the laboratory cross-section residuals](data/spectra-and-absorption.png)

The green band is the independently published hydrogen continuum window. Open circles mark the highest bound lines used here. Both scans have substantial intensity on either side of the terrestrial limit. Reading off a single edge pixel would assign these data spurious precision. The laboratory panel uses the authors' ±20% envelope around the predicted cross section. [Continuum window, Table 1](https://doi.org/10.1086/313151) · [Shock experiment, Table I and Fig. 1](https://ntrs.nasa.gov/citations/19750021904)

## What the two solar spectra measure

Let \(I\) be the energy of separated particles relative to ground-state H, and let \(r=I/(h\nu_{16})\) refer to the transition between 1S and 6P. An identified bound level has less excitation energy than \(I\). Recombination into 1S from relative kinetic energy \(K\geq0\) releases \(I+K\) into the photon and atomic recoil. If some of the registered hydrogen continuum really originated between 909.5 and 910.5 Å, the shortest wavelength in that band gives the conservative upper photon energy. Dividing by the same hydrogen clock cancels a common redshift. No orbital radius or Coulomb-tail extrapolation enters the **solar** inequality. [Proof and transfer assumptions](derivation.md) · [Recombination and the measured solar continuum](https://doi.org/10.1051/0004-6361:20053431)

| Quiet-Sun date | 1S–6P reference, Å | Highest bound H line used, Å | Predicted edge in that scan, both models, Å | Solar change in \(r\) relative to Earth | Mean coefficient \(S\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 20 April 1997 | 937.8422 | 914.2888, \(n=19\) | 911.7911 | −0.2732% to +0.2519% | −1192.4 to +1293.1 |
| 9 October 1999 | 937.830 | 914.023, \(n=20\) | 911.7793 | −0.2455% to +0.2506% | −1186.3 to +1161.9 |

The terrestrial laboratory reference is \(r_\oplus=1.0285712514\). Its inputs are the measured 1S–2S interval, the 2S–6P centroid to define the unresolved clock, and the 2024 terrestrial ionization result adjusted from 1S \(F=0\) to its hyperfine centroid. The laboratory threshold uses a calculated high-Rydberg binding correction. Its quoted 3.7 kHz statistical and 1.8 kHz systematic errors on the \(F=0\) result are negligible here. The tabulated \(S=(r_\odot/r_\oplus-1)/\Delta u\) uses the Sun's potential alone, with \(\Delta u=(\Phi_{\odot,\mathrm{em}}-\Phi_{\odot,\mathrm{lab}})/c^2\). Nominally the emitter is at the photospheric radius and the lab at the Earth's geometric range on the solar scan date. This dates the solar exposure. The pooled laboratory calibration assumes stable near-Earth response across its campaigns. The orbital and formation-height sensitivity below allows a different terrestrial epoch. [Laboratory clock inputs](../hydrogen_height/study.py) · [Terrestrial ionization experiment](https://doi.org/10.1103/PhysRevLett.132.113001) · [Geometric ranges](data/earth_sun.csv) · [IAU nominal solar radius](https://arxiv.org/abs/1510.07674)

**The 1997 exposure.** Curdt et al. observed disk centre with SUMER detector B starting at 00:03 UT. The first H Lyman member with a quiet-Sun entry in their short-wavelength line list is Ly 18 (\(n=19\)), catalogued at 914.29 Å. We use its local peak in the released FITS and a first moment above a linear background over 937.40–938.20 Å for the reference. Narrowing that interval to 937.50–938.10 Å moves the reference by −0.0090 Å. The catalogue lists O I at 937.84 Å blended with H I at 937.80 Å. The corrected and original quiet-Sun FITS extensions reuse the same data in this region. The sunspot and coronal-hole windows are supplied as brightness controls. [Curdt et al., observing log and calibration](https://doi.org/10.1051/0004-6361:20010364) · [CDS observed line list](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A%2BA/375/591) · [FITS release](https://doi.org/10.1007/s11207-022-02078-2)

**The 1999 exposure.** Parenti et al. used detector A for a quiet-Sun reference on 9 October, the day after their prominence scan. The two wavelengths in the table are their measured Gaussian centres. Their FWHM values are 0.326 and 0.180 Å. A first moment of the complete single-exposure 938 Å profile gives 937.8444 Å. The authors retained individual quiet-Sun windows because of wavelength differences in overlaps. The two reported prominence apertures have further weak features at shorter wavelengths. Their table assigns the Ly 20 and Ly 21 rows in an order inconsistent with increasing principal quantum number. We use neither for the quiet-Sun bracket. A1 and A2 share an exposure and probe a different solar environment. [Observation dates and calibration](https://doi.org/10.1023/B:sola.0000023444.58697.e7) · [Measured line table](https://idoc.osups.universite-paris-saclay.fr/wp-content/uploads/2013/10/Table1.pdf) · [Single and combined windows](https://idoc.osups.universite-paris-saclay.fr/medoc/data/prominence-spectral-atlas/)

Warren et al. used the 909.5–910.5 Å band and a 935.5–936.5 Å comparison band. Their disk-centre-region mean integrated intensity was 50 erg cm\(^{-2}\) s\(^{-1}\) sr\(^{-1}\) in Table 3. Reapplying their windows gives blue-to-red mean radiance ratios of **37.58** and **59.14** for the two quiet-Sun atlases. Two separate 1999 exposures covering the blue band give 0.04926 and 0.04714 in native units. Both the sunspot and the coronal hole show the excess. Parenti et al. investigated the continuum in these very spectra and reported large detector A radiometric uncertainties, using detector B as a reference. These measurements support attribution through intensity and spectral shape. Individual photons have no electron-coincidence tag. Unresolved high levels, other emitters, scattered light and detector wings limit the inference. If the entire band is reassigned, only the bound-line inequality survives. [Warren et al., Tables 1 and 3](https://doi.org/10.1086/313151) · [Parenti et al., continuum calibration](https://doi.org/10.1051/0004-6361:20053431)

## Wavelength, plasma and laboratory controls

A common wavelength factor cancels exactly. SUMER established the scale from solar reference lines tied to laboratory wavelengths, with typical accuracy of 0.010 Å in the quiet-Sun atlas. A line-specific calibration shift, blend or velocity can survive the ratio. Published FWHM and typical calibration errors do not supply a hard bound on the origin of a detected photon. The following **sensitivity scenarios** use independent allowances per spectral feature. The energy allowance represents the net differential shift of the plasma threshold and clock in terrestrial-clock eV. Each scenario also allows \(2\times10^{-8}\) relative for recoil, ±1 GHz in the lab clock reference, a terrestrial range of 0.983–1.017 AU and a solar formation height of 0–3000 km. The actual heights and velocity distribution of the selected photons remain uncertain. [Calibration method](https://doi.org/10.1051/0004-6361:20010364) · [Interval calculation](transport.py)

| Per-feature wavelength allowance | Relative velocity allowance | Plasma energy allowance | 1997 \(S\) | 1999 \(S\) |
| ---: | ---: | ---: | ---: | ---: |
| 0.05 Å | 5 km/s | 0 eV | −1257.4 to +1358.1 | −1251.2 to +1226.4 |
| 0.10 Å | 20 km/s | 0.001 eV | −1367.8 to +1467.9 | −1361.7 to +1336.3 |
| 0.20 Å | 50 km/s | 0.010 eV | −1833.5 to +1932.4 | −1827.3 to +1800.8 |

A second terrestrial calibration uses inequalities at **both** sites. On Earth, the field-corrected 2S(\(F=1\)) to \(n=24\) frequency is 816,316,977,250.3 ± 4.6 (stat.) ± 1.9 (syst.) kHz. Adding the measured 1S–2S interval gives a lower limit. A 1 GHz downward allowance covers the lower-state hyperfine convention and printed uncertainties. Absorption attributed to ground-state H at 910 Å in the laboratory shock tube gives an upper limit if contributing photons have wavelengths of at least 909.5 Å in the absorbing atom's frame and plasma corrections are negligible at this scale. The half-ångström is an assumed support allowance. Together these give \(1.026785\le r_\oplus\le1.031120\). The 1999 mean coefficient then ranges from **−2021 to +2340**, without extrapolating the terrestrial Rydberg series to infinity. The \(n=24\) Bohr centre retains the authors' Stark model. Using the direct 2S–8D line for the lower bound widens the result to **−8757 to +2340**. Both alternatives assume a common near-Earth material response across experiments. [ETH thesis, Table 6.5](https://www.research-collection.ethz.ch/server/api/core/bitstreams/448f93e5-a4a3-4b7f-aa6a-ebe35b018d9c/content) · [Laboratory absorption table](https://ntrs.nasa.gov/citations/19750021904) · [Direct 8D spectroscopy](https://doi.org/10.1103/PhysRevLett.128.023001)

The solar bound-level sequence permits a separate check of the Coulomb series. Fitting \(1/\lambda=L+B/n^2\) to the six unflagged \(n=12\) through 18 lines in 1999 gives \(1/L=911.6488\) Å and a training RMS of 0.0226 Å. The held-out \(n=19,20\) centres are 0.0527 and 0.0550 Å redward of prediction. The limit depends on the assumed \(1/n^2\) tail and on the line-centre reduction. The empirical ionization bounds above use neither this fit nor the terrestrial series pattern for a solar continuum edge. [Transcribed centres and widths](data/parenti_lines.csv) · [Published line identifications](https://doi.org/10.1051/0004-6361:20053122)

## Independent test of the escaping electron

The measured cross section is the loss of incident EUV light through shocked, dissociated hydrogen in a hydrogen–neon mixture. We transcribed **19** mean values from the experimental column in the team's 1975 NASA report. Its 911.753 Å row is explicitly extrapolated. Its 903 Å theory entry appears misprinted and does not enter the calculation. The later journal article reports the same wavelength coverage and 7–20% experimental uncertainties. The numerical fixture identifies the report as its table edition. The report describes five shocks, common density and transmission calibrations, photometry, shock emission near 850 Å, and a smaller short-wavelength contribution from neon scattering. Its regional uncertainty estimates are about ±7% near the limit, +6/−15% around 850–750 Å, and +12/−7% at shorter wavelengths. The last column of its table gives deviations from the model. Treating those deviations as measurement errors would make the comparison circular. [Original table and calibration](https://ntrs.nasa.gov/api/citations/19750021904/downloads/19750021904.pdf) · [Peer-reviewed experiment](https://doi.org/10.1103/PhysRevA.13.1805)

The finite calculation evaluates the outgoing dipole strength with an energy-normalized free Coulomb \(p\) wave and a certified finite radial sum. The standard reference uses the closed Stobbe expression. Both share the measured terrestrial threshold, reduced mass, electric-dipole interaction and continuum flux normalization. There is no fitted intensity scale. Replacing the measured horizontal calibration with the leading reduced-mass Coulomb limit changes the largest prediction by 0.000182 Mb. The finite and closed answers differ by at most \(3.45\times10^{-11}\) Mb at the 19 wavelengths. That agreement checks the implementation of common atomic physics. [Finite sum and physical assumptions](derivation.md) · [Independent hydrogenic calculations](https://doi.org/10.3390/atoms9040073) · [Measured rows](data/shock.csv)

| Laboratory wavelength | Measured cross section, Mb | Both predictions, Mb | Predicted minus observed, Mb |
| ---: | ---: | ---: | ---: |
| 910 Å | 6.25 | 6.2789 | +0.0289 |
| 822 Å | 4.19 | 4.7805 | +0.5905 |
| 712 Å | 3.93 | 3.2370 | −0.6930 |
| 609 Å | 2.23 | 2.1048 | −0.1252 |

Eighteen of 19 values lie inside the research suite's ±20% envelope around the prediction, following the figure in the report. The 712 Å observation lies **21.41% above prediction**, or **17.63% of the reading**. If the 20% is attached to each reading, all 19 pass. Neither convention gives a joint statistical significance in the presence of the shared calibrations. Both absolute-strength calculations retain the same 712 Å discrepancy. [All signed residuals and both conventions](data/results.json)

Using 910 Å alone to calibrate the overall amplitude gives a further check at 712 Å. The measured 712/910 cross-section ratio is 0.6288 against 0.51554 predicted, an excess of 21.97%. Conversely, a post-hoc gain from 1.01174 to 1.09560 would put all 19 observations inside the broad envelope. This quantifies how little shared gain change would switch that particular pass criterion. It leaves the wavelength ratio unchanged. Applying the report's narrower asymmetric allowances in the specified regions at and below 850 Å flags 798, 712, 660, 649, 636 and 623 Å against the recalculated curve. The 649 Å value is only 0.36 percentage points above its regional allowance. The report's rounded theory differs slightly there. [Calibration sensitivity and held-out ratio](data/results.json)

## Reproduction

The bundled calculation requires only the Python standard library. The optional figure uses Matplotlib and the original FITS extraction uses Astropy. Run from the project root.

~~~sh
study=gravity.material_universality.charged_binding.hydrogen_continuum
out=build/hydrogen-continuum-reproduction
python3 -S -m "$study.study" --out "$out"
python3 -S -m unittest simulator.test_hydrogen_continuum
python3 -S -m simulator check --case solar-hydrogen-continuum-window --table
python3 -S -m simulator check --case hydrogen-photoionization-cross-section --json
python3 -m "$study.study" --out "$out" --plot
~~~

The last measurement case exits 1 on the published discrepancy. The two solar records store signed margins to observed limits and omit point-estimate RMS errors. The figure normalizes each solar profile to its own 910 Å band. The FITS radiance header uses W while its numbers near the lines match Curdt's published mW scale. The MEDOC ASCII documentation gives mW while its numbers near the 938 Å line are of order 0.1 with an integrated area of 0.0311 in native units, against 37.064 mW m\(^{-2}\) sr\(^{-1}\) from the Gaussian fit. The extracted file keeps the authors' numerical values unchanged. All intensity comparisons used here are within-profile ratios or directly quoted published values.

To regenerate the 6,064 spectral samples from the three source ZIPs, use the commands below. The source archives are stored beneath the project build directory. The MEDOC streams retrieved for this study have a leading newline and a missing final zero byte in the ZIP trailer. The extractor restores that trailer when recognized and checks every member CRC. The SHA-256 of the extracted FITS science member is checked in code. The full-list and single-window numerical copies in the extract are labelled so overlapping exposures can be identified. [Updated SUMER FITS archive](https://doi.org/10.1007/s11207-022-02078-2) · [MEDOC archives and data dictionary](https://idoc.osups.universite-paris-saclay.fr/medoc/data/prominence-spectral-atlas/)

~~~sh
mkdir -p "$out/source"
curl -fLsS 'https://media.springernature.com/full/springer-static/esm/art%3A10.1007%2Fs11207-022-02078-2/MediaObjects/11207_2022_2078_MOESM1_ESM.zip' -o "$out/source/curdt.zip"
medoc='https://idoc.osups.universite-paris-saclay.fr/wp-content/uploads/2013/10'
curl -fLsS "$medoc/full_sp.zip" -o "$out/source/medoc.zip"
curl -fLsS "$medoc/SNG_QS.zip" -o "$out/source/qs-windows.zip"
python3 -m "$study.extract" --source-dir "$out/source" --out "$out"
~~~

SHA-256 for the delivered files, in the order above, is
~~~text
190126bb5e22371d06baeadb9b9c8d0525d4bfcb23a799149b08b1b9404006fd  curdt.zip
41105b81ebcf2912f813d076d58116602cb48a67baa0a57fa2d1ba5dfbf5139c  medoc.zip
a11fba3e80887311ee3c9acd8acf70f0b5b89a3b7ebf70ccfd461dfec18ecf4c  qs-windows.zip
~~~
