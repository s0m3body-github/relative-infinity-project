# Can laboratory hydrogen reveal a seasonal change in separation work?

The Zürich transition from metastable hydrogen to the \(n=24\) Stark manifold would carry **99.93%** of a ground-state ionization shift in the linear Stark limit for the project's six-term short-range interaction. The same interaction leaves the three earlier optical intervals and the hydrogen maser unchanged to first order. We recovered **525** individual Zürich threshold estimates with their plotted uncertainties. Their public indices identify preparations but supply no acquisition dates. The dated MIT experiment reaches still higher states, yet its 27→28 circular interval has only **\(2.83\times10^{-75}\)** of the fractional threshold response to this interaction. The two archives thus answer different parts of the material-response question. [Zürich measurements](https://doi.org/10.1103/PhysRevLett.132.113001) · [MIT experiment](https://hdl.handle.net/1721.1/8292) · [Finite response and clock derivation](derivation.md)

The seasonal coefficient of interest is the fractional change of ground-state separation energy in units of a local hydrogen clock, divided by the change in \(u=\Phi_\odot/c^2\). The constant-strength Hajduch model and GR both give zero. A coefficient of **0.001** gives **1.085 kHz** between terrestrial perihelion and aphelion on the ground-state threshold frequency scale. The best balanced two-season design using the published 525-scan dispersion would have a **4.8 kHz** standard error. These numbers characterize sensitivity. The public data reviewed here leave the terrestrial seasonal threshold coefficient unmeasured. [Reconstructed results](data/results.json) · [Earlier solar continuum comparison](../hydrogen_continuum/README.md)

The York archive supplies 116 dated microwave reversals. The positive 2S–2P emission gap amplifies the earlier six-term threshold shift by a factor of 130.07. The inferred coefficient depends on the transfer of the RF frequency zero after reinstallation. [Microwave measurements and independent optical repeat](../lamb_transport/README.md)

![Zürich Stark branch midpoints, MIT circular-state measurements on four dates, and the 525 Zürich threshold estimates grouped by preparation](data/hydrogen-spectroscopy.png)

## What survives the electric-field calibration

Scheidegger et al. resolved \(k=-2,0,+2\) components of the \(n=20\) manifold. Each component has two Doppler peaks from opposite light directions. We recovered all **788 experimental markers** from four published field sweeps and fitted the two peak positions in each branch. The outer-branch midpoints move by **−77.01 and +76.83 MHz per (V/cm)** between 0.4012 and 1.5794 V/cm. A common shift of the hydrogen transition moves both branches together. An error in the field moves them in opposite directions. A positive weighted mean of the two branches can therefore remove the first-order field error while retaining their common energy shift. For the three adjacent pairs of measured fields, the required weight on the negative branch lies between 0.4989 and 0.5002. [Published spectra and lineshape](https://doi.org/10.1103/PhysRevA.108.042803) · [Recovered spectra](data/stark_spectra.csv) · [Twelve fitted doublets](data/stark_peaks.csv)

The source fits the applied field from the same spectra. Our secants establish the signs and scale of the branch responses within that calibration. The Gaussian doublets are a diagnostic with a blinded horizontal origin. The measured comparison uses the authors' corrected Bohr centres, including the Stark shift of 2S, the upper-state structure and asymmetric line profiles. Calibrating the centre at 0.4 V/cm gives observed changes of **+21, −20 and 0 kHz** at 0.8, 1.2 and 1.6 V/cm. The shared anchor contributes \(441\ {\rm kHz}^2\) to each off-diagonal covariance. All three are within one combined fit error of zero. These four sweeps can overlap the Zürich threshold campaign. [Table II and Fig. 9](https://arxiv.org/abs/2309.12721) · [Field settings and fit errors](data/stark_fields.csv)

| Upper state | Fraction of the absolute ground threshold shift in the optical photon energy | Expected change for the 1.085 kHz target |
| --- | ---: | ---: |
| \(n=20,\ k=\pm2,\ |m|=1\) | 0.998413 | 1.0830 kHz |
| \(n=20,\ k=0,\ |m|=1\) | 0.998633 | 1.0832 kHz |
| \(n=24,\ k=\pm2,\ |m|=1\) | 0.999279 | 1.0839 kHz |
| \(n=24,\ k=0,\ |m|=1\) | 0.999353 | 1.0840 kHz |

These are first-order orbital predictions for the specified interaction on the leading hydrogenic Stark eigenstates. In a fixed \(n\) manifold, allowing *any* mixture with \(|m|=1\) gives the wider ranges **0.93304–1 at \(n=20\)** and **0.96115–1 at \(n=24\)**. Admitting an \(s\) component raises the upper ends to 1.02208 and 1.01285. Mixing between different \(n\), a change in the lower hyperfine splitting, and how the instrument fits blended components require their own treatment. The dated MIT circular transitions measure fractional changes within the Rydberg spectrum, for which the corresponding gains are \(2.83\times10^{-75}\) and \(3.97\times10^{-83}\). [Finite matrix and radial calculation](response.py) · [Interaction that evades the earlier clocks](../rydberg_transport/derivation.md)

## What the 525 individual threshold estimates establish

The final study retained 84 spectra of \(20\leftarrow2S(F=0)\), 275 of \(20\leftarrow2S(F=1)\) and 166 of \(24\leftarrow2S(F=1)\). We extracted the vertical error bars in thesis Fig. 6.7 and checked each against its independently drawn dot. Frequencies are offsets from 822,025,399,526.7 kHz. Among 895 spectra obtained in total, the thesis discusses rejecting 304 early \(n=20\) spectra and the 53 and 13 spectra at \(n=30,40\). High optical power damaged the fibre and affected mirror alignment. The early residual Doppler check used a blinded origin. An exposure date, a frequency anchor and a transfer across that apparatus change would be needed to use it as an earlier epoch. [Scheidegger thesis, §§6.3–6.4](https://doi.org/10.3929/ethz-b-000640084) · [All retained points](data/zurich_scans.csv)

| \(n,F\) | Scans | Recovered inverse-variance mean offset, kHz | Error from plotted bars, kHz | Published dispersion error, kHz | Reduced \(\chi^2\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 20, 0 | 84 | +9.56 | 5.47 | 6.8 | 1.50 |
| 20, 1 | 275 | −2.61 | 2.44 | 3.5 | 2.02 |
| 24, 1 | 166 | +0.68 | 2.44 | 3.6 | 2.01 |
| Combined | 525 | −0.01 | 1.65 | 2.4 | 1.93 |

The three published mean markers are +9.40, −2.62 and +0.74 kHz on their enlarged axis. The inverse-variance reconstruction differs by up to 0.16 kHz. The unweighted sample standard deviation is 62.85 kHz. The journal's final pooled 2S(\(F=1\)) threshold is **822,025,399,526.6 ± 3.7 (stat.) ± 1.8 (syst.) kHz**. Its error budget includes 2.4 kHz from first-order Doppler shifts and 1.6 kHz from residual quadratic Stark shifts, in addition to the scan dispersion. The thesis gives 1.9 kHz systematic. Each scan measures a bound transition and uses a calculated tail to infer the threshold. [Journal value and error budget](https://doi.org/10.1103/PhysRevLett.132.113001) · [Thesis means and error bars](https://doi.org/10.3929/ethz-b-000640084)

### Checking the tail with independent experiments

Subtracting the three measured Bohr centres in two different ways removes the common frequency origin. The independent inputs are the Colorado 2S hyperfine interval and MIT's final Rydberg frequency from circular states, including its **69 kHz** uncertainty. For the latter we retain the finite-mass convention of MIT Table 8.3. The optical Stark corrections and the Bohr \(1/n^2\) law are physical inputs. Both models give the following signed comparisons. [Zürich centres](data/bohr_centres.csv) · [Colorado hyperfine measurement](https://doi.org/10.1103/PhysRevLett.130.203001) · [MIT Tables 8.3 and 8.6](https://hdl.handle.net/1721.1/8292)

| Difference | Observed, kHz | Independent prediction, kHz | Prediction minus observed, kHz | Combined error, kHz |
| --- | ---: | ---: | ---: | ---: |
| \(20\leftarrow2S(0)\) minus \(20\leftarrow2S(1)\) | 177,568.9 | 177,556.83887 | −12.06 | 7.65 |
| \(24\leftarrow2S(1)\) minus \(20\leftarrow2S(1)\) | 2,511,705,805.2 | 2,511,705,801.94 | −3.26 | 5.02 |

The nominal errors assume that the extra absolute corrections are common to the optical groups. The \(20\leftarrow2S(1)\) frequency contributes \(12.25\ {\rm kHz}^2\) shared covariance, giving joint \(\chi^2=2.51\) for two differences. Allowing independent full quoted errors for the three optical groups instead gives 9.03 and 6.92 kHz. Their systematic covariance across preparations is unresolved. The field checks and spacing test reuse some spectroscopy. [Joint calculation and alternative errors](data/results.json)

Fitting the \(1/n^2\) tail amplitude from the two Zürich \(F=1\) centres themselves gives **822,025,399,534.85 kHz** for the 2S limit. It is 8.25 kHz above the published pooled estimate. Both use the same scans. The two-level estimate has **14.22 kHz** error from scan dispersion, or 19.56 kHz if full absolute errors are independent. Using this combination at both ends of Earth's orbit would allow a different Coulomb-tail amplitude at each epoch. With the present scan precision its optimistic seasonal coefficient error would rise to **0.0262**. An arbitrary change in the shape of the tail can still affect that inference. [Two-level cancellation and first uncancelled term](derivation.md)

## What is actually dated

De Vries measured hydrogen with a caesium-referenced millimetre-wave source. Table 8.1 gives 11 records on **April 12, May 8, May 16 and May 21, 2000**. Section 8.3 dates the example May 8 exposure to 2000. We joined its table of settings to Table 8.4 by set number. The latter caption says 27→28 throughout, while Table 8.1 identifies sets 8–11 as 29→30. Each record averages the two magnetic transitions and uses a near-circular-state Stark calibration. The laboratory checked its caesium clock against US Naval Observatory time with Loran. [Acquisition and reduction, §§7.4 and 8.1–8.4](https://hdl.handle.net/1721.1/8292) · [Transcribed records](data/mit_circular.csv)

For the same 27→28 transition at high count rate, May 16 minus April 12 gives **−12 ± 42 and −16 ± 47 kHz** on the reduced \(cR_\infty\) scale for positive and negative bias. Giving the polarities equal weight yields **−1.35 ± 3.05 Hz on the actual 316 GHz line**. The resulting caesium-relative coefficient is **−0.051 ± 0.115** under stable corrections. Solar potential increased by \(8.365\times10^{-11}\) between the two local noons. Moving the acquisition times anywhere inside the logged days changes the central result from −0.0524 to −0.0495. Ordinary local clock transport predicts zero. [Four geometric Earth–Sun ranges](data/earth_sun.csv) · [JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html)

The reversal removes a polarity-odd offset if it has equal magnitude within each date. The bias magnitude changes from 0.2 to 0.5 V, and count rates change from 1.10 to 1.15–1.22 in units of \(10^4\,{\rm s}^{-1}\). Low-density, positive-bias data alone give **+0.091 ± 0.889** over May 8–16 with the nominal fit errors. A complementary comparison holds positive bias near 0.2 V and uses the separately measured May 16 low-minus-high density contrast, assuming this correction transfers between voltages. It gives **−0.077 ± 0.294**. No nominal \(n\), field magnitude and density class combination repeats on two dates. Allowing a free offset for each such combination removes all date information. The 29→30 measurements occupy a single date. [Bias, density and acquisition controls](data/mit_circular.csv) · [Definition of the sensitivity fits](records.py)

The MIT authors explicitly omit high-density runs from their adopted Rydberg frequency because coherent dipole interactions distort the line. The five low-density values reproduce their offset of **306 ± 18 kHz** with reduced \(\chi^2=3.35\). They enlarge the fit error to 33 kHz and add a correlated 36 kHz dipole allowance linearly. On May 16 alone, the low-density negative-minus-positive bias change is **125 ± 55 kHz** before that error inflation. These limitations apply to interpreting the date comparisons as gravity. [MIT §§8.4.2–8.4.4](https://hdl.handle.net/1721.1/8292)

## What would measure the missing coefficient

The most informative archival item is the **acquisition log joining the accepted Zürich scan IDs to UTC, field, Doppler doublet and reference-clock records**. With it the first calculation is the potential variation *within* each repeated preparation and field setting, after allowing for alignment and clock drift. The published scatter implies a ground-coefficient error of **0.00443** even for balanced apsides, unit signal transfer and independent dispersion like the existing run. Counting only the plotted fit bars gives 0.00303. A same-precision campaign would need about **10,300 accepted scans** for the proposed 0.001 coefficient to equal one standard error, or about **39,500** for it to equal 1.96 standard errors, under those ideal assumptions. Neither count accounts for a seasonal frequency offset. [Information bound and design assumptions](derivation.md)

For a hydrogen reference, recording the optical **1S–2S** interval alongside ionization is especially efficient. Using the earlier measured clock slopes to transfer the nominal readout from a caesium scale would contribute **\(5.5\times10^{-6}\)** to the uncertainty in the coefficient of \(I/(h\nu_{12})\). Reconstructing the earlier solar observable \(I/(h\nu_{16})\) with the historical 2S–6P data contributes **0.00305**. These are different, explicitly defined observables. Both retain the full threshold signal for the specified interaction. The Zürich probe was linked by optical fibre to the METAS hydrogen maser contributing to UTC(CH). A pulsed 243 nm laser prepared 2S. A contemporaneous precision 1S–2S frequency record would supply the missing hydrogen reference. [Clock derivation](derivation.md) · [Earlier measured optical slopes](../hydrogen_height/README.md) · [Zürich frequency chain](https://doi.org/10.3929/ethz-b-000640084)

## Reproduction

Run from the project root. The study and measured cases use the standard library. The source-figure extraction uses PyMuPDF, the optional doublet refit uses NumPy and SciPy, and plotting uses Matplotlib.

~~~sh
study=gravity.material_universality.charged_binding.seasonal_ionization
out=build/seasonal-ionization-reproduction
python3 -S -m "$study.study" --out "$out"
python3 -S -m unittest simulator.test_seasonal_ionization
python3 -S -m simulator check --case hydrogen-rydberg-series-spacing --table
python3 -S -m simulator check --case hydrogen-circular-ramsey-dates --table
python3 -S -m simulator check --case hydrogen-rydberg-stark-centres --table
python3 -m "$study.study" --out "$out" --plot
~~~

To re-extract the numerical plots and ephemeris, use the primary files below. The extractor checks the thesis edition and the embedded Fig. 9 PDF by SHA-256. The MIT thesis PDF for the manually transcribed tables has digest \(\texttt{71da24ec71e17a73796ce49843b9cd9d6502a98dc6685cf1554470998f81d06f}\). Each scan offset is figure-derived to 0.001 kHz rendering precision. Original scan files, per-scan UTC and frequency-reference logs are outside this extract. [ETH thesis](https://doi.org/10.3929/ethz-b-000640084) · [PRA source figures](https://arxiv.org/abs/2309.12721) · [MIT thesis](https://hdl.handle.net/1721.1/8292)

~~~sh
mkdir -p "$out/source"
curl -fLsS 'https://www.research-collection.ethz.ch/server/api/core/bitstreams/448f93e5-a4a3-4b7f-aa6a-ebe35b018d9c/content' -o "$out/source/thesis.pdf"
curl -fLsS 'https://arxiv.org/src/2309.12721v1' -o "$out/source/pra.tar"
python3 -m "$study.extract" --thesis "$out/source/thesis.pdf" --stark-source "$out/source/pra.tar" --ephemeris --out "$out"
python3 -m "$study.peaks" --spectra "$out/stark_spectra.csv" --out "$out"
~~~
