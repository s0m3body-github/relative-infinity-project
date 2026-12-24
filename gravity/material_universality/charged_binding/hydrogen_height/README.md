# Does hydrogen take the same energy to ionize at a different gravitational potential?

A clock transition compares the energies of two bound levels. Pulling hydrogen apart measures a difference between the atom and a free proton and electron. The distinction matters for falling matter. If the energy required for separation is $I$ and its local fractional response to $u=\Delta\Phi/c^2$ is $\beta_I$, binding lowers the passive mass of the atom by $I(1+\beta_I)/c^2$ in the weak, conservative model. The project already tests the inertial side of that statement with molecular ions. Here Earth’s orbit supplies a change in solar potential for two measured hydrogen transitions. [Molecular masses and separation work](../README.md) · [Derivation and counterexamples](derivation.md)

The subsequent 2S–8D study recovers 17 dated daily frequencies and tests the signed interaction constructed here. The measured ladder now reaches 98.4375% of ground-state binding. [Higher excitation, two power fits and the surviving counterexample](../rydberg_transport/README.md)

The transitions run from 1S through 2S to 6P and span **97.22% of the ground-state ionization energy**. Under a local extra interaction proportional to $\exp(-4r/a_0)$, their measured frequencies give **$\beta_I-\beta_{\rm Cs}=-0.00650\pm0.00361$**. This is the change in the ionization-energy-to-caesium-frequency ratio per unit $\Delta\Phi/c^2$. Across a typical perihelion-to-aphelion potential change of $3.30\times10^{-10}$, the inferred fractional change is $(-2.14\pm1.19)\times10^{-12}$. Zero is the prediction of both the constant-strength Hajduch model and GR. The uncertainty is one standard error under stable run calibrations. [Measured fits and signed residuals](data/results.json) · [Earth–Sun apsides](../../../../clocks/solar_potential/earth_sun.csv)

For an arbitrary mixture of same-sign exponential interactions with ranges up to half a reduced Bohr radius, the nominal 95% interval is **[−0.01386, +0.00058]**. The measurement limits a class of extra interactions. A signed mixture can shift the threshold while leaving both optical gaps and the hydrogen hyperfine clock unchanged to first order. This obstruction also has a proof for any finite set of bound-state frequency differences. [Exact transfer, amplitude-dependent bound and obstruction](derivation.md)

## Two steps up the same atom

The frequency observable is a local ratio to caesium. The common gravitational redshift cancels at the laboratory. We regress changes in that ratio on the solar monopole potential at Earth’s centre, $u=GM_\odot(1-{\rm au}/r)/({\rm au}\,c^2)$, positive near aphelion. A receiver counts optical phase against the reference over its interrogation interval. Heliocentric geometric ranges come from JPL Horizons at 12:00 UTC on the campaign dates. The daily range and the adopted constant $GM_\odot$ enter both predictions identically. Interpreting a seasonal component as scalar coupling assumes stable laboratory clocks and transfers, usual velocity shifts, and no competing seasonal or directional effect. [Daily ranges](data/earth_sun.csv) · [JPL Horizons API](https://ssd-api.jpl.nasa.gov/doc/horizons.html)

| Measured change | Published value, Hz | Rebuilt from fluorescence, Hz | Hajduch and GR residual, Hz |
| --- | ---: | ---: | ---: |
| 1S–2S, February 2003 minus June/July 1999 | −29 ± 57 | — | +29 |
| 1S–2S, November minus May/June 2010 | −17 ± 15.0 | — | +17 |
| 2S–6P₁/₂, run B minus A | −4,908 ± 2,080 | −4,898 | +4,908 |
| 2S–6P₁/₂, run C minus A | −1,264 ± 2,404 | −1,191 | +1,264 |
| 2S–6P₃/₂, run B minus A | −1,266 ± 2,261 | −1,279 | +1,266 |

Residual means prediction minus observation. Each prediction uses its own earlier measurement as the frequency origin within an apparatus or branch. The three 6P contrasts have a joint $\chi^2=6.07$ for three degrees of freedom under the nominal covariance. The first is 2.36 standard errors from zero. The suite retains a gap for both theories under its individual 1.96-error criterion. With these three retrospective contrasts the joint 95% cutoff is 7.815. Neither statistic identifies a gravitational effect. [Optical centroids](https://doi.org/10.1103/PhysRevLett.110.230801) · [Published 6P frequencies, Fig. 4](https://doi.org/10.1038/s41586-026-10124-3)

![Hydrogen frequency changes with measured uncertainties and independent reductions](data/seasonal.png)

Error bars show one standard error using the printed marginal errors with independent groups before forming differences. Both 6P₁/₂ comparisons use the same spring anchor. Open squares give the authors’ values before their experiment-specific corrections. Crosses use our fits of the archived fluorescence counts. [Figure source data](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41586-026-10124-3/MediaObjects/41586_2026_10124_MOESM6_ESM.xlsx) · [Scan archive](https://zenodo.org/records/15874385)

### 1S–2S and caesium over four epochs

Matveev et al. give the four centroids as $+109(44),+80(34),+35(10),+18(11)$ Hz above 2,466,061,413,187,000 Hz. The older pair used a different beam and line analysis. Its mean differs from the 2010 mean by 2.4 standard errors. We give each era a separate frequency origin. The early change and its uncertainty come directly from Fischer et al. The 2010 standard errors of 10.4 and 10.8 Hz come from the original budgets. The May apparatus used the transportable FOM fountain. November used PTB’s CSF1 over a 920 km fibre. The latter experiment corrected the differential terrestrial redshift by −128.70(11) Hz, its second-order Doppler shift by +34.2(8.0) Hz and its quadratic 243 nm light shift by −10.7(2.0) Hz. The recalibration between fountains matters at this resolution. [Fischer et al.](https://doi.org/10.1103/PhysRevLett.92.230802) · [Parthey et al.](https://doi.org/10.1103/PhysRevLett.107.203001) · [Matveev et al.](https://doi.org/10.1103/PhysRevLett.110.230801)

For 1999 Niering reports ten measurement days within two weeks. We give the whole June–July window uniform weight because its daily weights are unresolved. Fischer’s dated nozzle plot identifies the twelve February 2003 weekdays. For May 2010 we use the twelve-day window starting May 30, omit the rejected June 9 comb data, and for November use the five days from November 22. We average daily potentials equally for these four printed means. Moving each mean anywhere within its respective daily potential range varies the fitted central slope from $2.58$ to $2.81$ in units of $10^{-5}$. [1999 campaign](https://edoc.ub.uni-muenchen.de/401/) · [Fischer, Fig. 7.3](https://edoc.ub.uni-muenchen.de/2466/) · [Parthey, chapters 5 and 6](https://edoc.ub.uni-muenchen.de/13943/) · [Campaign inputs](data/campaigns.csv)

The fitted $\beta_{12}-\beta_{\rm Cs}$ is $(2.69\pm2.19)\times10^{-5}$. The 2010 pair alone gives $(2.57\pm2.27)\times10^{-5}$. Fitting a free common linear drift gives $(2.31\pm2.92)\times10^{-5}$ and $-3.7\pm18.7$ Hz/year. If every nonstatistical 2010 uncertainty were positively correlated between campaigns, the combined slope would become $(2.60\pm1.11)\times10^{-5}$. Taking maximal anticorrelation gives $(2.77\pm2.83)\times10^{-5}$. The published budgets include different fountains and separate counting noise. The nominal inference uses their separate total errors. [Fits and timing sensitivity](data/results.json)

### From fluorescence counts to a second seasonal measurement

The 2019 MPQ data include seventeen groups with different beam settings or runs. Five groups repeat the spectroscopy settings across seasons. For 6P₁/₂ they use 30 μW in runs A, B and C. For 6P₃/₂ they use 15 μW in A and B. All use zero imposed beam angle and 56.5° polarization. The preparation beam power and its detuning still vary. Run A covers late March and early April, B late May and early June, C late July and early August. The comb is referenced to a GNSS-calibrated hydrogen maser. Each cycle includes the maser-to-caesium correction. [Archived measurement protocol](https://zenodo.org/records/15874385) · [Preparation and calibrations](https://edoc.ub.uni-muenchen.de/29054/) · [Recorded preparation settings](data/preparation.csv)

Using the authors’ acceptance masks, we fitted **25,391 velocity- and detector-resolved line centres from 815 distinct scans in 67 freezing cycles**. We used Poisson-weighted Voigt profiles, the archived simulated quantum-interference and light-force shifts, the beam’s second-order Doppler correction, and an extrapolation of line position to zero speed. Detector estimates share noise. We used their within-group measured correlation for paired scans and retained single-detector scans. We applied the per-cycle reference correction and increased the uncertainty for excess scatter within a cycle. The authors also model small sampling and apparatus effects. The maximum difference between our three run changes and their final changes is 73.2 Hz. The scored observations and group errors are their published Fig. 4 values. [Scan reduction](scans.py) · [67 dated cycles](data/cycles.csv) · [Published group means](data/figure4.csv)

| 2S–6P analysis | $\beta_{26}-\beta_{\rm Cs}$ | What changes |
| --- | ---: | --- |
| Published corrected groups | −0.02415 ± 0.01335 | Separate branch origins, shared A anchor |
| Reconstructed groups | −0.02399 ± 0.01335 | Same windows and marginal errors |
| Before experiment-specific corrections | +0.01190 ± 0.01335 | Fig. 4 open-marker frequencies with the same weights |
| Common non-counting error within each branch | −0.02612 ± 0.01189 | Fully correlated component estimated after subtracting counting variance |
| Free offset common to run B | −0.00533 ± 0.02071 | B offset −2.69 ± 2.27 kHz |
| Linear drift also fitted | −0.05873 ± 0.03128 | Drift +17.5 ± 14.3 kHz/year |
| Measured preparation power and detuning also fitted | −0.03634 ± 0.02083 | Per-cycle fit with a shared final correction per group |
| Free origin for each of five groups | +0.1895 ± 0.1426 | Within-group variation only, including excess scatter |

We weight the solar potential within each group by the inverse of the reconstructed cycle variance. The nominal covariance of the two differences sharing G1A contains $1.9584\times10^6\ {\rm Hz}^2$ off the diagonal. The full cross-run systematic covariance is unresolved. Using only G1A and G1B to forecast G1C from potential gives prediction minus observation $-3.87\pm2.53$ kHz. The between-run result owes much of its sensitivity to the stability of the apparatus. Allowing an independent offset for each group leaves roughly ten times the uncertainty in the optical slope. [Covariance, forecasts and sensitivity fits](data/results.json)

## The hydrogen maser and an absolute redshift

Ashby, Parker and Patla found $\beta_{\rm H\,maser}-\beta_{\rm Cs}=(2.24\pm2.48)\times10^{-7}$ from four hydrogen masers and eight caesium fountains. They removed slow maser ageing and included the small Jupiter potential. The four published maser fits give $(2.248\pm2.484)\times10^{-7}$ by inverse-variance combination of rounded values. The fountains are shared and the individual time series are available from the authors on request. The suite scores their pooled result once. [Primary paper and supplement](https://doi.org/10.1038/s41567-018-0156-2) · [Four maser estimates](data/masers.csv)

Delva et al. measured the anomalous **terrestrial potential response** of hydrogen masers on two eccentric Galileo satellites, $h=(0.19\pm2.48)\times10^{-5}$, from 359 and 649 satellite-days. The orbital velocity, multipoles and external tides enter the reference clock model. The analysis accounts for clock drift, coloured noise, orbit error, temperature and magnetic fields. Table II gives separate satellite results of $(-0.77\pm2.73)\times10^{-5}$ and $(6.75\pm5.62)\times10^{-5}$. The joint solution has statistical, orbit, temperature and magnetic components $1.32,0.70,0.55,1.91$ in the same units. Herrmann et al. obtain $(4.5\pm3.1)\times10^{-5}$ in the potential-only convention on overlapping spacecraft data. Combining the two papers would count the satellite records twice. [Delva et al.](https://doi.org/10.1103/PhysRevLett.121.231101) · [Herrmann et al.](https://doi.org/10.1103/PhysRevLett.121.231102) · [Satellite budgets](data/galileo.csv)

If Earth and Sun have the same anomalous coupling, these two microwave measurements give $\beta_{\rm Cs}=(0.168\pm2.480)\times10^{-5}$. Adding it to the optical result gives an absolute threshold coefficient of $-0.00650\pm0.00361$ at the displayed precision. With source-dependent couplings, the solar optical experiments retain their sensitivity to the caesium-relative threshold. Further specifying a common electric and magnetic strength with fixed particle masses and spin factors gives an absolute coefficient of $(4.24\pm4.52)\times10^{-5}$. This tighter result depends on the magnetic hypothesis. Its forecast for the independent 6P optical slope lies 1.81 combined standard errors above the measured value. [Spin response and propagation of the shared clock errors](derivation.md)

## Where the final separation step can be tested

Scheidegger and Merkt measured 2S transitions to $n=20,24$ hydrogen Rydberg states. Combining their inferred series limit with the published 1S–2S and 1S hyperfine frequencies gave a ground-state $F=0$ ionization frequency of **3,288,087,922,407.2 ± 3.7 (stat.) ± 1.8 (syst.) kHz**. The absolute value reuses the lower optical interval. Their thesis lists 895 spectra in all and 525 in the final selection. It identifies 304 earlier $n=20$ spectra with a different beam alignment and a Doppler dependence. The early plot uses its own frequency origin. The accepted spectra are grouped by field strength, initial hyperfine level and principal quantum number. I found no public scan table tying their line centres and calibrations to dates. Reporting the pooled uncertainty as an annual limit would assign the experiment a potential baseline it has not published. An older electron-impact study also measured atomic hydrogen at the continuum onset. It reports the threshold shape as a function of collision energy. [2024 ionization measurement](https://doi.org/10.1103/PhysRevLett.132.113001) · [Campaign selection and spectra, thesis chapter 6](https://www.research-collection.ethz.ch/server/api/core/bitstreams/448f93e5-a4a3-4b7f-aa6a-ebe35b018d9c/content) · [Electron-impact threshold measurement](https://doi.org/10.1103/PhysRev.167.43)

The most discriminating record here is a **dated, same-reference 2S–Rydberg frequency difference**, retaining Stark fields, Doppler settings and alignment for each run. For our explicit interaction invisible to the two optical gaps and the 1S maser, the $n=20$ fractional response is 3.93–4.04 times the ground-state threshold anomaly. The $n=24$ interval is 3.97–4.03. For a threshold coefficient of +0.001 and the Earth-orbit potential span quoted above, the measured 813.805 THz $2S(F=1)$ to $n=20$ carrier would rise by about 1.056–1.085 kHz from perihelion to aphelion at linear order when compared with a reference insensitive to this interaction. A simultaneous ratio to hydrogen 1S–2S would cancel a common caesium reference response. The published pooled transition has 4.5 kHz statistical and 1.8 kHz systematic uncertainty. These are forecasts in a fixed-$n$, $|m|=1$ reduction, before the apparatus Stark extrapolation. A calibrated work measurement with an electron physically separated from its proton would test the continuum response more directly. The evolution law for arbitrary composite matter and its active gravitational source remains open. [Exact counterexample and high-state calculation](derivation.md)

## Reproduction

The stored fits and simulator cases run offline with Python’s standard library. The raw line fits and independent wavefunction check additionally use NumPy and SciPy. The plot uses Matplotlib. The raw replay was checked with NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. Run from the project root.

~~~sh
study=gravity.material_universality.charged_binding.hydrogen_height
out=build/hydrogen-height-reproduction
mkdir -p "$out"
python3 -S -m "$study.study" --out "$out/results.json"
python3 -S -m unittest simulator.test_hydrogen_height
python3 -S -m simulator check --case hydrogen-6p-seasonal-lines --json
python3 -m "$study.radial_check"
python3 -m unittest "$study.test_radial"
python3 -m "$study.figure" --out "$out/seasonal.png"
~~~

The data groups are fixed by their published branch, spectroscopy power, polarization and imposed beam angle. To rebuild the reduced data, use the public ZIP and publisher spreadsheet. The independent Voigt fits take several minutes on a multicore machine. Raw data are fluorescence counts already binned by atomic velocity.

~~~sh
curl -fLsS https://zenodo.org/api/records/15874385/files/H2S6P2019Condensed_v1.zip/content -o "$out/dataset.zip"
unzip -p "$out/dataset.zip" 2026-01-03_condensed_dataset.zip > "$out/scans.zip"
curl -fLsS 'https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41586-026-10124-3/MediaObjects/41586_2026_10124_MOESM6_ESM.xlsx' -o "$out/fig4.xlsx"
OPENBLAS_NUM_THREADS=1 python3 -m "$study.scans" "$out/scans.zip" --out "$out/cycles.csv"
python3 -S -m "$study.inputs" --figure4 "$out/fig4.xlsx" --preparation "$out/scans.zip" --ephemeris --out "$out"
~~~

SHA-256 of the outer archive is **c2e98fb0c53961c6aa9c632f374892ff2f48ea3784fda6b13550c5273f6ca079**, of the inner scan ZIP **6d2f88ea10356c1f299d5cafc62f673875c0810fd71863ef84548df8f4a98851**, and of the source workbook **38e0d82667036d310c2131af7167253621038e73ab69d3b7b0bcc930318732f5**. The other live cases are named **hydrogen-optical-season**, **hydrogen-maser-caesium-season** and **galileo-hydrogen-redshift**. [Executable measurements](records.py) · [Mathematical and data regression checks](../../../../simulator/test_hydrogen_height.py)
