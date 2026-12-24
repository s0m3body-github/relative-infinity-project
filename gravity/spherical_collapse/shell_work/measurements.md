# Two observations of the Sun's gravity

One experiment measures light passing a nearly stationary source. The other compares energy actually leaving the Sun with a change in the attraction inferred from planetary tracking. Neither experiment prepares a moving thin shell. They test consequences of the proposed law under different physical assumptions.

## Light passing the Sun

The 1919 Sobral 4-inch estimate was 1.98″ ± 0.12″ probable error at the limb. Príncipe gave 1.61″ ± 0.30″ probable error. The focus and scale problem on the Sobral astrograph produced a lower estimate. The existing suite retains these distinctions and the individual-star reanalyses. The shell law gives the full 1.75119″ coefficient with the Sun's measured mass scale and nominal radius. A unit radial ruler with the same clock law gives 0.87560″. [Expedition and individual-star records](../../solar_deflection/README.md) · [Dyson, Eddington and Davidson](https://doi.org/10.1098/rsta.1920.0009)

Fomalont and colleagues measured positions of 3C279, J1246 and J1248 relative to J1304 in October 2005. Table 4 gives ten source-sessions and two coordinates each. The correlator already removed the GR deflection. The reported numbers are the remaining changes relative to the inverse-variance weighted October 1 and 18 positions at each frequency. October 6 and 7 lacked suitable near-Sun positions. October 10 has two separate 3C279 half sessions. The fixed full-bending prediction is therefore zero in this record. [Paper, Tables 1, 3, 4 and 5](https://arxiv.org/abs/0904.3992)

We rebuilt the geometric coefficient with each scheduled scan's UTC midpoint and duration at 43, 23 and 15 GHz. DE430 gives Sun minus terrestrial geocentre at TDB epochs. For unit source and Sun directions $n,v$ at observer distance $d$, the first-order apparent deflection is $(2GM_\odot/c^2d)[(n\cdot v)n-v]/(1-n\cdot v)$. Project each source in its local east/north basis, average by scheduled duration, and subtract J1304 observed in that band and session. The October 11 3C279 differential magnitudes are 93 and 64 mas at 43 GHz. The paper illustrates them as about 100 and 66 mas. No observation on October 6 or 7 was imputed. The stored geometry uses scheduled scan times. The actual surviving baseline, weather and visibility weights would be needed to duplicate the correlator-level fit. [NRAO BF080 schedules](https://www.vlba.nrao.edu/astro/VOBS/astronomy/oct05/) · [JPL DE430](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de430.bsp)

For the nominal prediction, subtract the same two weighted control epochs from the computed deflection. For the corona-corrected record, propagate the three band-specific predictions through the weighted intercept of position versus $\nu^{-2}$. The speed-dependent binding law predicts $-\lambda D/2$ mas for a differential GR deflection $D$. Fit this one signed coefficient after the original data reduction. Formal errors use the published position errors without a rescaling. All rows use the same nights.

| Treatment | Fitted $\lambda=1-\gamma$, in $10^{-4}$ | Fitted $\chi^2$/dof |
| --- | ---: | ---: |
| Corona corrected, control geometry subtracted | $+2.78\pm3.56$ | 0.945 |
| Same positions, add covariance from repeated control epochs | $+3.45\pm4.26$ | 0.873 |
| Same positions, session deflection used directly as in the paper's displayed fit | $+2.36\pm3.21$ | 0.948 |
| Authors' Table 5, corona corrected | $+2.4\pm3.2$ | 0.9 |
| 43 GHz alone | $+0.70\pm2.86$ | 2.17 |
| 23 GHz alone | $-6.42\pm3.95$ | 14.68 |
| 15 GHz alone | $-1.82\pm3.75$ | 27.48 |

At fixed $\lambda=0$ the diagonal $\chi^2$ is **18.56 for 20 coordinates**. The residual RMS is **0.155 mas** for Hajduch and GR and **59.85 mas** for $\lambda=1$. The simulator retains all 20 signed residuals and the direct model differences. Its 31.411 threshold is the 95% independent-Gaussian reference for 20 fixed coordinates. Shared calibration, atmosphere and the authors' position-error floors limit its statistical meaning. For the shared-control sensitivity we add the two-date reference variance in each source, band and coordinate, propagating its cross-night covariance through the three-frequency intercept. Unknown inter-band and cross-source covariance remain. The direct-frequency residuals rise towards lower frequency, as expected from the solar corona.

The additional October 5 exclusion gives reduced $\chi^2=1.11$ at 43 GHz and 9.19 at 23 GHz in our diagonal table reconstruction. Table 5 reports 1.1 and 4.7. The discrepancy at 23 GHz is retained. The authors' final $\gamma=0.9998\pm0.0003$ summarizes overlapping reductions. Scoring only the corona-corrected coordinates avoids counting them four times. [Published analysis](https://arxiv.org/abs/0904.3992) · [Numerical fits and control sensitivities](results/comparison.json)

## Energy leaving the Sun

Planetary tracking measures $y=\dot{(GM_\odot)}/(GM_\odot)$. We predict it from incident energy per proper second at a finite sphere of radius 1 AU. At fixed $G$, $y=-D^2(P+N+W-I)$, with positive photon, neutrino and wind losses $P,N,W$, an infall rate $I$ and $D^2=1-2GM_\odot/(Rc^2)$. The finite prediction obtains a work coefficient by transferring a symmetric packet at the boundary, then converts the clock rate. The reference uses the spherical GR luminosity balance. Both corrections from the 1-AU clock are below two parts in $10^8$. The wind reaches different planetary radii at different times. Its travel times are short on these campaign baselines and no date-specific interior flow field was fitted. The results file also gives the quadratic work term for a single finite packet of one year's nominal energy. Tracking measures an annualized rate. Both computations use the same rate observable.

| In $10^{-14}$ per Julian year | EPM2019 | MESSENGER |
| --- | ---: | ---: |
| Flux-proxy coverage | 2003-02-25 to 2017-12-31 | 2008-01-14 to 2015-04-30 |
| SORCE available days / calendar days | 5,125 / 5,424 | 2,382 / 2,664 |
| Photon loss | 6.7588 | 6.7592 |
| Neutrino loss | 0.1681 | 0.1681 |
| Ecliptic wind before angular transfer | 1.9853 | 1.7992 |
| Wind after angular transfer | 1.7429 | 1.5794 |
| Predicted signed rate, both theories | **−8.6698** | **−8.5067** |
| Measured signed rate | **−10.20 ± 0.47** | **−6.130 ± 1.47** |
| Prediction minus observation, both theories | **+1.5302** | **−2.3767** |
| Signed residual / nominal orbital error | +3.28 | −1.62 |
| Range varying scans, irradiance accuracy, neutrino inputs and infall | −9.144 to −7.310 | −8.939 to −7.178 |
| Prediction with Pitjeva et al.'s central wind estimate | −11.727 | −11.727 |

**Orbital model.** EPM2019 uses planetary and spacecraft observations from 1913–2017. Its quoted ±1.4 is three standard errors. The recent solar flux record is a proxy for the most precise radio era. The exact sensitivity of the orbital fit to each epoch is unavailable here. The MESSENGER solution uses flyby and orbital radio tracking, with ±1.47 formal error. Changing the third-body ephemeris moved the solution by as much as 3.14. Both campaigns contain MESSENGER observations. The two rows therefore remain separate. The nominal criterion fixes $G$, assumes zero infall, and uses 1.96 orbital standard errors. The EPM discrepancy is live for both theories. The sensitivity range is an explicit choice of nuisance variations and has no confidence-level interpretation. [Pitjeva et al.](https://arxiv.org/abs/2201.09804) · [Genova et al., Table 2](https://www.nature.com/articles/s41467-017-02558-1/tables/2)

**Photons.** The final SORCE/TIM v20 daily archive gives 5,882 valid 1-AU irradiance days. Average the positive final observations equally within each period. The means are 1361.153 and 1361.222 W/m². Convert with $4\pi{\rm AU}^2/c^2$ and $M_\odot=(GM)_\odot/G$. We use nominal $(GM)_\odot=1.3271244\times10^{20}$ m³/s² and the independent Tu et al. torsion-balance $G$ used elsewhere in the project. Its fractional quoted error is $2.7\times10^{-5}$. The mean daily absolute radiometric accuracy corresponds to 0.0026 loss units in each campaign and is treated as shared. Mapping one radiometer's views onto all solid angles assumes representative emission. The time windows, shared absolute calibration, neutrino rates and $G$ preclude independent point-counting across campaigns. [SORCE/TIM archive and instrument notes](https://lasp.colorado.edu/sorce/data/tsi-data/) · [Laboratory gravitational calibration](../../tungsten_phase/README.md)

**Neutrinos.** Sum the measured number flux of each component times its mean emitted neutrino energy. Oscillation-corrected Borexino pp, $^7$Be and pep fluxes, SNO's all-active-flavour $^8$B result and Borexino's final combined CNO flux give **33.85 W/m²**. The pp result is taken from the direct measurement without imposing photon luminosity. The pep result uses the collaboration's high-metallicity CNO assumption. For CNO take the midpoint of the 0.706–1.000 MeV span covering the three component means, and vary their mix over that whole span. The quoted input-error shifts taken together give 29.00–37.91 W/m². This is a sensitivity because the fits and oscillation inputs overlap. The rare hep component is omitted. Even the Borexino 90% upper limit of $2.2\times10^5$ cm⁻² s⁻¹ at a mean 9.628 MeV would add less than 0.004 W/m². Stored fluxes, asymmetric errors and energies are in the data table. [Measured inputs](data/neutrino.csv) · [Borexino pp chain](https://doi.org/10.1038/s41586-018-0624-y) · [SNO](https://doi.org/10.1103/PhysRevC.88.025501) · [Borexino CNO](https://doi.org/10.1103/PhysRevD.108.102005) · [Mean energies](https://arxiv.org/abs/hep-ph/0108148) · [CNO spectra](https://www.sns.ias.edu/~jnb/SNdata/cnospectra.html)

**Solar wind.** We reduced 150,887 valid hourly Ulysses plasma measurements and 186,783 near-Earth OMNI2 hours. Form $r^2v_r(n_pm_{\rm H}+n_\alpha m_{\rm He})$ with $r$ in AU, the measured radial projection, and a common bulk speed for ions. Atomic masses include the accompanying electrons. The flux estimates retain sampled transients. Adding a separate mean coronal-ejection rate would count sampled material twice. The small heavy-ion, heat and kinetic-energy corrections and differential alpha velocity remain approximations. At 800 km/s kinetic energy adds about four parts per million to the rest-mass contribution. Uneven coverage and the angular reconstruction dominate this correction. [Ulysses hourly instrument records and dictionary](https://spdf.gsfc.nasa.gov/pub/data/ulysses/merged/) · [OMNI2 records and dictionary](https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/)

Divide the sphere into ten equal bins in $\sin(\mathrm{latitude})$. For each of three fast south-to-north scans, pair each daily latitude-bin sample with the OMNI observation on the nearest day after projecting Ulysses back to 1 AU with its measured radial speed. At each latitude, divide the valid-hour-weighted Ulysses flux sum by the equivalently weighted OMNI sum on the same available days. Average the ten ratios equally. The three resulting transfers receive equal weight. Each converts the campaign's available equal-day OMNI mean to a global wind estimate. The probes sample different longitudes. Each polar cap inherits its outermost bin mean and the time and latitude of a single scan are correlated. No unmeasured day or missing helium record is assigned a zero flux.

| Fast latitude scan | Latitudes | Paired Ulysses hours | Angular transfer | Transfer without travel time | Global rate from scan alone |
| --- | --- | ---: | ---: | ---: | ---: |
| Sep 1994 to Aug 1995 | −80.2° to +80.2° | 6,500 | 0.710 | 0.707 | 1.989 |
| Nov 2000 to Oct 2001 | −80.2° to +80.2° | 7,206 | 1.105 | 1.109 | 2.174 |
| Feb 2007 to Jan 2008 | −79.7° to +79.7° | 8,262 | 0.818 | 0.833 | 1.502 |

The angular transfers alone move the EPM wind from 1.410 to 2.195 and the MESSENGER wind from 1.277 to 1.989. The campaign OMNI means use 5,093 and 2,550 days, respectively. Pitjeva et al. report **4.8 ± 1.8 at three sigma** from Ulysses. As a check on the period choice, applying our direct equal-area reduction to eight overlapping 11.2-year Ulysses windows beginning in 1990 through 1997 gives **2.25–2.39**. That does not reproduce their higher flux. Their per-bin reductions and exact weights would be needed to locate the difference. Mishra et al. found **2.1** for cycle 23 and about 10% less for cycle 24 from near-Earth plasma. The archive, angular extrapolation and method matter more here than radiometric accuracy. The nuisance range in the results also spans infall from zero to the EPM authors' upper estimate of 1.0. The reweightings use overlapping records throughout. [Pitjeva et al., sections 4.2 and 4.3](https://arxiv.org/abs/2201.09804) · [Mishra et al.](https://doi.org/10.1093/mnras/stz1001)

**What can be inferred.** Let $g=\dot G/G$ and let $\kappa$ multiply the active mass lost per unit photon and neutrino energy, while the wind has unit weight. Each rate fixes one line, $y=g-D^2[\kappa(P+N)+W-I]$. At constant $G$ and zero infall the two inferred $\kappa$ values are 1.221 ± 0.067 and 0.657 ± 0.212 using orbital errors alone. At unit radiation weight the required $g$ values are −1.530 and +2.377 in the table units. These are alternative descriptions of each same residual. The lunar laser analysis of Hofmann and Müller finds $g=7.1\pm7.6$ in these units. Its uncertainty alone corresponds to about 1.1 in $\kappa$ here. A joint lunar and planetary estimate would require their covariance. An active response to escaping energy is a meaningful prediction, but these measurements leave substantial source and orbital model dependence. [Lunar laser result](https://doi.org/10.1088/1361-6382/aa8f7a)

## Rebuild the data

Run from the project root. Both simulation fixtures use the checked-in CSVs offline. The archive manifests give the original URLs and SHA-256 digests. The daily solar archive is dated by its digest because its upstream name contains `latest`. To rebuild from the originals, the commands below require `curl`, `pdftotext` and an environment with NumPy, Astropy and jplephem. The reconstruction here used NumPy 1.26.4, Astropy 7.2.4 and jplephem 2.24. If DE430 already exists under `build/mercury/`, reuse it as the `--spk` argument.

```sh
python3 - <<'PY'
import csv, hashlib, subprocess
from pathlib import Path
src = Path("gravity/spherical_collapse/shell_work/data")
raw = Path("build/shell-work/raw")
for manifest in ("solar_archives.csv", "vlba_archives.csv"):
    with (src / manifest).open() as stream:
        for record in csv.DictReader(stream):
            name = record["file"]
            dst = raw / ("vlba/" if name.endswith(".sum") else "") / name
            dst.parent.mkdir(parents=True, exist_ok=True)
            if not dst.is_file() or hashlib.sha256(dst.read_bytes()).hexdigest() != record["sha256"]:
                subprocess.run(["curl", "-fLsS", "--retry", "3", record["url"], "-o", str(dst)], check=True)
            assert hashlib.sha256(dst.read_bytes()).hexdigest() == record["sha256"], dst
PY
pdftotext -layout build/shell-work/raw/vlba.pdf build/shell-work/raw/vlba.txt
python3 -m gravity.spherical_collapse.shell_work.extract --raw build/shell-work/raw --out build/shell-work/rebuilt
python3 -m gravity.spherical_collapse.shell_work.extract_radio --raw build/shell-work/raw --spk build/shell-work/raw/de430.bsp --out build/shell-work/rebuilt
```

The neutrino CSV contains published scalar measurements and separate nuclear energy inputs transcribed with provenance. The two extractors regenerate the other eight CSVs. The plots and scores use only the reduced records and the local inputs. [Solar archive manifest](data/solar_archives.csv) · [VLBA and ephemeris manifest](data/vlba_archives.csv) · [Paired measurement cases](../../../simulator/README.md)
