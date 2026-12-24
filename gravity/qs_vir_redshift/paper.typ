#set document(title:"A differential redshift test in QS Virginis",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:19mm,top:18mm,bottom:19mm),footer:context text(size:9pt,fill:rgb("#486067"))[Relative Infinity Project #h(1fr) QS Virginis · #counter(page).display()])
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#21363c"))
#set par(leading:.62em,spacing:.74em)
#show heading.where(level:1): it => block(below:7pt,text(font:"Noto Sans",size:21pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:7pt,below:2pt,text(font:"Noto Sans",size:13pt,weight:"semibold",fill:rgb("#166264"),it.body))
#show link: set text(fill:rgb("#166264"))
#let sm(body)=text(size:9.7pt,fill:rgb("#44565b"),body)
#let obs=link("https://arxiv.org/pdf/1603.00881")[Parsons et al., 2016]
#let eso=link("https://www.eso.org/rm/api/v1/public/releaseDescriptions/163")[ESO UVES release]
#let mg=link("https://doi.org/10.1088/2041-8205/715/2/l109")[van Spaandonk et al., 2010]
#let tbl(..args)=table(inset:5pt,stroke:.4pt+rgb("#b4c7c9"),..args)

= A differential redshift test in QS Virginis
#sm[Hajduch’s finite spherical gravity and spectra from six nights at the Very Large Telescope · November 2026]

Can a local process-rate law predict a measurable shift before the wavelengths of an eclipsing binary are examined? In QS Virginis, light escapes from a compact white dwarf and from a larger, cooler companion. An Earth-based spectrograph records the two stars together. Their orbital motion changes the observed line positions throughout the 3.6-hour orbit. The difference between the fitted mean positions retains the relative surface redshift.

*Hajduch’s finite spherical rule and GR give 45.65 km/s* with the same stellar inputs and leading binary corrections. The published observational estimate is *47.6 ± 1.2 km/s*. A separate reduction of 841 archived blue- and red-arm spectra reveals why this comparison depends on how the companion’s velocity is measured. Changing its reference line moves the measured difference by 7.7 km/s in 2013 and 9.5 km/s in 2014. #obs

#image("results/comparison.svg",width:100%,alt:"Velocity differences for six choices of tracer and analysis in each year, compared with the common prediction and the published band.")
#sm[Points show independent fits to each year of the archive. Error bars give internal statistical errors conditional on the tracer and profile. The shaded band uses the original observers’ surface reconstruction across both campaigns. The vertical line uses their masses and radii.]

#pagebreak()
= A prediction from the two stellar surfaces

The finite shell solution fixes the squared local process-rate factor to $f^2 = 1 - 2 G M/(R c^2)$ with unit remote normalization. Take emission of successive cycles of a local transition as the physical reference. A distant instrument receives wavelengths scaled by $1/f$. The inferred shift of a stationary spherical source in optical velocity units is $g = c(1/f - 1)$. No synchronized reading is sent from the second star. A local source law and an assumption about signal transport enter the inference.

The white dwarf has measured mass 0.782 ± 0.013 solar masses and radius 0.01068 ± 0.00007 solar radii. Its companion has mass 0.382 ± 0.006 solar masses. The separation is 1.253 ± 0.007 solar radii. Eclipse and orbital modelling supply these inputs. The measured redshift difference plays no part in choosing them here. The spectroscopy used to constrain the orbital motion is shared with the redshift measurement. #obs

#tbl(columns:(3fr,1fr),[*Signed contribution at the red dwarf’s pole*],[*km/s*],
[White dwarf’s own spherical shift],[+46.6021],
[Red dwarf’s own potential],[−0.6659],
[Potential of the companion at the white dwarf],[+0.1940],
[Potential of the white dwarf at the red dwarf],[−0.3813],
[Difference in transverse velocity shifts],[−0.1016],
[*White dwarf minus red dwarf*],[*+45.6473*])

For the synchronized red dwarf the leading local contribution is $(G M_2/r_2 + G M_1/d_1 + Omega^2 s^2/2)/c$, where $d_1$ is distance to the white dwarf and $s$ is distance to the binary rotation axis. In the circular Roche approximation, $Omega^2 = G (M_1+M_2)/a^3$. The potential and motion terms vary over the star. Their sum is constant on a Roche equipotential. Using the published near-side, far-side and polar radii reproduces the same shift within 0.0004 km/s. This checks the use of the fitted geometry. It supplies no independent measurement of the potential at each point.

The isolated shell calculation uses rational inputs and integer square-root bounds. The arithmetic width of the prediction is below $10^(-10)$ km/s. Independent propagation of the published marginal parameter errors gives 0.82 km/s. The published expectation using the authors’ model is 45.8 ± 0.6 km/s. Their full joint covariance is unavailable in this analysis. White-dwarf spin, mass multipoles and higher-order binary corrections are omitted. The Roche and orbital terms are shared physical assumptions in this comparison. #obs

#pagebreak()
= What the archive actually measures

The UVES spectra span two nights in May 2013 and four nights in April–June 2014. Each arm has its own exposure time and recorded topocentric wavelength scale. We compute the barycentric midpoint and apply the ESO velocity correction once. We fit an intercept plus orbital sine and cosine terms to the line profiles, including finite exposure averaging of the orbital velocity. We exclude white-dwarf eclipse and phases near 0.5 where emission fills the Mg line. The primary fit retains 135 Mg and 170 Na spectra in 2013 and 201 Mg and 248 Na spectra in 2014. #eso

#tbl(columns:(2.45fr,1fr,1fr),[*Apparent velocity in km/s*],[*2013*],[*2014*],
[White dwarf, Mg II],[+39.30],[+32.47],
[Red dwarf, Na I doublet],[+1.91],[+1.86],
[Red dwarf, K I],[−5.82],[−7.65],
[*Mg minus Na*],[37.38 ± 1.69],[30.61 ± 1.82],
[*Mg minus K*],[45.11 ± 1.41],[40.12 ± 1.38])

The blue Mg II blend uses the thin-line oscillator-strength-weighted centroid 4481.2063 Å. Switching to equal strengths for its two strong components would lower both differences by 1.29 km/s. The red Na lines use 8183.256 and 8194.824 Å. The K comparison uses 7698.9645 Å. A nightly atmospheric template reduces narrow stationary features in the red spectra. A background oxygen line at 6300.304 Å gives nightly offsets from −0.31 to +0.15 km/s. Point-source illumination and the blue-arm zero point require separate calibration. #mg · #link("https://pml.nist.gov/PhysRefData/Handbook/Tables/findinglist15_a.htm")[NIST sodium] · #link("https://physics.nist.gov/PhysRefData/Handbook/Tables/potassiumtable3.htm")[NIST potassium]

#image("results/phase_residuals.svg",width:86%,alt:"Phase-binned residual velocities for magnesium, sodium and potassium in each year. Magnesium excursions reach roughly thirty kilometres per second.")
#sm[Each point measures the additional velocity displacement maximizing the summed profile score in a phase bin after an annual orbital fit. The weak Mg blend in particular shows phase-dependent departures larger than the quoted uncertainties on the annual means.]

#pagebreak()
= Where the precision is lost

*The choice of red-dwarf tracer matters in both years.* The primary sodium result and the potassium check use the same Mg spectra and fitted Mg orbit. Their difference therefore comes from the red arm. Both red lines weight surface brightness, which varies with spots and irradiation. Terrestrial absorption and blends also affect their profiles. In the original analysis, thousands of red-star lines and a rotating surface map gave a pooled red-star intercept of −4.4 km/s with a range of +0.5 to −0.9. The white-dwarf intercept was +43.2 ± 0.8 km/s. The published differential result lies 1.95 km/s above our calculation. #obs

*The white-dwarf line adds a separate uncertainty.* In our primary fit, the 2014 Mg intercept is 6.82 km/s lower than in 2013. An alternative fit directly to the blue flux, using a Gaussian of free width with a local linear continuum per exposure, gives 40.19 and 40.81 km/s. That alternative also yields orbital amplitudes of 156.7 and 162.2 km/s, substantially above the published 139.0 ± 1.0 km/s. Including a simple emission component from the companion on the unmasked phases changes these intercepts by less than 0.02 km/s. Its width is poorly constrained. Neither extraction establishes a unique absolute reference for the broad line.

*Formal errors describe a conditional measurement.* We group observations of both arms into common 20-minute blocks and propagate the orbital and inter-arm covariance. Using 40-minute blocks gives primary errors of 1.54 and 1.86 km/s. The night-by-night sodium differences range from 36.94 to 38.00 km/s in 2013 and from 24.70 to 38.07 km/s in 2014. A fixed surface pattern or wavelength convention can persist across every block. The observed variation across tracers is larger than these internal errors.

If orbital velocities from these same fits were used to estimate the white dwarf’s mass, they would correlate with the fitted intercepts. Holding inclination and fractional radius fixed, the joint velocity covariance gives uncertainties of 2.04 and 1.66 km/s on the sodium difference minus the leading white-dwarf term. Ignoring their covariance would give 1.77 and 1.90 km/s. These figures demonstrate one shared-input effect. They cannot recover the covariance of the original eclipse solution.

== What QS Virginis establishes
The published surface-corrected measurement supports the scale of the finite spherical prediction, which GR shares. Our independent extraction from the same exposures does not attain a stable absolute measurement at 1–2 km/s. Using any of these residuals to adjust gravity would confound source physics with the method used to locate the lines. Further work on this binary can use the existing standard-star spectra, fit the surface map on one set of red lines, and check its predicted velocities on held-out lines and nights. A five-dimensional interpretation still needs an independently derived local law to make an observationally distinct prediction.

#sm[The companion archive contains extracted flux, uncertainties, source IDs and hashes, measured geometry, code, covariance matrices and numerical tables. Based on ESO programmes 091.D-0296(A) and 093.D-0096(A). #link("https://doi.eso.org/10.18727/archive/50")[ESO data collection] · #link("https://doi.org/10.1093/mnras/stw516")[Primary publication]]
