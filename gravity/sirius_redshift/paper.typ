#set document(title:"Predicting the hydrogen-line separation of Sirius B and Sirius A",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:19mm,top:19mm,bottom:19mm),footer:context text(size:9pt,fill:rgb("#486067"))[Relative Infinity Project #h(1fr) Sirius gravitational redshift · #counter(page).display()])
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#20363b"))
#set par(leading:.62em,spacing:.77em)
#show heading.where(level:1): it => block(below:7pt,text(font:"Noto Sans",size:21pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:8pt,below:3pt,text(font:"Noto Sans",size:13pt,weight:"semibold",fill:rgb("#166264"),it.body))
#show link: set text(fill:rgb("#166264"))
#let sm(body)=text(size:10pt,fill:rgb("#41585e"),body)
#let obs=link("https://arxiv.org/pdf/1809.01240")[Joyce et al., 2018]
#let orbit=link("https://arxiv.org/pdf/1703.10625")[Bond et al., 2017]
#let lick=link("https://articles.adsabs.harvard.edu/pdf/1905PASP...17...66C")[Campbell, 1905]
#let tbl(..args)=table(inset:6pt,stroke:.4pt+rgb("#adc3c3"),..args)

= A gravitational redshift predicted from the Sirius binary
#sm[Hajduch’s finite spherical law and eight Hubble spectra · 29 November 2026]

The same hydrogen transition occurs in the atmospheres of a white dwarf and its brighter companion. Masses measured from their orbit, together with independent stellar radii, predict how far apart their two Hα lines should appear. In this test redshift is an output. The line separation also depends on the stars’ relative motion at the moment Hubble observed them.

*The finite spherical model and general relativity both predict 1.805 ± 0.017 Å.* At Hubble’s preferred detector position the published separation was 1.713 ± 0.006 Å. Our fit to the archived flux spectra gives 1.703 ± 0.029 Å there. Reconstructing the signed orbital correction changes the interpretation of the previously reported isolated-star redshift. #orbit · #obs

#image("results/comparison.png",width:100%)
#sm[Squares show the common physical prediction and its stellar-input uncertainty. Circles show the published line separation and quoted error. Diamonds give the separate fit to the same exposures. E1 and Centre denote two positions along the spectrograph slit.]

== What Hubble recorded
On 12 January 2018 the Space Telescope Imaging Spectrograph took four spectra of each star. Joyce and colleagues measured B’s hydrogen line relative to A’s at each detector position. The observations avoid a need to synchronize distant clocks. A change common to both wavelength zero points largely cancels. Differential slit illumination and intrinsic displacements of the stellar lines enter directly into the measurement. #obs

#pagebreak()
= How the shift acquires its sign

Take recession as positive and measure wavelength *B minus A*. Let $g_A$ and $g_B$ denote the intrinsic surface shifts in velocity units, defined as $c z$. For two stationary spherical exteriors with independently supplied masses and areal radii, the finite shell action yields
$ g_j = c ((1-2 G M_j/(R_j c^2))^(-1/2)-1). $
The binary is wide enough to add the relative orbital velocity to first order. The predicted velocity-equivalent separation is then
$ v_"line" = (g_B-g_A) + (v_B-v_A). $

#tbl(columns:(2.9fr,1fr),[*Input or derived contribution*],[*km/s*],
  [Sirius B surface shift],[+80.005],
  [Sirius A surface shift, subtracted],[−0.766],
  [Relative orbital motion, B minus A],[+3.182],
  [*Predicted line displacement*],[*82.421*])
We used the tabulated angular orbits, period and common parallax to reconstruct masses of 1.01777 and 2.06325 solar masses for B and A. The adopted radii are 0.008098 and 1.7144 solar radii. The finite code encloses the squared-clock prediction’s positive wavelength factor by integer square roots. The earlier common clock-and-ruler prescription differs for B by only 0.00000019 m/s. Both variants are observationally indistinguishable here. #orbit

== An independent check of the orbit direction
A visual orbit alone permits a reflection along the line of sight. On six historical multi-plate Lick measurements of A, the selected orientation gives 0.72 km/s RMS after removing a shared velocity offset. The reflected orbit gives 2.78 km/s. This fixes the relevant sign independently of Hubble’s spectra. #lick

The 2018 paper itself quotes −5.596 km/s for B and −8.794 km/s for A. Their difference in the order of the measured wavelengths is *+3.198 km/s*. To infer the gravitational shift of B, subtract that relative velocity from the observed displacement and add back the gravitational shift of A. The authors’ quoted numbers then give $78.21-3.198+0.759 = 75.77$ km/s. Their published 80.65 km/s uses the opposite net correction. Using our orbit and their wavelength table gives *75.81 km/s*. This audit changes the earlier project comparison with the isolated-star prediction. #obs

#pagebreak()
= What sets the precision?

We recovered all eight calibrated flux spectra and their spacecraft support files. Reconstructing the telescope’s line-of-sight motion over the actual shutter openings reproduces the published corrections within 0.012 km/s. The heliocentric correction was already present. The recorded dither geometry reproduces the along-slit velocity offsets within 0.005 km/s. Dither contributions cancel in each star’s average at a fixed position. #link("https://stistools.readthedocs.io/en/latest/doppinfo.html")[STScI Doppler calculation] · #obs

#tbl(columns:(1.25fr,1fr,1fr,1fr),[*Position*],[*Published, Å*],[*Refit, Å*],[*Residual¹*],
  [E1],[1.713],[1.703],[−4.19 km/s],
  [Centre],[1.746],[1.766],[−2.68 km/s])
#sm[¹ Published displacement minus prediction. The visits to both positions share stellar inputs, instrumentation and observing conditions.]

Each refit uses an absorption Lorentzian on four nested windows spanning 7 to 19 Å. The local flux minimum sets the initial centre independently of the published wavelengths. Pipeline pixel errors propagated through these overlapping fits give 0.029 Å at E1 and 0.041 Å at the centre. Allowing a sloping continuum yields 1.704 Å and 1.865 Å respectively. The centre measurement has just one B exposure, and both of its A spectra show saturation flags across the line core. The centre result is a check on sensitivity to extraction and profile choice.

== What can we infer about the physical law?
The E1 residual is 0.16 detector pixel. Let a coefficient multiply the gravitational shift difference, with one denoting the shared finite and GR prediction. E1 gives *0.947 ± 0.010* if common calibration cancels, both line centres are unbiased and only the stated formal errors are propagated. The same parallax was varied once across both masses, both radii and the orbit. A different published flux radius changes the prediction by 0.68 km/s. The internal radius uncertainty omits some atmospheric systematics. #orbit · #link("https://arxiv.org/abs/1806.00061")[Alternative stellar radius]

Joyce et al. describe absolute calibration scales of 5.1 km/s at E1 and 1.3 km/s at the centre. The residual uncertainty depends on how much of that calibration the two targets share. For illustration, at E1 a correlation of one gives a formal uncertainty of 0.81 km/s, while a correlation of one half gives 5.16 km/s. The correlation is unmeasured. The expected pressure shift of the selected line core is below about 1 km/s. The data establish a displacement on the predicted scale. Its several-percent residual remains unresolved, and these spectra provide no preference between the two gravitational descriptions. #obs

#sm[The companion release includes the measurements, all eight calibrated STIS spectra, spacecraft support files, shutter log, input covariance sensitivities and source code. The observations are from NASA/ESA Hubble program GO 15237, PI S. Joyce, obtained from the Mikulski Archive for Space Telescopes.]
