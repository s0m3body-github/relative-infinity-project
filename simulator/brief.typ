#set document(title:"Hajduch and the measured world",author:"Relative Infinity Project",date:datetime(year:2026,month:12,day:3))
#set page(paper:"a4",margin:(x:20mm,top:20mm,bottom:18mm),footer:context text(size:9pt)[Relative Infinity Project #h(1fr) Executable theory · #counter(page).display()])
#set text(font:"Libertinus Serif",size:10.5pt,fill:rgb("#20363a"))
#set par(leading:.5em)
#show heading.where(level:1): it=>block(below:8pt,text(font:"Noto Sans",size:22pt,weight:"bold",it.body))
#show heading.where(level:2): it=>block(above:7pt,below:3pt,text(font:"Noto Sans",size:13pt,weight:"bold",fill:rgb("#206e69"),it.body))
= Hajduch and the measured world
*Research status on 3 December 2026.* The simulator compares two predictions on 132 cases. In both preparation modes the two models pass together in 78 cases and miss together in 46. Six cases have a gap for Hajduch alone and two have a gap for the reference alone. Some cases reuse the same measurements to test different assumptions.

== One clock and one material length
Move five units from a clock supply of 100 into a workload of 100. The clock makes 95 ticks in 105 empty tick intervals. In a stationary network the same local work fixes the mass’s draw and the clock’s rate. A clock beside a single source needs just the empty network’s response to a unit draw. Dividing a uniform supply tube leaves that prediction exactly unchanged.

A trapped wave and a constant tension give one way for a body to maintain its size. At equilibrium a light echo across the body always takes the same number of its own ticks. When the support feels its own gravity, the same stationary work determines its radius and its clock rate. For a closed translating support, relative-velocity exchange gives inertia equal to its total rest energy divided by the squared light speed at first binding order. The echo size rule then cancels the leading difference in lunar fall. The fixed-rod transfer predicts about 13 m of monthly range modulation. A balanced light drive now predicts a finite weak field momentum across a cut and the proper return of one flash. #link("https://arxiv.org/abs/1203.2150")[Lunar ranging experiment.]

#table(columns:(1.65fr,1.3fr,1.4fr),stroke:.5pt+rgb("#bdd0cc"),inset:5pt,
[*Measured record*],[*Transfer prediction*],[*Published result*],
[Solar limb bend],[1.75119 arcseconds],[1.752 with 3.4% uncertainty, 2017 Wyoming eclipse],
[Mercury’s spherical solar advance],[42.9806 arcseconds per century],[42.9799 ± 0.0009, fitted solar contribution],
[Earth minus Moon differential fall],[0 at leading binding order with echo-defined rods],[(−0.8 ± 1.3) × 10⁻¹³],
[Gravity Probe B west–east drift],[−39.220 mas per year],[−37.2 ± 7.2 mas per year],
[LARES-2 plus LAGEOS nodal sum],[2.352716 mas per 14 days],[2.352 ± 0.0019 formal and about 0.0047 systematic],
[Rubidium phase near moved tungsten],[0.546938 rad with approximate selected clouds],[0.547870 ± 0.000063 rad],
)
The eclipse uses two-ended optical service. Mercury also requires coherent, isotropic motion for dilute matter. The lunar prediction uses universal bare composition and an equilibrium response of its material. The tungsten calculation uses independently calibrated gravity and the published approximate apparatus.

== Where the calculation still misses
At 100 eV the hydrogen elastic-to-excitation ratios are 16.92 and 17.46 for the nominal 24-orbital target. At 45° and 60° the measurements are 14.5 ± 0.8 and 14.8 ± 0.8. The same target gives the ordinary 2p lifetime within two quoted errors in all three campaigns. An emitted dipole photon in a selected bin needs only three bytes to predict an ideal analyzer probability to within 0.00340.

Run #raw("python3 -S -m simulator check --case earth-moon-differential-fall --json") for the measured ratio, both signed residuals and the alternative supports and moving exchanges.

For GW170817, two instruments forecast the Hanford phase pattern. With a timed Virgo rotor, the inferred extra lag is 5.4 ± 3.8 µs statistically, plus a shared ±16.8 µs allowance. Reversing two tungsten bars at ETH leaves a 4.38° discrepancy. The independent raw sweep reduction retains 3.78°. #link("https://doi.org/10.3929/ethz-b-000618524")[ETH data.]

In J0651, four early eclipses set the clock. Fixed radiation strength gives a joint squared residual of 28.49 for eleven later journal dates (95% threshold 19.68), and 9.96 for eight subsequent dates (threshold 15.51). #link("https://doi.org/10.1088/2041-8205/757/2/L21")[Published timings.]

The transparency of suspended graphene predicts a conductance of 62.13 μS on separate samples (61 ± 6 μS measured). The calibrated sheets give a later-peaking pulse’s drive-on clock coefficient of −0.173374 in linear gravity. #link("https://doi.org/10.1103/PhysRevLett.101.196405")[Independent optical test.]

#pagebreak()
= Earlier comparisons across quantum physics and gravity
The 29 November 2026 overview compared thirteen cases using the same observations, inputs and scoring rules. The original measurements below remain in the full suite.

#table(columns:(2.4fr,1fr,1fr,1.25fr,1fr),stroke:.5pt+rgb("#bdd0cc"),inset:3.5pt,
[Measurement test],[Hajduch error],[Standard error],[Standard theory],[Verdicts],
[Swap readout · 25 points],[5.63%],[5.63%],[Circuit QED],[Both pass],
[Swap timing · 14 occupations],[2.90%],[2.90%],[Circuit QED],[Both pass],
[Loop direction · 6 contrasts],[19.96%],[19.99%],[Circuit QED],[Direction passes],
[Receiver fringe · 14 points],[1.88%],[1.88%],[Circuit QED],[Both pass],
[Two-photon target · ideal pulses],[19.10%],[19.10%],[Circuit QED],[Both gap],
[Same target · stage-survival trial],[2.93%],[2.93%],[Circuit QED],[Both gap],
[Outgoing drive energy · 96 points],[41.57%],[41.57%],[Circuit QED],[Both gap],
[Reflected power · 639 readouts],[3.50%],[3.50%],[Circuit QED],[Both gap],
[Clock lift · one measurement],[12.24%],[12.24%],[GR],[Both pass],
[Neutron lines · 2012],[0.26%],[0.26%],[QM + gravity],[Both pass],
[Neutron lines · 2018],[0.13%],[0.14%],[QM + gravity],[Both pass],
[Neutron line · 2021],[0.05%],[0.05%],[QM + gravity],[Both gap],
[Tungsten source phase],[0.23%],[0.23%],[Atom optics + gravity],[Both gap],
[Nuclear mass/energy ratio],[0.000014%],[0.000014%],[SR],[Both pass])

Each percentage is the RMS prediction error divided by the RMS of the measurements, multiplied by 100. The finite and standard loop predictions differ by 0.035% on this scale. Both overpredict the four directional contrasts. Each verdict uses its stated comparison criterion. The two-photon rows reuse the same data.

== Where both theories miss
Two-photon overlaps are 66.52% by the Wigner measurement and 62.78% by the characteristic-function measurement. A one-photon calibration gives pulse success probability 0.9191. Both predictions improve, and the characteristic-function discrepancy stays open.

The ideal neutron model predicts 972.328 Hz for the 2021 Ramsey line and the continuum gives 972.340 Hz. The measured center of 972.81 ± 0.12 Hz leaves a discrepancy in both.

For moved tungsten sources both nominal calculations give 0.546630 rad against 0.547870 ± 0.000063 rad measured. The collaboration’s full apparatus model, transferred to the same independent $G$, gives 0.548000 rad (1.58 combined uncertainties).

For the outgoing drive pulse, errors are 0.176, 0.644 and 2.469 photons for all, ground-selected and excited-selected runs. The excited curve misses the one-photon target. In the time traces, detector acceptance improves the selected contrast at all nine held-out angles, with five meeting the target. #link("https://arxiv.org/pdf/2109.09648")[Stevens et al., Fig. 3b.]

== What the clock adds
Raising an aluminium-ion clock by 33 cm increased its frequency by $(4.1 plus.minus 1.6) times 10^(-17)$. A finite stationary shell and the Schwarzschild clock-rate formula predict the same shift for the common spherical Earth approximation. Their predictions lie 0.31 quoted statistical standard errors below the measurement. The agreement tests this weak stationary regime.

== What one exchange law explains
If each of $n$ identical excitations couples equally to one two-level emitter, adding the amplitudes gives a rate $sqrt(n)$ times the single-excitation rate. One measured pulse duration then predicts fourteen others with 0.286 ns RMS error in both models. The published optima have no individual error bars. Assigning the full exchange energy to the local proper interval links inertia and the Newtonian source. The gravitational effect of that interaction energy remains unmeasured.

The complete current table is available with #raw("python3 -m simulator check --table"). Use #raw("--json") for each measured setting and signed residual.

#text(size:9pt)[Measured records from #link("https://web.physics.ucsb.edu/~martinisgroup/papers/Hofheinz2009supp.pdf")[Hofheinz et al. (2009), Fig. S2], #link("https://doi.org/10.1038/s41467-024-50201-7")[Valadares et al. (2024)], #link("https://doi.org/10.1038/nature06124")[Sillanpää et al. (2007)] and #link("https://doi.org/10.1126/science.1192720")[Chou et al. (2010)]. Neutron, nuclear and #link("https://doi.org/10.1038/nature13433")[tungsten] records are in the exchange-and-gravity paper.]
