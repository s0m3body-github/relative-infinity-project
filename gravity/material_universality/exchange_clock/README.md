# Can the same exchanges make light, a clock and a falling body?

The [finite capacity and Lorentz studies](capacity/README.md) bound every nonnegative schedule of these exchanges, test three spatial orderings and compare alternative gravitational weights against clocks and falling atoms. They also test quantum mirror levels, caesium reversal data and an alternative based on the causal order of events.

Two signals moving in opposite directions at the light speed can carry a material clock. If the exchange that reverses direction has the same response to available contacts as a stationary clock, a slowly varying wave packet accumulates the phase $-mc^2\tau/\hbar$. It then falls along the geometry measured by light and stationary clocks. This derives the proper-time rule on a static radial branch from a specified microscopic update. The finite tick produces a calculable departure from that rule. [Derivation, moving clock and receiver times](derivation.md) · [Earlier weak tensor universality result](../README.md)

The same two-direction motion construction now tests a specific stationary supply and work rule. Its lunar application also requires a theory of how matter holds its size. [Derivation and scope](../../../foundations/local_dynamics/contact_clock/README.md)

The same real, reversible exchanges also admit two unresolved material preparations with identical local transition frequencies and elastic photon recoil. In an exact example they weigh 5% more and 5% less per unit inertia. A complete finite rest spectrum can decide between contact assignments under explicit assumptions. At two known clock rates the sum of its squared gaps determines the fractions of fixed, singly variable and doubly variable bonds. Even agreement of every transition with the first-order redshift can conceal a mixture. The missing physical input is which exchanges carry the rest and binding energy of an ordinary body and how its prepared states move together. [Counterexample with source recoil](derivation.md#can-an-unresolved-material-preparation-alter-the-weight) · [Spectral test and its resolution](derivation.md#which-complete-material-spectra-could-force-one-variable-endpoint)

## What three published experiments measure

The charged-binding study resolves three moving constituents of a molecule, includes their electromagnetic field, and gives a finite test for hidden charge-dependent work. Two independent molecular trap comparisons test the predicted inertia. [Molecular binding and local charge transport](../charged_binding/README.md)

| Published readout | Observation | Hajduch calculation and conventional reference |
| --- | --- | --- |
| Reversed stationary $^{57}$Fe resonance, Pound and Snider | $0.9990\pm0.0076$ statistical, with a separate systematic limit of $\pm0.0100$, in units of $2gh/c^2$ | Both give 1 to the quoted precision. Prediction minus observation is $+0.0010$. |
| Held $^{133}$Cs matter-wave phase, Panda et al. | Attraction towards the inserted tungsten mass of $33.3\pm5.6_\mathrm{stat}\pm2.7_\mathrm{syst}$ nm/s² | Both give $35.2\pm1.0$ nm/s² from the source calibration. Residual $+1.9$ nm/s², or $+0.30$ combined standard errors. |
| Coupled fibre loops, Lechevalier et al. | 16 band positions from two measured spectra at modulator amplitudes $\pi/2$ and $4\pi/5$ | The local two-step update and the published Floquet relation give RMS errors of $0.0406\pi$ and $0.0483\pi$. The modulator-off control gives $0.1623\pi$ and $0.3830\pi$. |

The project also reproduces the classic eclipse light-bending measurements, including the 1919 expeditions and the 20-star Wyoming comparison. Those data fix the light-path benchmark in a spherical field. [Solar eclipse measurements](../../solar_deflection/README.md)

The first two observables compare gravity across clocks and matter. The optical experiment tests physical propagation through repeatedly coupled light paths. The two theories share the predictions in all three measurements. The original signed residuals and the direct theory difference for every point are in the simulator output. [Paired records](data/research.json)

![Measured Cs attraction by path separation and measured optical band positions against the calculated curves](data/comparisons.png)

The three caesium separations reuse the runs in the pooled result. The optical markers are digitized maxima. The curves use the stated modulator settings. [Plot code](figure.py)

### A clock scale independent of the held atoms

Pound and Snider moved a recoil-free 14.4 keV gamma source and absorber between the ends of a tower. A calibrated mechanical Doppler shift restored the resonance. Reversal doubles the effect of gravity and removes common line offsets. They alternated absorber orientation and regulated the temperatures of the source and absorber. For the full 44.96 m *doubled* path the two orientation results were $0.986\pm0.010$ and $1.013\pm0.013$. The reported full- and short-path combinations were $0.9994\pm0.0084$ and $0.986\pm0.018$ for nominal doubled shifts $4.905\times10^{-15}$ and $2.226\times10^{-15}$. Inverse-variance weighting gives $0.997004\pm0.007612$. The final paper added $+0.002$ for nonlinearity. The quoted $0.0076$ is counting error. The authors retained a separate arithmetic sum of systematic limits, dominated by $0.0050$ for temperature distribution. The suite scores the corrected combined value once. [1965 paper, pp. B799–B802](https://doi.org/10.1103/PhysRev.140.B788) · [Public scan](https://modsys.narod.ru/Library/For_Stat/Pound_R_V_2.pdf) · [Height and orientation records](data/pound_snider.csv) · [Table II uncertainties](data/pound_budget.csv)

On the finite clock, encode the measured potential drop $gh/c^2$ as $1-\sqrt{k/K}$ and take the difference of the two received frequency ratios $1/N-N$. The tabulated height and local bulk $g$ set the field scale. The fractional encoding error in the reported gain is below $2\times10^{-14}$. The port population is a numerical representation, with no inferred physical port count.

### A matter phase with a source that can be removed

Panda et al. held two caesium packets with the same internal state and external momentum at a known vertical separation. Fluorescence in two output states gives the phase from a scan of hold time. The sign of the source attraction reverses above and below the tungsten cylinder. Let $M=1,0$ denote mass in/out and $e=+,-$ the two cloud positions. With the paper's sign the useful phase is $[\phi(1,+)-\phi(1,-)-\phi(0,+)+\phi(0,-)]/2$. This cancels uniform Earth gravity. Each arm pair accumulates $m_\mathrm{Cs}a\Delta z\,\tau/\hbar$. The experiment's optimal hold time was 2.3 s. The three archived separations are 4.248, 6.587 and 9.405 µm. [Published experiment](https://doi.org/10.1038/s41586-024-07561-3) · [Open manuscript and methods](https://arxiv.org/abs/2310.01344) · [Authors’ data release](https://doi.org/10.5281/zenodo.10995225)

For each separation the finite model represents $\Delta N=a_\mathrm{source}\Delta z/c^2$ by integer port counts at one endpoint. At a representative 2.3 s hold the simulator advances each arm separately by its caesium rest frequency times its elapsed time and reads their relative complex amplitude. The three predicted switched phases are 0.720, 1.116 and 1.593 milliradians. These are calculated reference phases for the stated hold. The published acceleration is the measured quantity. The conversion uses the CIAAW caesium mass and the 2022 atomic mass constant in SI. The field calibration is independent of the measured atom phase, and the same $1.0$ nm/s² calibration error applies to all separations. The calculated acceleration agrees with its requested input to better than $10^{-10}$ nm/s². The measured response divided by the authors' independently estimated field is 0.946. Its 95% Fieller interval is [0.598, 1.300] treating the field and the pooled statistical-plus-systematic uncertainty as independent Gaussian errors. This interval admits either 5% shift of the model counterexample. [Caesium isotope mass](https://ciaaw.org/caesium.htm) · [Data and calculations](records.py)

The released block CSV contains **553 distinct rows**. The separate released histogram also totals 553. The paper describes 552 blocks. Inverse-variance averaging all released rows gives $33.0962$ nm/s² with internal error 5.4401. Scaling by the square root of the reduced $\chi^2=1.06344$ gives 5.6100, reproducing the printed statistical error. The central value plus the listed $+0.05$ blackbody correction does not recover the final 33.3. We retain both. The first 276 and last 277 rows give $51.03\pm8.37$ and $20.09\pm7.52$ nm/s² with separately scaled errors, a descriptive 2.75-standard-error order contrast. The release gives no run identifiers in this file. The three published separation averages are $24.04\pm9.77,\ 40.54\pm9.11,\ 33.20\pm10.90$ nm/s². The common systematic and field errors apply to the pooled score. [Blocks as deposited](data/panda_blocks.csv) · [Histogram](data/panda_histogram.csv) · [Separation averages](data/panda_separations.csv) · [Systematic budget](data/panda_budget.csv)

**How well can the public source map reproduce the field?** The methods describe a 25.4 mm tall tungsten cylinder, 25.4 mm outer diameter, 10.0 mm bore and a 5.7 mm radial slot. Integrate the vertical force analytically in height, then use 64- and 128-point Gauss quadrature in both radius and angle. We used $G=6.67430\times10^{-11}$ SI and nominal density 19,300 kg/m³. Forty deposited cells nearest a fixed five-by-eight grid give RMS differences of **0.205 nm/s²** for a complete annulus and **5.469 or 5.543 nm/s²** for the two slot orientations in the sampling plane. Changing quadrature order changes the predictions by less than $4\times10^{-6}$ nm/s² on that grid. These are comparisons to a calculated field map. The authors triangulated the two selected cloud positions with three cameras. Numerical coordinates of both selected clouds are missing from the release. The sampled slice, slot orientation and density do not establish which complete three-dimensional model generated the file. The scored $35.2\pm1.0$ therefore uses the authors' apparatus transfer. [Source integral](source_map.py) · [40 original field rows](data/field_sample.csv) · [Results](data/field_comparison.json) · [NIST tungsten density](https://physics.nist.gov/PhysRefData/XrayMassCoef/tab1.html)

### Which material responses do the two gravity experiments distinguish?

A bulk measurement of $G$ or $g$ already involves a test body. A common shift of all weights could be absorbed into that calibration. Write $r_b$ for the response of the bulk gravity reference, $\kappa_\mathrm{Fe}$ for the iron clock response, and $r_\mathrm{Cs}$ for the response of held caesium. The tower reads $\kappa_\mathrm{Fe}/r_b$ and the atom experiment reads $r_\mathrm{Cs}/r_b$ if the reference response transfers between the Earth and tungsten experiments and the source coupling used for the calibrated $G$ transfers to tungsten. Their central ratio gives $r_\mathrm{Cs}/\kappa_\mathrm{Fe}=0.947$. To test a *fixed* microscopic law take iron as the singly variable reference, let each whole Cs carrier have $r$ variable endpoints on its reversing contact, take the long-wavelength regime, and exclude a compensating internal phase. Its weak potential slope is then $r=0,1,2$.

| Variable Cs endpoints | Predicted attraction using the tower (nm/s²) | Prediction minus observed (nm/s²) | Signed combined errors | Closest after the full tower systematic allowance |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.00 | −33.30 | −5.36 | −5.36 |
| 1 | 35.16 | +1.86 | +0.30 | +0.24 |
| 2 | 70.33 | +37.03 | +5.65 | +5.55 |

The prediction is $r(35.2)(0.9990)$. The denominator combines the independent field and counting errors, their product variance and the caesium statistical and systematic errors. The last column moves the iron calibration over its entire quoted systematic interval in the direction most favorable to each law. These pulls use the two existing campaigns together. The measurements constrain the ratio of responses. A common rescaling of the reference clock and material, a source-specific force or a compensating hidden preparation changes the inference. The two partial heights in the tower sampled one iron transition. For the mixed three-site example the first deviation in the *normalized squared gap* at the full tower height would be only about $1.2\times10^{-29}$. [Joint calculation](records.py) · [Why a complete spectrum matters](derivation.md#which-complete-material-spectra-could-force-one-variable-endpoint)

### A laboratory check of the two-direction propagation

Lechevalier et al. measured the optical impulse response of coupled fibre rings and Fourier transformed it in space and time. The two 50/50 exchanges in each period use opposite programmed phase shifts on the short loop. We multiplied their local scattering and streaming amplitudes on both input ports to obtain both columns of the two-step operator. Its trace gives the predicted absolute band frequency. The conventional reference uses the paper's closed form $\cos\theta=(\cos Q-\cos\phi)/2$. Their agreement checks the implementation. The measured spectra probe the physical prediction. [Journal article and figure](https://doi.org/10.1038/s42005-021-00750-w) · [Authors' preprint](https://arxiv.org/abs/2105.02621)

Only the measured upper two panels of the final journal Fig. 3 enter. Read the brightest branch at $Q/\pi=\pm1/8,\pm3/8,\pm5/8,\pm7/8$ relative to the authors’ white dashed first Brillouin zone. At each position take the median green signal over three adjacent pixel columns. The peak center is the midpoint of the connected 90% maximum region. The half-width at half maximum describes the printed peak. There are no independent pixel standard errors. An RMS criterion of $0.08\pi$ corresponds to one Fourier interval for a representative 50-trip, 25-period record. Both nominal panels pass and beat the modulator-off control. Using the full printed axes as an alternate scale gives errors $0.0905\pi$ and $0.0441\pi$, so the first panel misses that criterion. The authors manually centered the frequency and momentum origins across recordings. An absolute scalar phase cannot be inferred. [Original journal artwork](https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs42005-021-00750-w/MediaObjects/42005_2021_750_Fig3_HTML.png) · [Recovered peaks and both calibrations](data/fiber_bands.csv) · [Extraction](fiber_figure.py)

## Reproduce the study

From the project root the mathematical and measurement checks run offline with the standard library.

~~~sh
python3 -S -m gravity.material_universality.exchange_clock.study --out build/elementary-clock/research.json
python3 -S -m unittest simulator.test_elementary_clock
python3 -S -m simulator check --case held-caesium-source-phase --table
python3 -S -m simulator check --case pound-snider-stationary-shift --table
python3 -S -m simulator check --case fiber-exchange-bands --table
~~~

For independent reconstruction of the map and optical peaks, download the original artwork and the deposited field CSV. The authors named the latter “Data Extended Fig 1.csv”. Their open manuscript shows the field map as Extended Data Fig. 2. The block, histogram and separation CSVs bundled above are byte copies of “Data Fig 3a.csv”, “Data Fig 3b.csv” and “Data Fig 3d.csv”. The primary downloads used here can be identified by their SHA-256 digests.

| Source file | SHA-256 |
| --- | --- |
| Data Fig 3a.csv | ff33e8cc3f89ef86611345f65b1bd34280331adfb45bf1f69b1d7a80d032ec9f |
| Data Fig 3b.csv | ae415c34d4aa352736541f63c37e28436974a74e7da1fecf8fc4ca475a99f8d1 |
| Data Fig 3d.csv | 32e7e645dff173253344d95c0ef1d1a56cfcf91339d926d099c0422811190d03 |
| Data Extended Fig 1.csv | a28c10a8e560a3b4f455228c1928e162a5123f1e98d2a557d1d4c87b9b517ba9 |
| Journal Fig. 3 PNG, 1750 × 1543 | a09b4a1c3e5e33d1456749ede91e775ff60b722923f52c654af7eaaec277e804 |

With NumPy, Pillow and Matplotlib installed in the study Python environment, the following commands regenerate the scientific outputs.

~~~sh
mkdir -p build/elementary-clock
curl -fL 'https://zenodo.org/api/records/10995225/files/Data%20Extended%20Fig%201.csv/content' -o 'build/elementary-clock/Data Extended Fig 1.csv'
curl -fL 'https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs42005-021-00750-w/MediaObjects/42005_2021_750_Fig3_HTML.png' -o build/elementary-clock/loop-journal3.png
python3 -m gravity.material_universality.exchange_clock.source_map 'build/elementary-clock/Data Extended Fig 1.csv' --out build/elementary-clock
python3 -m gravity.material_universality.exchange_clock.fiber_figure build/elementary-clock/loop-journal3.png build/elementary-clock/fiber_bands.csv
python3 -m gravity.material_universality.exchange_clock.figure --out build/elementary-clock/comparisons.png
python3 -m unittest gravity.material_universality.exchange_clock.test_map
~~~
