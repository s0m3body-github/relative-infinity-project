# Starlight at a total solar eclipse

On its smooth spherical branch Hajduch gives a **1.75119 arcsecond outward displacement at the solar limb**, falling to half at two solar radii. General relativity gives the same prediction. The five published limb estimates scored here span four eclipses from 1919 to 2024. The Sobral 4-inch telescope gives the largest discrepancy in error units, with prediction minus observation equal to −0.229″, or −1.29 converted error units. The observing teams measured stars away from the limb and inferred the limb coefficient. [Measurement inputs and sources](data/limb_measurements.csv)

The material-clock model gives an independent way to choose the optical law. Making both ends service a crossing gives the full leading limb angle. Charging only the sending end gives half and misses the 2017 Wyoming result. [Derivation and scope](../../foundations/local_dynamics/contact_clock/derivation.md#what-a-signal-uses)

![Five limb determinations and three alternative reductions alongside the 20 Wyoming star shifts measured by two methods. Solid lines give full bending and dashed lines give half bending.](figures/eclipse_deflection.png)

## What the camera measures

During totality, a terrestrial camera records the background star field near the Sun. A comparison exposure or a star catalogue supplies the directions the stars would occupy in its absence. Although each ray bends toward the Sun, tracing its arrival direction backward puts the apparent star farther from the Sun. Positive displacement here means outward on the sky. A fractional change in camera scale also moves stars radially, with a displacement that *increases* with angular distance. Eclipse astrometry must distinguish the two patterns.

Use the static solar rest frame, isotropic spatial coordinates and a time coordinate normalized to a stationary clock at infinity. Write $m=GM_\odot/c^2$. The clock factor is $A=1-m/r$ to first order and a ruler has factor $B=1+\gamma m/r$. Assuming locally isotropic metric propagation at speed $c$, the coordinate optical index is $B/A=1+(1+\gamma)m/r$ to this order. Along a straight reference ray at impact parameter $b$, integrating the transverse index gradient gives

$$
|\alpha|=(1+\gamma)m\int_{-\infty}^{\infty}\frac{b\,dz}{(b^2+z^2)^{3/2}}
=\frac{2(1+\gamma)m}{b}.
$$

The archived curvature solutions on two meshes give $\gamma=1$ on the smooth spherical branch. The separate GR predictor uses the leading $4m/b$ scattering angle of the Schwarzschild null orbit. Both use the nominal solar mass parameter and radius, $1.3271244\times10^{20}$ m³/s² and 695,700 km. The only eclipse input to the stellar predictions is distance from the Sun's centre in solar radii. A model with fixed spatial rulers and the same clock dilation gives **0.87560″** at the limb. A common conformal scale gives zero. [Field derivation](../orbits/mercury/field.md) · [Solar propagation controls](../budget_exchange/README.md#what-observations-constrain) · [IAU nominal constants](https://arxiv.org/abs/1605.09788) · [Calculation](eclipse.py)

The eclipse reductions use the small-angle, distant-star $L/\rho$ law, where $L$ is the limb coefficient and $\rho$ is the angular distance in solar radii. Terminating the ray integral at Earth gives a factor $(1+\cos\psi)/2$ at fixed physical impact parameter, where $\psi$ is solar elongation. Even at 11 apparent solar radii this changes the leading angle by about 0.0001″. Wavelength-dependent photospheric radius, solar multipoles and higher gravitational orders are outside this comparison. A prediction from a complete, finite, sourced solar mesh still requires a stable matter and light evolution on that mesh. [Scope of the exterior solution](../orbits/mercury/README.md)

## Published limb deflections

| Eclipse and instrument | Published limb estimate | Error scale used for scoring | Hajduch minus observed | GR minus observed |
| --- | ---: | ---: | ---: | ---: |
| 1919 Sobral, 4-inch | 1.98″ ± 0.12″ probable error | 0.178″ | −0.229″ | −0.229″ |
| 1919 Príncipe | 1.61″ ± 0.30″ probable error | 0.445″ | +0.141″ | +0.141″ |
| 1922 Wallal, 15-foot cameras | 1.72″ ± 0.11″ probable error | 0.163″ | +0.031″ | +0.031″ |
| 2017 Casper Mountain | 1.752″ ± 3.4% | 0.0596″ | −0.0008″ | −0.0008″ |
| 2024 El Salto, Station 1 | 1.839″ ± 0.239″ | 0.239″ | −0.088″ | −0.088″ |

The case compares each coefficient with two of its own error units. Historical probable error encloses the middle half of a Gaussian distribution, giving an equivalent standard error of probable error divided by 0.67449. Bruns reports a total fractional uncertainty. El Salto reports a marginal one-sigma error from a joint fit. We retain the original conventions and evaluate each instrument separately. The prediction difference is zero for every row. [1919 report, §§21, 37, 39](https://zenodo.org/records/1432106) · [Wallal, Table IV](https://articles.adsabs.harvard.edu/pdf/1923LicOB..11...41C#page=11) · [Bruns, §§3–4](https://arxiv.org/pdf/1802.00343) · [El Salto, Fig. 15](https://baas.aas.org/pub/2024n9i040/release/1)

**Sobral plate replay.** Table II gives two micrometer coordinates for seven stars on seven eclipse plates and seven July comparison exposures. Two comparison exposures share plate 14₂. The 196 readings use a common intermediary scale plate. For each coordinate and exposure we fit an offset, two linear plate terms and a free deflection amplitude using the geometry in §19. Subtracting the mean July amplitude removes the intermediary. A turn is 6.25″, the template is normalized at 50 arcminutes, and the reported solar semidiameter was 15.8 arcminutes. Following §21, declination receives twice the weight of right ascension. [Plate readings](data/sobral_4inch_plates.csv) · [Stellar geometry](data/sobral_4inch_stars.csv) · [Original table and equations, pp. 303–306](https://w.astro.berkeley.edu/~kalas/labs/documents/dyson1920.pdf#page=14)

| Input to the Sobral fit | From right ascension | From declination | Combined limb |
| --- | ---: | ---: | ---: |
| Printed micrometer readings, Table II | 2.1701″ | 1.9327″ | **2.0118″** |
| Printed normal-equation totals, Tables III–VI, same stellar design | 2.0761″ | 1.9282″ | **1.9775″** |
| Authors' final reduction | 2.06″ | 1.94″ | **1.98″** |

The scan contains discrepancies in the right-ascension sums. For plate I, subtracting the published offset from the seven readings gives 2.168 turns against 2.159 in Table III. For comparison exposure 14₂a the corresponding sum is 1.139 against 1.190 in Table IV. The two combined replays differ by 0.0344″. Both use the decimals as printed. The suite scores the authors' adopted value and reports both replays from the same material. [Printed normal-equation totals](data/sobral_normal_totals.csv)

**Instrument and scale sensitivity.** Loss of focus complicated the 1919 Sobral astrograph. Its fitted scale gave **0.93″**, leaving a **+0.821″** residual for both theories. Using a scale change derived from refraction and aberration gave **1.52″** on the same material. The original paper supplies no final uncertainty covering the focus and scale ambiguity. Harvey's later remeasurement of surviving Sobral plates gave 1.55″ ± 0.34″ for the astrograph and 1.90″ ± 0.11″ for the 4-inch telescope. At Príncipe, cloud limited the main result to two eclipse plates, and a common scale error enters its quoted probable error. [1919 report, §§26, 35–39](https://w.astro.berkeley.edu/~kalas/labs/documents/dyson1920.pdf) · [Harvey, Table III](https://articles.adsabs.harvard.edu/pdf/1979Obs....99..195H#page=4)

At Wallal the observers solved jointly for plate scale and deflection. They also applied a correction estimated from separate check stars, giving **2.05″** on the same eclipse plates. The paper discusses whether the correction transfers from night to eclipse conditions. At El Salto, 123 exposures of 400 ms yielded 171 stars in the published fit. Night fields calibrated the higher distortion terms. The team fitted eclipse-day scale and bending together, obtaining a correlation of −0.783. The JSON report preserves the Sobral and Wallal alternate scale results with signed residuals. [Wallal, pp. 51–54](https://articles.adsabs.harvard.edu/pdf/1923LicOB..11...41C#page=11) · [El Salto plate calibration and Fig. 15](https://baas.aas.org/pub/2024n9i040/release/1)

## The 20 stars measured in Wyoming

Bruns used nighttime distortion calibrations, eclipse-day comparison fields 7.4° on either side of the Sun, and UCAC5 catalogue positions corrected for proper motion and atmospheric refraction. He removed the standard gravitational correction from the catalogue calculation and fitted the eclipse-field pointing and limb amplitude. Tables 5 and 6 give the resulting radial shifts from two centroid programs on the same exposures. We use the **deflection** columns. The adjacent error columns contain fitted residuals. Individual stellar error bars and the full covariance are unavailable in these tables. [Star data](data/bruns_2017_stars.csv) · [Observing protocol and both tables](https://arxiv.org/pdf/1802.00343#page=13)

| Reduction of the same 20 stars | Fixed Hajduch or GR RMS | Half-bending RMS | Best constant shift RMS |
| --- | ---: | ---: | ---: |
| MaxIm DL | 0.0650″ | 0.3179″ | 0.2348″ |
| Astrometrica | 0.0847″ | 0.3195″ | 0.2557″ |

The case requires the fixed prediction to beat both controls in each reduction. The constant control uses the mean shift for that reduction. All 20 stars enter, including the two nearest at 1.513 and 1.603 solar radii. These are descriptive errors on reduced positions whose pointing solution already assumed an inverse-distance pattern. The limb estimate and the two stellar series reuse one campaign. The 2017 coefficient alone gives $\gamma=1.001\pm0.068$ under this optical law. The project's radio comparison already includes the more precise VLBA value $0.9998\pm0.0003$. [Bruns reduction](https://arxiv.org/abs/1802.00343) · [VLBA observations](https://arxiv.org/abs/0904.3992)

## How far does the light path have to extend?

Ten impact parameters on each side of closest approach recover the leading monopole angle to 0.5%, changing none of the 20 Wyoming star predictions by more than 0.00575″. A physical cutoff at a fixed solar-centred radius produces a different pattern, partly degenerate with camera scale. [Finite ray calculation on both centroid reductions](../../foundations/finite_math/two_body_echo/measurements.md#eclipse-starlight)

## Public data and reproduction

The transcribed tables in this directory run offline with Python's standard library. The 1919 report is public on Zenodo. ESO and Heidelberg also publish a full-resolution scan of one Sobral plate copy before digital restoration. A new pixel-level astrometric reduction would require matching comparison images or an independently calibrated plate model. For 2024 the published coefficient and uncertainty are accessible. The team's data page showed a placeholder on 1 December 2026, and the team's discussion records an empty Station 1 share. We could verify the published fit only. [1919 report](https://zenodo.org/records/1432106) · [Full-resolution plate scan](https://www.eso.org/public/images/Sonnenfinsternis-CC/) · [2024 data page](https://moderneddingtonexperiment.org/data/data2024.html) · [Station 1 archive discussion](https://groups.io/g/MEE2027/topic/open_source_data_share/109809612)

Run from the project root. Both JSON reports retain the two signed model residuals and their direct difference for every scored observation.

```sh
python3 -S -m unittest simulator.test_solar_deflection
python3 -S -m simulator check --case solar-eclipse-deflection --json
python3 -S -m simulator check --case solar-eclipse-star-shifts --json
```

The optional figure uses NumPy and Matplotlib. Run `python3 -m gravity.solar_deflection.figure --out build/solar-deflection/eclipse.png` in a plotting environment.
