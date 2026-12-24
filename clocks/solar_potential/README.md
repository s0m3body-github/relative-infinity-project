# Does the solar potential change two local ytterbium rates differently?

**Status, 29 November 2026.** The project retired the fixed-strength, unscreened solar electromagnetic coupling to bulk matter after the Be–Al test. This study preserves its original calculations and observations. [Retirement decision and scope](../../discarded/solar_bulk_electromagnetic/README.md)

The [paper](Hajduch_Ytterbium_Solar_Test.pdf) tests the frequency ratio R = ν(E3)/ν(E2) of ytterbium-171 ions at PTB. A positive amplitude means R rises around perihelion. The fixed-phase fit to 69 measurements gives **(−2.74 ± 3.45) × 10⁻¹⁸** in fractional semiamplitude, with nominal 95% interval [−9.50, +4.02] × 10⁻¹⁸. The standard error assumes independent errors of the sizes plotted by PTB. The data are readings recovered from the published vector figure. [Filzinger et al., supplementary Fig. 1 and Eq. 2](https://journals.aps.org/prl/supplemental/10.1103/PhysRevLett.130.253001/supp.pdf)

## Derivation

The two local events start and end an interrogation with a positive E2 reference count. Stable transition locks and phase transfer relate the two measured resonances. The early comparison primarily used two co-located clocks. From September 2020, the experiment alternated the E3 and E2 interrogations on one trapped ion. Both transitions start in the same ground state. Orbital dating associates each local comparison with the Sun’s potential. [Filzinger et al., experimental method](https://arxiv.org/abs/2301.03433)

1. Write G₃ and G₂ for positive, unwrapped eigenphase gaps of the finite matter update. If all matter advances by pⱼ updates per dⱼ opportunities in setting j, the gap rates have the common factor pⱼ/dⱼ. Their ratio equals G₃/G₂. For two settings, (G₃₁G₂₀)/(G₂₁G₃₀) = 1 when gravity enters only through the common count. This proves the zero modulation without knowing either transition frequency. It assumes the local matter update and dimensionless couplings are the same at both settings.
2. Let S scale a spatial cell side and f scale a local energy into reference-event units. In a cubic cell of physical side Sa, the volume divided by the face area squared is 1/(Sa). In weak isotropic Maxwell theory the energy terms quadratic in electric displacement flux and magnetic flux both acquire the normalized weight s = f/S. Elementary charge, the flux convention and Planck’s constant are held fixed. Introduce positive electric and magnetic energy weights e and b normalized to unit vacuum values at infinity. An alternative pair e = sh, b = s/h has exactly the same product for any h > 0.
3. One finite square gives a test of what these rules determine. Unit charges on opposite vertices have two equal-length paths. Routing amounts j and 1−j along the paths costs e[j²+(1−j)²] in the normalized units. The minimum at j = 1/2 costs e/2. The circulation mode of the four oriented edges has curl-curl eigenvalue 4. A reversible midpoint step of size ℓ for its conjugate pair has determinant 1 and half-trace (1−ℓ²eb)/(1+ℓ²eb). The phase of this mode depends only on eb, even at finite step. The electrostatic energy continues to depend on e. In the weak, long-wavelength electromagnetic limit the dimensionless Coulomb energy in photon units scales as e/√(eb) = h. Thus α(u)/α(0) = h(u) when h(0) = 1 with the same physical charge and quantization at both settings. The square checks the identifiability argument and does not calculate a heavy-ion spectrum.
4. Here u = GM☉/(rc²) is positive, with zero at infinity. One explicit **additional postulate** takes h = fS. The project's spherical reference in exterior isotropic coordinates has S = (1+u/2)² and f = (1−u/2)/(1+u/2), giving h = 1−u²/4. Consequently d ln α/du at 1 au is −4.94 × 10⁻⁹. The adopted atomic sensitivity K = d ln R/d ln α = −6.95 makes the ratio rise near perihelion. The reference geometry and K are external to a microscopic derivation. No free modulation coefficient is chosen using these observations. The hypothesis was formulated with the published result already known. [Lange et al., Eq. 2 and annual fit](https://arxiv.org/abs/2010.06620)
5. For an Earth–Sun distance rⱼ, the conditional waveform relative to 1 au is [h(rⱼ)/h(1 au)]ᴷ−1. This instance holds K constant across the tiny change in α. Rational bounds check the linearized value to within 10⁻³⁴ in fractional ratio on all tabulated dates, by raising positive endpoints to the twentieth power and using K = −139/20. This is an arithmetic certificate given the physical assumptions. Uncertainties in K, a microscopic matter model, and inter-campaign correlations have not been assigned numerical error distributions.

The h = fS rule depends on the boundary normalization, the isotropic radius and the choice to couple to the isolated solar monopole. The ephemeris range approximates that isotropic radius to leading weak-field order. A change of radial convention of relative order u changes the quadratic effect only at relative order u **when the same explicit depth formula and physical postulate are retained**. A general use of coordinate ruler factors would require a physical ruler definition. If h depends on the sum of the solar and another potential, the square contains a cross term that changes the annual signal even for a constant background. The calculation holds other interactions fixed and takes velocity effects to be common. An additional response to heliocentric speed squared tracks inverse radius on a Kepler orbit. These choices matter when interpreting the result as a test of a local physical law.

## Measured annual amplitudes and fixed predictions

Weighted least squares fits the absolute ratio offset after division by the published R₀ = 0.932829404530965376. Fractional ordinates and errors are expressed in units of 10⁻¹⁸. A constant intercept absorbs the arbitrary reference offset and any constant calibration error. For the cosine fit, the phase origin is 2018 January 3 at 05:35 UT and the period is 365.259636 days. For the model waveform, the geometric geocentre-to-Sun distances come from JPL Horizons, Earth 399 relative to the Sun 10, DE441, UT epochs, AU. The two 2018 apsides set the reporting amplitude, half their predicted difference in units of R at 1 au. The signed test uses each dated distance separately. No orbital amplitudes were estimated from the ion readings. [Lange et al.](https://doi.org/10.1103/PhysRevLett.126.011102) · [Apside epochs](https://astropixels.com/ephemeris/perap/perap2001.html) · [Horizons API](https://ssd-api.jpl.nasa.gov/doc/horizons.html) · [Solar parameters](https://ssd.jpl.nasa.gov/astro_par.html)

| Fit or law | Fractional semiamplitude, 10⁻¹⁸ | χ² / degrees of freedom |
| --- | ---: | ---: |
| Annual cosine, amplitude estimated | −2.74 ± 3.45 | 74.01 / 67 |
| Ephemeris waveform, amplitude estimated | −2.84 ± 3.48 | 73.97 / 67 |
| Common local rate, zero fixed | 0 | 74.64 / 68 |
| Solar h = fS, amplitude fixed | +5.66 | 79.95 / 68 |

Under the stated weights the fixed common and clock–ruler predictions are respectively 0.82 and 2.44 standard errors from the free ephemeris fit. Both fixed fits estimate only the intercept. Allowing a drift gives a cosine amplitude −2.94 ± 3.46. Restricting to the single-ion campaign gives −1.71 ± 3.58. Omitting 2022 gives −6.32 ± 7.83. The evidence against the added rule is modest and depends on the full record. Ordinary local position invariance and a universal computational count predict the same ratio.

As a sign-independent check on scale, the uncertainty on PTB’s published potential coupling, 3.0 × 10⁻⁹, times |K| and the annual potential semiamplitude 1.65 × 10⁻¹⁰ gives 3.44 × 10⁻¹⁸. Filzinger et al. quote a sensitivity of 6.95 in their oscillation search. Lange et al. explicitly give the signed E3-minus-E2 derivative as −6.95. We use that derivative and read the sign of the annual ratio directly from the plotted measurements, defining positive solar depth u explicitly. In that convention the cosine fit gives d ln α/du = (+2.39 ± 3.01) × 10⁻⁹ if only α varies. The earlier PTB data are part of the combined sample. An independent dysprosium experiment has uncertainty 5.2 × 10⁻⁷ in this type of coupling, about 105 times the magnitude predicted by h = fS at Earth. [PTB supplement](https://journals.aps.org/prl/supplemental/10.1103/PhysRevLett.130.253001/supp.pdf) · [Leefer et al., dysprosium](https://arxiv.org/abs/1304.6940)

## Data dictionary and reproduction

| File | Contents |
| --- | --- |
| [ptb_ratio.csv](ptb_ratio.csv) | 69 plotted centers at modified Julian dates. The ordinate is (R−0.932829404530965) × 10¹⁸ in absolute ratio units. Statistical and total error bars use the same units. The final column counts the visible total-error caps. |
| [earth_sun.csv](earth_sun.csv) | JPL geometric range in au for each clock date and the two 2018 apside epochs. Ephemeris inputs to the prediction. |
| [fits.csv](fits.csv) | Signed amplitudes, standard errors, nominal two-sided Gaussian 95% intervals, point counts and χ² for each fit. The ephemeris shape has unit half-difference between the two reference apsides. |
| [models.csv](models.csv) | Fixed predictions with their own fitted intercept. Δχ² is measured from the free ephemeris fit on the same dates. |
| [waveform.csv](waveform.csv) | Fixed-phase cosine phase in turns, observations centered on the fitted cosine intercept, total errors, predicted change relative to 1 au, and fitted annual cosine relative to its intercept. Fractional values in 10⁻¹⁸. |
| [annual_ratio.svg](annual_ratio.svg) | Folded campaign and omission check. Points and fits use the unbinned observations. Dark binned means on the left serve only as a visual summary. |

From the project root, Python 3.10+ with assertions enabled regenerates the three result tables offline. Typst builds the paper using the supplied figure. The optional drawing script uses Matplotlib and NumPy.

```sh
python3 -m clocks.solar_potential.hajduch_yb_solar --output build/hajduch-yb-results
python3 -m clocks.solar_potential.draw
typst compile --root . clocks/solar_potential/paper.typ clocks/solar_potential/Hajduch_Ytterbium_Solar_Test.pdf
```

For independent extraction, download the authors’ arXiv source, extract the original vector figure, and read its marks with Poppler (tested with pdftocairo 24.02.0). The program checks the source member’s SHA-256, identifies the major ticks and pairs each center with its error bars. For three points only one total-error cap lies in the frame and the center-to-cap distance gives the symmetric error. Table values are rounded to 0.01 in the plotted units. The campaign dates have the resolution of the figure. No raw interrogation records, individual averaging windows or full cross-date covariance enter the fit. The Gaussian intervals condition on the published error bars being independent. [Original arXiv source archive](https://arxiv.org/src/2301.03433v1)

```sh
mkdir -p build
curl -fL https://arxiv.org/src/2301.03433v1 -o build/ptb-yb-source.tar
tar -xOf build/ptb-yb-source.tar supp_figure1.pdf > build/ptb-yb-figure.pdf
python3 -m clocks.solar_potential.extract build/ptb-yb-figure.pdf build/ptb-ratio.csv
cmp clocks/solar_potential/ptb_ratio.csv build/ptb-ratio.csv
python3 -m clocks.solar_potential.ephemeris
```

Source figure SHA-256 is `65a416b335b7886443ccc0bab44b1f0ec8b490fd752d377817f02390cb70e8a5`. The last command refreshes the auxiliary orbit table from JPL. The fitted normal equations use rational arithmetic. The annual cosine is rounded with a per-date absolute error below 10⁻¹⁴ using quadrant reduction and alternating bounds. Coefficient standard errors use integer square-root enclosures. Display precision in the CSV files documents arithmetic reproducibility.

An independently proposed replacement would need to derive the change in the ratio of electrostatic energy for a fixed charge to a photon energy on the same local cell, at two external field settings, with a physically defined boundary and the same normalization. The same interaction would need to specify the energy required to transport the complete atom. The current work derives the relation between gap changes and state-dependent weight. [Follow-up on rubidium](../../gravity/clock_state_weight/README.md)

The Seattle Be–Al torsion balance provides an independent test of whether this solar law changes electromagnetic binding throughout ordinary matter. The resulting 29.85 fm/s² differential acceleration exceeds the measured allowance. This restricts the interpretation of a solar clock signal and leaves a universal change of local process counts compatible with both experiments. [Finite work derivation and measured solar free fall](../../gravity/solar_free_fall/README.md)
