# Signal spacing in the DES Type Ia supernova light curves

[Research report (PDF)](Hajduch_Supernova_Signal_Spacing.pdf) · [Study and data (ZIP)](Hajduch_Supernova_Signal_Spacing_Study.zip) · [Figure](results/duration.png) · [Numerical results](results/summary.json)

**Result.** A finite, phase-preserving rule for light crossing a homogeneous expanding region predicts that the observed duration of a transient stretches by the measured spectral factor 1+z. This gives exponent b = 1. White et al.’s archived widths reproduce their published result. A separate measurement directly on observer-date flux records finds clear broadening and a lower exponent. The difference is sensitive to wavelength matching, sample and normalization. The DES data support common stretching; the comparison does not isolate a 5D cause or independently establish the exponent at the published precision.

## What the finite rule contributes

At emission and reception, count cycles of identical material clocks. A light ray travels a local physical length ℓ per cycle; for a comoving coordinate step the corresponding rate is q = ℓ/a, using the existing homogeneous model's scale a. Two signals traversing the same path give an exact finite identity. The receiver interval divided by the emitter interval is the mean q over the emitter window divided by the mean q over the receiver window. If the endpoint rates are stable and wave crests and light-curve features follow the same path, the frequency and duration records give the same stretch. The physical assumptions include achromatic propagation, conserved phase, negligible relative change in the endpoint rates over the transient, comparable intrinsic spectra, and no time-variable blending. Homogeneity is an idealization. A supernova population adds an inference about intrinsic widths. This derivation predicts duration **conditional on measured redshift** and leaves the production of redshift by independently evolving 5D fields open. [Finite derivation and bounds](transport.md) · [Pre-fit protocol](protocol.md) · [Existing model](../../foundations/five_dimensional_model/five_dimensional_process_model.md#a-mathematical-example)

## Measurements and results

| Analysis on DES observations | Events | Stretch exponent b |
| --- | ---: | --- |
| Published averaged widths, normalization fixed to one | 1,504 | 1.003 ± 0.005 statistical ± 0.010 systematic |
| Our reproduction from released per-band widths | 1,504 | 1.00288 ± 0.00483 formal |
| Same combined widths, free normalization | 1,504 | 0.9839 ± 0.0160 formal |
| New observer-frame width fit, emitted central wavelength 400–490 nm | 698 | 0.866 ± 0.038 |
| Same fit, restricted to 420–470 nm | 377 | 0.948 ± 0.048 |
| Same fit, with a host stellar-mass term | 698 | 0.926 ± 0.040 |
| Spectroscopically confirmed Type Ia subset | 90 | 0.878 ± 0.136 |

The direct fit covers z = 0.10643–1.08430. Its main exponent lies 3.54 regression standard errors below one. These errors allow object-to-object variation, but exclude systematic uncertainty in the estimator, selection and source evolution. The narrower wavelength result lies 1.08 standard errors below one. Positive broadening is present across these analyses. These fits reuse supernovae and cannot be combined as independent measurements. [White et al., methods, Appendix A and Appendix C](https://arxiv.org/html/2406.05050v2)

**What already assumes dilation?** The collaboration's precise width measurement uses reference light curves compressed by 1+z, following a free scan of trial exponents. We extracted 4,587 qualifying band widths, reproduced their unweighted average per object and propagated the supplied band errors in quadrature. The one-parameter fit fixes unit normalization at z = 0. Its formal errors assume independent input errors. References share events, and bands on the same event can covary. The separate public reference-scatter scan, allowing the trial exponent to vary, has its combined r/i/z minimum at 0.966 (grid spacing 0.103). Its individual minima are 0.759, 0.966 and 1.069. The grid spacing is a resolution, not a confidence interval. The recovered minimum comes from archived scatter summaries, while the direct width analysis below starts from dated measured flux. [Authors’ data products and software](https://github.com/ryanwhite1/DES-Time-Dilation/tree/8ebec41f9a4c82dbccd0eaea700ac4ba91e5baca)

**Direct observer-date fit.** Use DES objects with core-collapse probability below 0.5, select the filter whose central wavelength divided by 1+z is closest to 445 nm within the stated range, and use one filter per event. Effective filter centres are approximated by 473, 642, 784 and 926 nm. Fit positive independent rise and fall scales, a free peak date, and a positive amplitude to the measured flux. A piecewise Gaussian near peak gives full width at half maximum equal to √(2 ln 2) times the sum of the two scales. The peak date from the catalogue sets only the search origin. Dates remain in observer days throughout. The regression models ln(width in days) as a free intercept plus b ln(1+z) plus a slope on ln(emitted central wavelength / 445 nm). Equal object weights and HC3 standard errors include intrinsic scatter. The fit neither uses luminosity distance nor divides any date interval by 1+z. The released epoch-quality flag and parent classification can still depend on survey template fits.

The initial −35 to +55 observer-day window uses positive flux errors ≤20. A second fit uses −1.9 fitted rise scales to +1.9 fall scales, at least seven measurements, two on each wing, coverage extending to at least 0.85 scales on each side, peak signal-to-noise ≥6, and fractional width error <30%. Peak flux, peak date and scales must be inside the optimizer bounds. Of 1,542 eligible events, 173 fall outside our wavelength interval and eight lack the chosen filter. A further 304 fail the epoch count, 152 fail the fit or reach a boundary, 109 lack wing coverage, 92 fail signal-to-noise, three lack peak coverage and three fail width precision. The 698 retained filters comprise 5 g, 406 r, 266 i and 21 z. A signal-to-noise threshold of 12 gives 0.856 ± 0.050; restricting to z < 0.8 gives 0.881 ± 0.048. The narrower and higher-quality selections are sensitivity checks; no new cut replaces the specified primary fit.

**Why the primary exponent is lower.** In a retrospective diagnostic, 697 retained objects also have an accepted published width in the identical filter. With the same free-intercept, wavelength-adjusted regression the direct widths give 0.859 ± 0.037 and the reference widths give 0.887 ± 0.040. The paired log width ratio has slope −0.028 ± 0.025. Changing the published single-band weighted fit on those same 697 objects from fixed to free normalization moves b from 1.039 ± 0.010 to 0.895 ± 0.043. Thus the difference from the headline fit can largely persist even when using the collaboration’s width estimator on this selection. Identifying a unique physical or survey cause would require a calibrated selection and passband model. Intrinsic duration scaling as (1+z)ᵉ would add e to the propagation exponent; the duration data alone constrain their sum. The host-mass term and spectroscopic subset probe this ambiguity without eliminating it.

**Numerical check.** The finite programme obtains an exact rational stretch of 1+z at each archived decimal redshift. It checks two event arrivals and invariance to splitting an intervening cell for each ratio supplied. The path construction tests algebra only. For b = 1, the fixed-normalization χ² for the archived widths is enclosed between 2166.82078146 and 2166.82079650 using outward integer bounds on the individual contributions. This corresponds to χ² per object of about 1.44 and further illustrates the limits of the nominal diagonal errors. The numerical certificate bounds only evaluation with the archived decimal inputs. [Finite code](finite.py) · [Per-event rational results](results/finite_reference.csv)

## Data and reproduction

The portable inputs are [measured flux, uncertainty and observer MJD](inputs/photometry.csv.gz), [event metadata](inputs/events.csv), [archived per-filter widths](inputs/widths.csv) and [dispersion scan](inputs/dispersion.csv). The results include [our 698 fitted curves](results/observer_widths.csv) and [the authors' widths recombined by event](results/reference_widths.csv). Event identifiers link both branches. Public sources and checksums are in [provenance](sources.md). Dates are observer MJD in days, flux and errors are in DES FLUXCAL units, and redshift, stretch and exponent are dimensionless. Host mass is catalogue log₁₀ stellar mass in solar units. Positive width errors are one-standard-error estimates.

Run from the project root or the extracted archive root, with Python 3.12. The first command needs only the standard library. The numerical analysis takes several seconds. The figure and PDF are included.

```sh
python3 -m cosmology.supernova_dilation.finite --out build/des-check/finite_reference.csv
python3 -m venv build/des-env
build/des-env/bin/pip install -r cosmology/supernova_dilation/requirements.txt
build/des-env/bin/python -m cosmology.supernova_dilation.analyse --out build/des-check
typst compile cosmology/supernova_dilation/paper.typ build/des-report.pdf
```
