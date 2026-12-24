# Does a distant supernova’s spectrum age at the predicted rate?

[Research report (PDF)](Hajduch_Spectral_Aging.pdf) · [Study, data and code (ZIP)](Hajduch_Spectral_Aging_Study.zip) · [Figure](results/spectral_aging.png) · [Results](results/summary.json)

As a Type Ia supernova evolves, the absorption features in its spectrum change. Two spectra taken on different nights therefore give two estimates of its stage of evolution. Their difference, divided by the number of days between the observations, measures the apparent aging rate. The clocks that date the observations are local to the receiver. A template calibrated on nearby events supplies the source-age scale.

**Finding.** We recovered 35 dated spectral ages from 13 distant explosions at redshift 0.283–0.621 and calibrated the age scale on 22 nearby events. Both Hajduch’s common-transport prediction and the earlier DES direct-fit exponent fit the distant measurements. Constant apparent aging across redshift fits poorly under the published error model. Our separate reconstruction from measured flux spectra has insufficient precision to distinguish any of the three hypotheses. These analyses reuse explosions and must be interpreted separately. [Blondin et al., observations and method](https://arxiv.org/abs/0804.3595) · [Project DES study](../supernova_dilation/README.md)

## Physical prediction

Follow two changes in the emitting material and the two corresponding receptions. In the homogeneous finite model, each packet traverses the same comoving distance by summing the local distance advances. Subtract the sums for the two packets. The advance accumulated between emissions equals that between receptions. With stable endpoint rates and phase-preserving achromatic transport, the ratio of received to emitted cycle intervals equals the measured optical stretch, 1 + z. An independent zero for each local counter cancels. A population with the same intrinsic aging law then gives an observed rate r(z) = A/(1 + z)ᵇ with b = 1. A describes the scale of the spectral-age estimator, fitted only on nearby objects in the prediction test. The comparison uses measured redshift as input. GR in a homogeneous expanding universe gives the same relation. Deriving redshift from the 5D field dynamics is a separate open problem. [Finite transport identity](../supernova_dilation/transport.md) · [Spectroscopic test in an expanding universe](https://arxiv.org/abs/0804.3595)

## Prediction using the published ages

The [fixed analysis protocol](protocol.md) follows an earlier inspection of the published rate table. The held-out status of the distant sample applies to calibration of A. From Tables 2 and 3 of the arXiv source we extracted the absolute spectral ages, individual errors, observation dates, redshifts and published rates. For each distant event, fit age = intercept + rate × observer date. With weights w = 1/σ² and weighted means t̄ and ȳ, the slope is Σw(t − t̄)(y − ȳ)/Σw(t − t̄)² and its conditional variance is 1/Σw(t − t̄)². The code evaluates these two numbers exactly for the printed decimals. The largest differences from the authors’ rate and standard error are 0.00234 and 0.00260, respectively. All 35 observations enter once. Gaussian inference afterward uses floating point. [Epochs](inputs/epochs.csv) · [Published rates](inputs/rates.csv) · [Recomputed rates and exact fractions](results/epoch_rates.csv) · [Authors’ table source](https://arxiv.org/src/0804.3595v1)

For fixed b, let gᵢ = (1 + zᵢ)⁻ᵇ. On nearby events fit A = Σwᵢgᵢrᵢ/Σwᵢgᵢ² with variance V = 1/Σwᵢgᵢ². On distant events the predictive covariance is Cᵢⱼ = δᵢⱼσᵢ² + Vgᵢgⱼ. The statistic is (r − Ag)ᵀC⁻¹(r − Ag), with 13 degrees of freedom because all calibration occurs on the nearby sample. The probabilities below are upper tails conditional on independent tabulated errors apart from the common fitted scale. The original analysis does not supply the cross-epoch and cross-object covariance of its template ages. [Predictive covariance for b = 1](results/predictive_covariance.csv)

| Assumption | Fixed b | Nearby A ± 1 SE | Distant χ² / 13 | Upper-tail p |
| --- | ---: | ---: | ---: | ---: |
| Common transport, also GR | 1 | 0.9705 ± 0.0199 | 4.54 / 13 | 0.984 |
| Earlier DES direct-fit central value | 0.866 | 0.9687 ± 0.0198 | 3.32 / 13 | 0.997 |
| Constant apparent rate | 0 | 0.9569 ± 0.0196 | 59.90 / 13 | 5.47 × 10⁻⁸ |

**One measured example.** For SN 2001go at z = 0.552, the three published ages are 7.9 ± 2.3, 9.8 ± 1.7 and 31.2 ± 1.6 spectral days, on observer days 0, 5.99 and 37.47. Their fitted slope is 0.651 ± 0.062. Nearby calibration predicts 0.625 for b = 1. The distant event contributes no fitted normalization to that prediction. Its published ages enter this test even though its catalogue record supplies no flux spectrum for the reconstruction below. [Measured epochs](inputs/epochs.csv) · [Original study](https://arxiv.org/abs/0804.3595)

Fitting b and A together across all 35 objects gives b = 0.868, with formal 68% profile interval [0.747, 0.993] and 95% interval [0.632, 1.116]. The fixed unit normalization used in the original paper gives b = 0.968 across all objects and 0.952 using the distant objects alone, reproducing the authors’ rounded values. For b = 1 the nearby fit gives χ² = 21.09 for 21 degrees of freedom. The RMS standardized residual when each nearby object is predicted from the other 21 is 1.007. On the ten distant objects with independent host redshifts χ² = 3.42 for ten degrees of freedom. The other three redshifts come from supernova spectra. The very low distant χ² values call for caution in interpreting exponent differences. The size of the quoted errors and unknown correlations affect those probabilities. [Results](results/summary.json) · [Blondin et al., methods and Table 4](https://arxiv.org/abs/0804.3595)

## Spectral ages estimated without observation dates

We used a second age estimator on measured flux vectors. It receives spectral features, the reference library and its phase labels. Observation dates enter the selection of exposures and the subsequent slope calculation. Redshift sets the emitted wavelength window only. The published study likewise used spectral matching for its distant ages. The library age scale comes from nearby supernovae timed relative to maximum light and incorporates a small redshift correction. A date-blind distant age still relies on that local calibration. [SNID release and documentation](https://people.lam.fr/blondin.stephane/software/snid/) · [Original method](https://arxiv.org/abs/0804.3595)

- **Targets.** Use observed-wavelength spectra from the Open Supernova Catalog with dated exposures. Match distant spectra within one day of a published epoch. For nearby spectra select −10 to +30 observer days around catalogue maximum, one exposure per integer MJD. SN 1999gp has an erroneous catalogue year. Its selection window uses the published B maximum HJD 2451551.1. For competing spectra we prioritize wavelength coverage, time proximity to the selected night and sampling density. The duplicated timestamp for the two SNLS-04D2an spectra prevents assignment to distinct nights. SN 1996bj and SN 2002iz supply one usable exposure apiece. The archive inventory covers all 35 objects. [Coverage](inputs/coverage.csv) · [Jha, Table 3.50](https://supernova.lbl.gov/collab/groupmemos/jha_thesis/jha.pdf) · [Open Supernova Catalog](https://arxiv.org/abs/1605.01054)
- **Templates.** Exclude all 35 target and control objects from the SNID 2.0 template release. Keep normal and 91T-like Type Ia spectra with labeled phases −15 to +50 days. There are 1,679 template epochs from 225 distinct explosions. Sample rest wavelengths 3900–5200 Å every 5 Å, require 85% coverage, suppress the continuum and score the flux shapes by Pearson correlation on at least 75% shared coverage. Each template object supplies its best-matching epoch. The median age of the five best distinct objects estimates the target phase. The quality cut requires best correlation ≥0.45. [Feature extraction](prepare.py) · [Age estimator](analyse.py)
- **Rates.** Of 309 target spectra with adequate wavelength coverage, 308 pass the correlation cut. Requiring two epochs spanning at least ten observer days leaves 282 spectra of 22 nearby objects and 24 spectra of nine distant objects. Fit a slope and a free age origin per explosion with equal epoch weights. In a nearby cross-check, fit the mean age rate on 21 controls and predict the remaining object with a free origin. The pooled RMS age residual across all held-out epochs is 2.52 days. This measures relative evolution over the sampled phases. The original nearby calibration used 145 spectra and a different algorithm. [All flux-based ages](results/blind_ages.csv) · [Object rates](results/blind_rates.csv)
- **Shared uncertainty.** For each b calculate D = mean_far[r(1 + z)ᵇ] − mean_near[r(1 + z)ᵇ]. Equal average intrinsic aging predicts D = 0. In each of 2,000 replicates resample template **objects** once for all spectra, then resample explosions with replacement separately within near and far groups. Recompute all ages and group means with the baseline quality selection fixed. This retains correlations inherited from a common library. The reported intervals are basic bootstrap intervals with seed 708355. They exclude systematic errors common to all template phase labels, selection bias and any explicit per-pixel noise model. The donor matrix describes this estimator only. [Cross-object covariance](results/donor_rate_covariance.csv) · [Inference code](analyse.py)

| Fixed b | Distant minus nearby corrected rate D | Bootstrap SE | 95% interval |
| ---: | ---: | ---: | ---: |
| 1 | +0.126 | 0.193 | [−0.246, +0.499] |
| 0.866 | +0.078 | 0.186 | [−0.278, +0.437] |
| 0 | −0.190 | 0.149 | [−0.476, +0.107] |

For b = 1, the mean corrected rates are 1.098 nearby and 1.225 distant. Resampling the donors alone gives SE 0.080 for their difference. Changing from five template objects to three or nine gives D = +0.154 or +0.076. Omitting one distant event at a time gives D from −0.012 to +0.189. This sample has limited power even for zero dilation. Rates can also depend on intrinsic population, sampled phase, host contamination, spectral noise and which events received repeated spectroscopy. For example, if the intrinsic spectral aging rate scales as (1 + z)ᵉ and propagation stretches intervals as (1 + z)ᵇ, this observable measures the exponent b − e. Measuring intrinsic evolution independently would break that degeneracy. The two analyses share original explosions and some calibration material. Combining their significance values would count evidence twice.

## Data and reproduction

The [source manifest](sources.csv) lists SHA-256 checksums, immutable catalogue revisions, the paper source and the original template download. The object's catalogue filename and bibliography for each selected exposure appear in [spectra.csv](inputs/spectra.csv). The matrix in [target_features.npz](inputs/target_features.npz) follows the same row order. In [templates.npz](inputs/templates.npz) each row has a donor identifier and a labeled age in days. Both archives store the common wavelength array in Å. Missing bins are NaN. Features are dimensionless continuum-suppressed flux shapes. Observer times are MJD or JD minus 2450000 as named. Dates and ages are in days. Rates, exponents and covariance entries in rate units are dimensionless. [ESSENCE spectral data release](https://doi.org/10.3847/0067-0049/224/1/3) · [CfA spectral data release](https://arxiv.org/abs/1203.4832)

This research has made use of the CfA Supernova Archive, which is funded in part by the National Science Foundation through grant AST 0907903. [CfA archive](https://lweb.cfa.harvard.edu/supernova/SNarchive.html)

From the project or extracted study root, the measured tables and flux features below reproduce the analysis offline after installing the dependencies. Python 3.12 and Typst were used.

```sh
python3 -m venv build/spectra-env
build/spectra-env/bin/pip install -r cosmology/spectral_aging/requirements.txt
OPENBLAS_NUM_THREADS=1 build/spectra-env/bin/python -m cosmology.spectral_aging.analyse --out build/spectra-results
typst compile cosmology/spectral_aging/paper.typ build/spectra-report.pdf
```

To reconstruct the input tables and matrices from the 37 original files (about 140 MB), the first command downloads missing sources and verifies existing ones. Compare the regenerated inputs with the packaged inputs.

```sh
python3 -m cosmology.spectral_aging.download build/spectra-raw
build/spectra-env/bin/python -m cosmology.spectral_aging.prepare build/spectra-raw --out build/spectra-inputs
diff -qr cosmology/spectral_aging/inputs build/spectra-inputs
```
