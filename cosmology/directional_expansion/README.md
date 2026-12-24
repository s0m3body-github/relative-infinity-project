# Directional expansion in the nearest Cosmicflows-4 shell

[Research report (PDF)](Hajduch_Directional_Expansion.pdf) · [Study and data (ZIP)](Hajduch_Directional_Expansion_Study.zip) · [Sky map](results/sky_map.png) · [Numerical results](results/results.json) · [Archived catalogue extract](cf4_vizier.tsv.gz)

At redshifts 0.01–0.03 the public Cosmicflows-4 distances reveal a quadrupole in the galaxy redshift–distance relation. The axis of greatest positive quadrupole is at Galactic longitude 333.8° and latitude +25.7°, close to the published (331°, +27°). The angular pattern changes significantly between the two halves of the shell under the stated error model. A uniformly expanding, isotropic Hajduch example gives zero directional contrast at fixed redshift. The present 5D laws do not independently supply a shear amplitude, incoming velocities, or a sky map for this region of the real universe. [Kalbouneh et al., Figure 2, Tables 1–3 and Appendix A](https://arxiv.org/html/2510.02510v2)

## Measurements and selection

The source is Tully et al.’s Cosmicflows-4 individual-galaxy Table 2, VizieR J/ApJ/944/94. Each row provides a measured redshift expressed as a CMB-frame systemic velocity and a redshift-independent distance estimate with an uncertainty. Use the calibrated, combined distance modulus (magnitudes) and its error. Adopt z = Vcmb / 299792.458 with Vcmb in km/s. The input contains the original server header, column descriptions and complete response for the requested columns over 2900–9100 km/s to cover both selection boundaries. The shell uses the strict cut 0.01 < z < 0.03. Six of the paper’s eight named outliers lie inside it. Their PGC IDs are 5037, 10302, 12384, 31586, 32512 and 43423. The cut gives 11,986 galaxies before removal and 11,980 afterwards, in 8,624 catalogue groups. The publication reports 11,978 in this shell. VizieR lists 55,877 total entries and the EDD updated edition lists 55,874. The cause of the two-row shell difference has not been established. All qualifying VizieR rows are retained. The EDD interactive download requires human verification, and its API requires a key. [Catalogue paper](https://arxiv.org/abs/2209.11238) · [VizieR catalogue](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJ/944/94) · [EDD table and revision](https://edd.ifa.hawaii.edu/catalog/kallcf4)

The compressed input SHA-256 is `c7369014d72ce563f4fd87b9aa87765a2c8f8cb23c315cf86c6c5e25196fd3fa`. A fresh query includes a new timestamp. Compare its data rows when checking another download. [Exact VizieR query](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJ/944/94/table2&-out=PGC,1PGC,Vcmb,DM,e_DM,GLON,GLAT,DMtf,DMfp,DMsnIa&Vcmb=2900..9100&-out.max=unlimited)

## Reconstructed observable

For each galaxy define ν = log₁₀(z) + 5 − μ/5, equal to log₁₀[z/(d_L/Mpc)]. Fit ν on each measured Galactic direction with real spherical harmonics through degree four, including the monopole. The weight is (5/σμ)². Subtract the fitted sky monopole M = −3.60520735 from each ν to obtain η. Form the 48 inverse-variance weighted HEALPix pixel means (NSIDE 2, RING). Pixel errors follow the publication's 1/√Σw convention, conditional on M and independent distance errors. The harmonic fit uses galaxy positions before pixel averaging. The monopole absorbs a common zero-point shift. Differences between distance indicators or across sky regions can survive this subtraction. Catalogue distances share calibration and group motions. CF4 provides no full covariance for these rows. [Analysis and error definitions](https://arxiv.org/html/2510.02510v2)

| Nearest shell | This reconstruction | Published comparison |
| --- | --- | --- |
| Most positive pixel, η in dex | +0.0598 ± 0.0146, centred at (337.5°, 0°) | approximately +0.05 ± 0.01 near the Galactic plane |
| Dipole maximum (Galactic longitude, latitude) | (290.4°, +8.1°) | (292°, +3°) |
| Quadrupole maximum nearest the positive dipole | (333.8°, +25.7°) | (331°, +27°) |
| Quadrupole along the paper's common axis, log₁₀ units | +0.01044 ± 0.00176 formal, ± 0.00324 grouped | +0.0145 ± 0.0017 from the shared-axis analysis |

The first three comparisons follow Figure 2 and Table 2. For the last row we fit Legendre polynomials through degree four directly to galaxies on the fixed published axis (295°, +5°). The authors infer a common axis from multiple shells and their harmonic likelihood. Their Table 3 and our fixed-axis fit share source data and use different constraints. Their difference is neither a statistically independent discrepancy nor an exact amplitude reproduction. In the unrestricted reconstruction, the eigenvalues of the isolated quadrupole of η are −0.01018, −0.00549 and +0.01567 dex. Those values imply a ratio of 1.0613 between the maximum and minimum of the fitted **quadrupole contribution** to z/d_L. The first-order grouped standard error on that ratio is 0.0101. It uses the gradient of the fitted eigenvalue difference evaluated at its two extremal directions and the full five-coefficient group covariance. This local error propagation omits sky selection, systematic flows and possible bias from selecting extrema. The ratio describes an inferred angular component of this sample. [Published axis and Legendre fits](https://arxiv.org/html/2510.02510v2)

## Dependence on distance, sky coverage and errors

The unrestricted test of five zero quadrupole coefficients profiles all other harmonics through degree four. The Wald statistic is 72.43 for five degrees of freedom with catalogue errors alone, and 48.16 with a sandwich covariance allowing shared residuals within each 1PGC group. With four separate radial intercepts the latter statistic is 49.73. The nominal grouped p-value for the main fit is 3.3 × 10⁻⁹. These probabilities condition on the observed catalogue and the stated independent-group model. Coherent flows between groups, selection and correlated calibration lie outside that error budget. They enter any cosmological interpretation.

We split the shell at z = 0.02 and estimated the five unrestricted quadrupole coefficients separately. Using the near-half coefficients to predict the far half gives a joint difference statistic of 59.98 for five degrees of freedom (nominal p = 1.2 × 10⁻¹¹). The difference covariance includes catalogue groups appearing on both sides. This tests the transfer of a constant *observed pattern* across the split. Local velocities, different populations and angular sampling can all change that pattern.

| Sample | Galaxies | Fixed-axis quadrupole in dex, with grouped 1σ error |
| --- | ---: | ---: |
| Whole shell | 11,980 | +0.01044 ± 0.00324 |
| 0.01 < z < 0.02 | 5,486 | +0.01836 ± 0.00424 |
| 0.02 ≤ z < 0.03 | 6,494 | −0.00428 ± 0.00297 |
| Tully–Fisher distance present, FP and SN Ia absent | 7,535 | +0.00746 ± 0.00303 |
| Fundamental Plane distance present, TF and SN Ia absent | 3,929 | +0.02114 ± 0.00705 |

These method splits use the catalogue's combined modulus for the selected galaxies. Other distance indicators can contribute to individual moduli. Omitting one of twelve equal-area Galactic sky regions at a time yields axial quadrupoles from +0.00272 to +0.01511 dex. That span shows how strongly the result depends on sky coverage. The two distance halves are an exploratory split of one campaign. The paper's adjacent shells use different boundaries.

## What the finite model predicts

Take a small material tetrahedron and track the same six edge lengths across two specified configurations. Each configuration requires a prescription for reconstructing local spatial distances, for example short, reciprocal radar paths with a locally defined epoch. In the existing closed, isotropic dust example every comoving length changes by one scalar factor s = a₂/a₁. For two edges e and f the finite identity `L[e,2] L[f,1] = L[e,1] L[f,2]` follows, with f denoting the second edge. It holds for any positive sizes and finite ratios. If emission, propagation, and luminosity are also rotationally symmetric, z/d_L at fixed redshift is direction-independent. Its quadrupole is exactly zero for any values of the two turning radii or the reference-process cadence. The mean expansion or redshift law needs more input than this symmetry result. [Existing finite cosmology and assumptions](../../foundations/five_dimensional_model/five_dimensional_process_model.md#a-mathematical-example)

The same six edge records specify a finite *conditional* alternative. Choose ship 0 as a vertex and label its three outgoing edges by i. At each configuration construct Gᵢⱼ = (L₀ᵢ² + L₀ⱼ² − Lᵢⱼ²)/2, with Lᵢᵢ = 0. This is the Gram matrix of a nondegenerate Euclidean tetrahedron, appropriate in a patch small relative to the curvature radius. For a material displacement with edge coordinates u, its squared stretch is (uᵀG₂u)/(uᵀG₁u). It is computable with finite rational arithmetic for rational squared edge lengths and coordinates. Rotation or a consistent change of basis leaves the ratio invariant. G₂ = s²G₁ gives the exact isotropic result. Unequal stretching produces, to first order, a mean and a quadrupole from the trace and trace-free parts of the symmetric deformation. This is kinematics. Predicting G₂ requires an evolution law and prior matter, motion and boundary data independent of the six final lengths.

The archive supplies incoming light from different emission events, galaxy distance estimates and redshifts from one observing region. It supplies no inter-galaxy radar returns or initial 3D velocity and density field for Hajduch's equations. Uniformity of the ideal ship array therefore predicts a zero fixed-redshift quadrupole in a smooth comoving comparison, while the measured sky also contains flows and differences in populations. At low z a small line-of-sight peculiar velocity v changes log₁₀ z by approximately v/(cz ln 10). It can mimic a directional change in expansion. Perturbed GR also permits this signal. Agreement or disagreement with GR and evidence for an intrinsic preferred direction require a forward model for these contributions. A discriminating next calculation would take an independently constrained matter distribution, derive the finite velocity and photon propagation predictions, and predict η at the catalogue positions before fitting any angular coefficients. The present fitted coefficients are empirical targets for that calculation.

## Reproduce and inspect

Run from the project root. The PDF builds from the released figure. The harmonic fits use floating point. An independent standard-library calculation encloses each galaxy’s input ν using exact decimal catalogue values and rational bounds for ln(z) and ln(10). It applies the published selection again. The finite logarithm uses power-of-two reduction and a bounded geometric series tail with ratio at most 1/9. After adding the exact distance modulus term, it rounds lower bounds down and upper bounds up to integer ticks of 10⁻⁸ dex. The maximum allowed width is two ticks. The enclosure concerns arithmetic on the recorded values. Statistical and astrophysical uncertainties remain in the fit. [Finite input calculation](finite_inputs.py) · [Per-galaxy bounds and PGC IDs](results/finite_inputs.csv)

```sh
python3 -m cosmology.directional_expansion.finite_inputs --out build/cf4-reproduction/finite_inputs.csv
python3 -m venv build/cf4-env
build/cf4-env/bin/pip install -r cosmology/directional_expansion/requirements.txt
build/cf4-env/bin/python -m cosmology.directional_expansion.reconstruct --out build/cf4-reproduction
typst compile cosmology/directional_expansion/paper.typ build/cf4-report.pdf
```

[Reconstruction code](reconstruct.py) · [Raw pixels with counts and uncertainties](results/pixels.csv) · [Full harmonic coefficients](results/harmonics.csv) · [Catalogue-error covariance](results/covariance.csv) · [Group covariance](results/group_covariance.csv) · [Axial and subsample fits](results/axial_controls.csv) · [Omitted-region checks](results/omit_region.csv). The covariance matrices use the CSV coefficient ordering, degree by degree and then m from −ℓ to +ℓ. The paper's real harmonics use cosine for positive m and sine for negative m. The basis here includes the Condon–Shortley phase.
