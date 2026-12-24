# Finite local currents and the electron magnetic moment

The release accompanies [the eight-page paper](Hajduch_Finite_Electron_Current.pdf). It covers both complete field tables used in this study, their published corrections and the uncertainty inputs used for analysis. It also contains every numerical example in the paper. The observational unit is a published field-setting estimate. An individual electron detection, a field estimate, a covariance entry and a simulated charge transfer are different units of analysis.

The [atomic radiation and collapse study](radiation/README.md) varies the electromagnetic phase on each bond to derive the spatial current. Hydrogen emission and electron scattering test different matrix elements of the same atom.

For a common atomic target, the charge density sets its electron-scattering amplitudes and the dipole sets its ordinary $2p$ lifetime. The coincidence data test the phases carried into the emitted photon. The wider 18-orbital and nominal 24-orbital calculations give different verdicts on the same six ratios. [Collision and light study](collision_light/README.md) · [Follow-up handoff](../../repo/continuity/README.md)

## Reproduce the release

Run the commands below from the project root with Python 3 and assertions enabled. For the released ZIP, follow the commands in its bundled README. Python 3 with its standard library suffices for all data calculations. The defaults regenerate the eleven result CSVs. The second form writes a separate copy for comparison.

```sh
python3 -m quantum.electron_current.hajduch_electron_current
python3 -m quantum.electron_current.hajduch_electron_current --output build/hajduch-current-replay
diff -r quantum/electron_current/results build/hajduch-current-replay
```

The vector figures and paper are already included. To rebuild them, use Python with Matplotlib and NumPy for the figures and Typst for the PDF. The existing SVGs suffice for a PDF-only rebuild. To rebuild the optional workbook, use openpyxl.

```sh
python3 -m quantum.electron_current.check_independently
python3 -m quantum.electron_current.draw_figures
typst compile quantum/electron_current/paper.typ quantum/electron_current/Hajduch_Finite_Electron_Current.pdf
python3 -m quantum.electron_current.build_workbook
python3 -m quantum.electron_current.package_release
```

The independent NumPy check builds the Hamiltonian in the full site basis, diagonalizes the flux blocks and solves a separately whitened least-squares problem. The last command uses Typst and qpdf to attach a CSV-only ZIP to the paper and build a separate release ZIP containing the full study.

The data workbook provides a filterable copy of all 17 CSV tables. Exact fractions and long decimal bounds remain text where a spreadsheet’s floating-point conversion would lose digits. The ZIP includes a SHA-256 manifest for its contents. Run `sha256sum -c SHA256SUMS` from the extracted root before regenerating files.

## Experimental inputs

A part per trillion (ppt) is an **absolute** difference of 10⁻¹² in the dimensionless ratio g/2. Magnetic field is in tesla, frequency in GHz unless explicitly marked Hz, and quoted uncertainties are standard uncertainties. A blank uncertainty means the source provides a rounded value without a quoted uncertainty at that location. Values at each field have already been inferred from spectroscopy. Event times and binary transition outcomes are outside this release. Source identifiers, publication links, table and figure locations, and SHA-256 hashes of the two tabulated source PDFs are in [sources.csv](inputs/sources.csv).

| File | Observational content and column definitions |
| --- | --- |
| [fan_fields.csv](inputs/fan_fields.csv) | All 11 fields in thesis Table 4.7. `B_T` and `fc_GHz` label the setting. `raw_ppt` is the pre-cavity-correction offset from 1.00115965218059. `stat_u_ppt` is its statistical uncertainty. `cavity_ppt` is the signed correction and `cavity_u_ppt` its uncertainty. The final eight `u_` fields give the printed cavity contributions in ppt, in source order: mode coupling, frequency, the TM125/TM133 pair, Q factor, TE145 and TE136 axial offsets, modes above 160 GHz and modes below 60 GHz. The reported total cavity uncertainty is used directly in the fit. |
| [fan_cavity_correlations.csv](inputs/fan_cavity_correlations.csv) | The full dimensionless 11 by 11 matrix in thesis Fig. 4.37, in increasing field order along both axes. Table 4.7 labels the third setting 4.078 T and Fig. 4.37 labels it 4.077 T. The reconstruction matches by setting order and uses Table 4.7 for the field coordinate. |
| [fan_common_budget.csv](inputs/fan_common_budget.csv) | Every row of thesis Table 4.8, with mean shift and uncertainty in ppt. The `common` rows contribute a shared variance and shift in our reconstruction. The `aggregate` rows are published summary values and are excluded from the covariance sum to prevent double counting. |
| [hanneke_fields.csv](inputs/hanneke_fields.csv) | All four fields in Hanneke et al., Table V. The coordinate is the reported cyclotron frequency. Offsets use that campaign’s own 1.00115965218073 reference. The table reports the raw offset and statistical uncertainty, signed cavity shift and its uncertainty, correlated and uncorrelated lineshape uncertainties, and the final corrected offset and total uncertainty. |
| [published_values.csv](inputs/published_values.csv) | Two campaign-level electron moment estimates, one published anomaly linewidth, and two independent atom-recoil determinations of inverse alpha. Each row contains the quantity, value, standard uncertainty, unit, source identifier and locator. The linewidth is background for the preceding paper. The published aggregates reuse the corresponding field tables. |
| [sources.csv](inputs/sources.csv) | Six primary sources. Plain URLs, primary-source locators, and file hashes for the two PDFs used to transcribe the field datasets. |

## Field analysis and output columns

For the Fan fields, let y = raw + cavity + common shift, in ppt. The common shift is −0.004 ppt. Let cᵢ and sᵢ be the tabulated cavity and statistical uncertainties, Cᵢⱼ the printed cavity correlation, and S² the sum of squares of the common uncertainties. We use Vᵢⱼ = Cᵢⱼ cᵢ cⱼ + S² + δᵢⱼ sᵢ². Treating the listed shared components as fully common is a reconstruction assumption. Rounding the source correlations can change their eigenvalues; the full covariance including statistical errors has positive pivots in the exact solve. No covariance is inferred between the two campaigns. [Fan thesis, §4.5](https://cfp.physics.northwestern.edu/documents/2022_Fan_Thesis.pdf) · [Hanneke et al., Table V](https://cfp.physics.northwestern.edu/documents/ElectronMagneticMomentMeasurements.pdf)

The generalized least-squares estimate is (XᵀV⁻¹X)⁻¹XᵀV⁻¹y. The constant design uses an intercept only. The quadratic design adds B²−25 T², so its intercept is the offset at 5 T and its slope is in ppt/T². Statistical standard errors use the stated covariance without rescaling by reduced chi-square. The quoted 95% interval is the central slope ±1.96 standard errors under a Gaussian approximation with the reconstructed covariance held fixed. An exploratory fitted trend supplies no independent prediction by Hajduch. The only orbital absolute prediction tested in the paper is already too small.

| Result CSV | Contents |
| --- | --- |
| [fan_covariance.csv](results/fan_covariance.csv) | 11 × 11 full reconstructed covariance in ppt². Both axes use the Table 4.7 labels. |
| [fan_corrected_fields.csv](results/fan_corrected_fields.csv) | Field, corrected offset, outward-rounded endpoints for the marginal standard uncertainty in ppt, and observed-minus-fitted residuals in ppt for both models. |
| [fan_field_fits.csv](results/fan_field_fits.csv) | Constant and quadratic fits, the sensitivity run with independent cavity errors, and all eleven single-setting omissions. Fields give sample count, degrees of freedom, intercept and its standard-error enclosure, slope and its standard-error enclosure, intercept–slope covariance (ppt²/T²), and chi-square. Empty coefficient cells signify an intercept-only design. |
| [hanneke_reconstruction.csv](results/hanneke_reconstruction.csv) | Constant fit to the four corrected Harvard offsets. Uses published squared total uncertainties on the diagonal and the product of the two shared shape uncertainties off diagonal. Intercept and standard error are in ppt relative to the 2008 central value. |
| [leading_qed.csv](results/leading_qed.csv) | One-loop reference α/(2π) for each recoil input within its quoted ±1 standard uncertainty, with outward arithmetic bounds. Last columns subtract the central measured 2023 anomaly. They measure the size of omitted contributions at this order; a precision test needs higher orders. |

## Finite-model records

Only the field tables and the published values above are empirical. All model radii, hopping energies, internal gaps, phases and state counts below are chosen theoretical coordinates. Theoretical entries in the current grid are exact integers or numerator/denominator strings. A pair of columns ending in `lo` and `hi` encloses the computed quantity with outward rounding. Such endpoints express arithmetic precision at fixed inputs. They do not specify a physical measurement uncertainty. The same convention on a fitted standard error encloses the numerical calculation of the standard error.

| Result CSV | Contents |
| --- | --- |
| [bond_events.csv](results/bond_events.csv) | 24 local edge updates. Sites 0–3 are wide and 4–7 compact in corresponding cyclic order. Initially all amplitude is at site 0. Event order, source and destination, rational complex link, gate half-angle tangent, initial destination probability, signed transfer, final destination probability and total norm. Multiply a transfer by the particle charge to obtain charge moved. The gauge-transformed replay uses site phases generated from half-angle tangents (i−3)/7. |
| [square_current_grid.csv](results/square_current_grid.csv) | 114 distinct parameter combinations for square rings. `amplitude_ratio` is the modulus of compact/wide amplitude, `v_over_gap` fixes the zero-field mixing and `p` the compact occupation. Area and hopping ratios are compact/wide. `radius2_over_w` is the squared-radius ratio. Unsigned circulating branch currents `I_W,I_C` use units of abs(q)t_W/ℏ. The moment appears relative to the wide path and relative to μ_B, with the wide equal-mass hopping normalization. The grid includes unequal compact hopping laws. |
| [polygon_refinement.csv](results/polygon_refinement.csv) | 16 doubling steps, starting with N=4. Columns enclose the weak one-winding equal-mass orbital moment in Bohr magnetons and the deficit from one. Each N is the count on one ring. |
| [finite_field_squares.csv](results/finite_field_squares.csv) | 39 signed-sector splitting calculations for Δ=7, v=12, t_W=1, area ratio 1/4. The rational input is the inner link’s half-angle tangent. Columns give the hopping ratio, outer phase bounds in radians, exact weak moment and finite-field secant bounds in wide-path units. |
| [spin_plaquette.csv](results/spin_plaquette.csv) | 13 finite spin-stencil evaluations. The rational half-angle tangent and link components define a flux phase φ. The last columns bound sin(φ)/φ, the local spin response in Bohr units. |
| [quantum_flux_doublet.csv](results/quantum_flux_doublet.csv) | 30 quantum flux doublets, varying the environment flux, applied field and tunnelling gap. Inputs are half-angle tangents and D/E. Outputs are the weak moment in Bohr magnetons, the exact rational splitting in units of E, and independently enclosed eigenvalue differences in the same units. |

The unitary gate and flux links use (1−s² + 2is)/(1+s²). The finite field tables use integer root enclosures and the alternating arctangent remainder from the existing project tools. The arctangent inputs have absolute value at most 1/4, so its tail decreases geometrically. Each fixed grid terminates. The polygon data use half-angle recursion and the proof in the paper also bounds all N. The numerical GLS solve has fixed, finite matrix size. Floats are used for plotting and for the optional workbook’s human-readable numerical cells.
