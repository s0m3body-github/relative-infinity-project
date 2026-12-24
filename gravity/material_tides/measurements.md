# What the published measurements resolve

## Molten drops

Brosius and colleagues suspended molten tin and indium electrostatically, swept the drive frequency and read the resonances from changes of shape. High-speed edge images resolve the degree of the mode. Their Table 1 gives masses, frequencies and frequency increments for six individual specimens. For each specimen we use only its lowest resonance to set the scale. Both the finite work and Rayleigh's free-drop model predict $f_3=\sqrt{30/8}\,f_2$ and $f_4=3f_2$. The units in the table are Hz. [Experiment](https://doi.org/10.1038/s41526-023-00254-7) · [Published Table 1](https://www.nature.com/articles/s41526-023-00254-7/tables/1) · [Extracted values including masses](data/drop_modes.csv)

| Sample | Calibration $f_2$ | Observed $f_3$ | Predicted $f_3$ | Observed $f_4$ | Predicted $f_4$ | Both at printed steps |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Tin 1 | 85 ± 2 | 172 ± 2 | 164.60 | 270 ± 2 | 255 | No |
| Indium 2 | 104 ± 2 | 195 ± 2 | 201.40 | 305 ± 1 | 312 | No |
| Tin 3 | 91 ± 1 | 174 ± 1 | 176.22 | 273 ± 1 | 273 | No |
| Tin 4 | 78 ± 2 | 149 ± 2 | 151.05 | 234 ± 1 | 234 | Yes |
| Tin 5 | 80 ± 2 | 156 ± 2 | 154.92 | 245 ± 0.5 | 240 | Yes |
| Tin 6 | 84 ± 2 | 158 ± 2 | 162.67 | 245 ± 1 | 252 | Yes |

The reported ± values are the scan increments used to locate the peaks. For each specimen test whether all three intervals for $f_l^2/[l(l-1)(l+2)]$ share one point. This allows its calibration to move only once. The authors identify the electric field, terrestrial gravity and driven deformation amplitude as leading influences on accuracy. They discuss operating shifts of order 1% and as large as 5%. Adding those allowances linearly to each frequency interval gives 5/6 and 6/6 agreements, respectively. These are sensitivity scenarios. The images were screened for rotation, the pyrometer followed relative temperature, and mass loss was below 1%. A single common tin surface tension inferred from the five lowest peaks would need to be both at least 0.48095 and at most 0.44853 N/m at the printed steps and tabulated masses. Absolute specimen temperature and levitation response limit that comparison. [Experiment and accuracy discussion](https://www.nature.com/articles/s41526-023-00254-7)

For the first drop, every common positive distribution of surface contacts within a hemisphere gives $f_4\le3 f_2$ under the stated fluid inertia. Inflating all printed steps by $t$ therefore requires $270-2t\le3(85+2t)$, or **$t\ge15/8$**. Exact interval checks at $15/8$ find a shared calibration for every specimen using the local tension alone. This is the optimum over the family including its local endpoint. The data rule out using a positive contact range to repair the nominal residual under these assumptions. The conclusion survives any redistribution of positive contact weight within the allowed angles. Adding another stress or changing the driven response changes the physics. [Signed residuals and sensitivity](results/comparison.json) · [Exact work inequality](derivation.md#what-the-drop-can-resolve)

## One rigidity for the Moon

A Love number is a ratio to the applied tidal potential. The height number $h_l$ measures surface displacement and the potential number $k_l$ measures the induced exterior gravity. Degree two describes an elongated, approximately ellipsoidal response. Degree three resolves a variation of that response from one side to the other. Park and colleagues inverted the GRAIL spacecraft tracking data for the monthly gravitational tide. Thor and colleagues measured the vertical tide with Lunar Orbiter Laser Altimeter crossovers. The instruments measure different physical records. [GRAIL gravity](https://www.nature.com/articles/s41586-025-08949-5/tables/1) · [LOLA surface tide](https://doi.org/10.1007/s00190-020-01455-8)

Use only the pooled GL1800F degree-two result $0.024223\pm0.000037$ to fix $q=\mu/(\rho gR)=6.41312$ on a homogeneous, incompressible, elastic sphere. The standard comparator uses the closed homogeneous Love formula. The finite work calculation independently recovers both numerical predictions. Adopt the published GRAIL uncertainty scaled to 15 times the formal error. The tabulated pulls combine calibration and observation widths in quadrature. GRAIL degrees share a gravity solution. Even allowing any correlation between its two quoted errors raises the maximum width only to $0.00071605$ for the degree-three residual. [GRAIL inversion and scale factor](https://doi.org/10.1038/s41586-025-08949-5) · [Inputs and earlier controls](data/lunar_controls.csv)

| Reserved quantity | Measured | Finite and classical | Prediction minus measurement | Combined pull |
| --- | ---: | ---: | ---: | ---: |
| LOLA $h_2$ | 0.0387 ± 0.0025 | 0.0403717 ± 0.0000617 from calibration | +0.0016717 | +0.67 |
| GL1800F pooled $k_3$ | 0.0163 ± 0.0007 | 0.0104830 ± 0.0000160 from calibration | −0.0058170 | −8.31 |

The most favorable allowed error correlation still gives a magnitude of 8.12 quoted errors for the second row. An older LOLA reduction gave $h_2=0.0371\pm0.0033$ and uses the same instrument. Earlier primary-mission GRAIL reductions gave $k_3=0.0089\pm0.0021$ and $k_{30}=0.00734\pm0.0015$ with different background gravity solves. The new inversion includes low-altitude extended-mission data. Park and colleagues also report a primary-mission reanalysis at $0.0098\pm0.0021$. The change across reductions is real evidence of the importance of gravity-field and orbit systematics. Combining these estimates as independent measurements would count the original tracking more than once. [Earlier altimetry](https://doi.org/10.1002/2013GL059085) · [GRAIL comparison of reductions](https://doi.org/10.1038/s41586-025-08949-5)

## Three angular responses and seven later arcs

Park et al.'s case 2 allows the four order coefficients to vary. It gives $k_{30}=0.0159\pm0.0011$. Calibrate each candidate only on that order and reserve $m=1,2,3$. The near–far map uses the physically specified lunar principal $+x$ direction. Use the orange spherical background from Fig. 1a, 0.00920994 for each order. The article also cites 0.00945 for a spherical reference in the text of Table 1. Keeping the baseline with its own forward curve avoids mixing the two reference values. The standard layered comparator scales the green minus orange curve in Fig. 1a, corresponding to an imposed 1% near–far variation in mantle shear modulus. Its scale relative to that particular 1% model is 1.503. The four plotted observation bars reproduce the published table to within $10^{-6}$. The near–far amplitude $\lambda=0.00007550$ is in potential-response units. The two amplitudes have different normalizations. [Published order estimates](https://www.nature.com/articles/s41586-025-08949-5/tables/1) · [Layered model and observations](https://www.nature.com/articles/s41586-025-08949-5/figures/1) · [Extracted curves](data/grail_figure1.csv)

| Order | Observed | Near–far work | Published layered shape | Common value |
| --- | ---: | ---: | ---: | ---: |
| $k_{31}$ | 0.0141 ± 0.0015 | 0.016397 | 0.017644 | 0.015900 |
| $k_{32}$ | 0.0173 ± 0.0015 | 0.015941 | 0.016847 | 0.015900 |
| $k_{33}$ | 0.0145 ± 0.0024 | 0.016261 | 0.016336 | 0.015900 |
| Predictive quadratic score, three reserved numbers | | 3.37 | 4.36 | 2.56 |

Each prediction has the form $b_m+a_m(y_0-b_0)$. The same uncertain order-zero observation enters all three. For diagonal observational errors the residual covariance is $\mathrm{diag}(s_m^2)+s_0^2aa^\mathsf T$. The 7.815 threshold is descriptive. The full joint covariance of this refit is absent from the table. Imposing illustrative equal observation correlations of −0.25, 0, +0.50 or +0.75 gives near–far scores 2.71, 3.37, 6.65 and 13.08. Positive correlation can make an apparent disagreement between orders more significant. The spherical and directional templates themselves have a weighted cosine of 0.99952 here. Fitting both a free spherical background and a free directional slope to these four numbers gives slope $-0.000349\pm0.000259$ under the diagonal convention. The positive slope inferred above depends on independently setting the baseline. A common effective $k_3$ forecasts the four order coefficients well. The full geophysical analysis included seismic and crustal information when evaluating which interiors could produce such a value. [Geophysical inversion](https://doi.org/10.1038/s41586-025-08949-5) · [Covariance and baseline sensitivities](results/comparison.json)

The reciprocal directional term also has a degree-two consequence. Calibrating the independently needed spherical degree-two baseline on case 2 $k_{20}=0.024237$ gives $k_{21}=0.024227$ and $k_{22}=0.024226$. The table gives 0.024236 for both, with individual width 0.000037. The unadjusted orange degree-two background in Fig. 1a is 0.023400. The near–far amplitude alone cannot set the mean degree-two response. Reading the differences as independent high-precision measurements would require their joint covariance. [Reciprocal calculation](lunar.py) · [Published figure](https://www.nature.com/articles/s41586-025-08949-5/figures/1)

**A dated test.** Extended Data Fig. 9b gives 13 visible April 2012 arc estimates. The spacecraft experienced reduced shadow-related forces that month. We recovered the points and error bars from the original full-resolution embedded raster using the printed grid and circle centres. Six marks on April 1–14 alone calibrate one near–far amplitude or one common $k_3$. Both then forecast the seven marks on April 16–30. Their common static gravity background is inherited from the published mission inversion. The near–far calculation uses the observation geometry at each date. The six early marks supply the entire dated calibration. It uses the spherical reference curve as a material input. [Original dated measurements](https://www.nature.com/articles/s41586-025-08949-5/figures/13) · [All marks, widths and readout flags](data/grail_april.csv)

| April day | Estimated $k_3$ | Plotted half-width | Near–far forecast | Constant forecast |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 0.01637 | 0.00769 | 0.01707 | 0.01705 |
| 18 | −0.02405 | 0.07181 | 0.01704 | 0.01705 |
| 22 | 0.03418 | 0.01864 | 0.01689 | 0.01705 |
| 24 | 0.01535 | 0.00439 | 0.01664 | 0.01705 |
| 26 | 0.01362 | 0.00218 | 0.01684 | 0.01705 |
| 28 | 0.01477 | 0.00237 | 0.01720 | 0.01705 |
| 30 | 0.01074 | 0.00487 | 0.01709 | 0.01705 |

Use each plotted half-width and a two-pixel readout allowance of 0.000256 in quadrature for this descriptive comparison. The panel omits a probability convention for its bars. The April 12 caps are covered by the marker. Using its radius as an upper width gives 0.00205. On April 18 the lower cap is clipped, so its width comes from the visible upper cap and the displayed negative centre is retained. Using the full shared early-calibration covariance gives scores 4.46 for the directional forecast and 4.54 for the scalar. Their largest individual residuals are 1.28 and 1.36 predictive widths. Omitting April 12 gives scores 4.10 and 4.14. Using just the plotted bars gives 4.48 and 4.57. The largest difference of the nominal central forecasts is 0.00042. These specific dated estimates barely resolve that scale. [Time-split calculation](arc_forecast.py) · [All sensitivity fits](results/comparison.json)

## The spacecraft and clock observables

The GRAIL observable is the change in separation speed of two moving spacecraft. We reconstruct the transfer from a unit mixed tide into the conventional fitted orders using 47,280 paired Ebb and Flow positions at six-minute spacing, 21,600 in the primary window and 25,680 in the extended window. The separations span 31.6–217.5 km. JPL Horizons supplies the reconstructed lunar-centred inertial tracks labelled GRAIL_MERGED_DE421. The Earth's and Sun's forcing and the lunar principal axes use DE440. The mean direction to Earth in these axes is $(0.99287,-0.00499,0.00357)$. The recovered geometry is a control input. The public measured quantities scored above are the published geodetic solutions. [Orbit request URLs and sample hashes](data/orbit_sources.csv) · [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) · [NASA GRAIL science archive](https://pds-geosciences.wustl.edu/missions/grail/default.htm)

For each spacecraft use cubic interpolation of the reconstructed positions and integrate its first variation $\delta\ddot{\mathbf r}=H_{\rm Moon}\delta\mathbf r+\nabla\delta V$. Here $H_{\rm Moon}$ is the central lunar gravity Jacobian and the forcing uses complete degree-two and degree-three harmonic gradients on the moving track. For baseline unit vector $\mathbf e$, the range-rate readout is $\mathbf e\cdot\Delta\delta\mathbf v+\dot{\mathbf e}\cdot\Delta\delta\mathbf r$. The primary RK4 time step is 180 s. In each calendar two-day arc fit both spacecraft's six initial-state components, their radial, transverse and normal accelerations with constant, once- and twice-per-orbit terms, and a range-rate zero. The 43 local nuisance columns have full numerical rank on all 99 arcs. The global fit contains seven native order responses and twelve static harmonic coefficients. Relative mission weights approximate the published 5 s at 30 nm/s and 2 s at 50 nm/s. The two exceptional lower-weight May arcs are approximated by their calendar dates. Park et al. used maneuver-delimited arcs, constrained solar and thermal forces, DSN tracking, the actual high-rate K-band measurements and a degree-1,800 gravity field. Our smaller orbit calculation estimates a transfer for forecasts. It does not independently recover the published lunar Love numbers. [Mission reduction](https://doi.org/10.1038/s41586-025-08949-5) · [Orbit variation equations](ranging.py)

| Transfer for an imposed unit near–far response | $m=0$ | $m=1$ | $m=2$ | $m=3$ |
| --- | ---: | ---: | ---: | ---: |
| Range rate, two days, orbital states and periodic forces | 88.61 | 95.19 | 89.15 | 93.40 |
| Same fitting model, 360 s integration | 88.74 | 95.04 | 89.17 | 93.37 |
| Range rate, three days | 89.80 | 94.53 | 89.95 | 92.76 |
| Range rate, only initial states and local zero | 88.25 | 100.93 | 89.67 | 92.85 |
| Instantaneous line-of-sight acceleration | 88.31 | 94.81 | 89.39 | 92.84 |
| Time-dependent tide potential only | 88.51 | 97.44 | 88.97 | 92.09 |

The independent circular-orbit tangent solution improves by a factor of 16 on halving its integration step. Orienting the assumed material axis along lunar $y$ or $z$ instead of $x$ in the acceleration calculation gives angular scores of 56 and 79. For the dated test we first determine static background absorption and a common degree-two coefficient from the full simulated geometry without using measured degree-three values. For each marked date we hold that background and fit the native $k_3$ template to the mixed template within its arc. The figure supplies calendar marks. Taking them as two-day centres, starts, ends, or using three-day centres gives late-arc scores of 4.46, 4.57, 4.59 and 4.54. The nominal calibrated directional model leaves a model-to-model RMS range-rate difference of 0.067 nm/s after fitting all orders or 0.072 nm/s with common native values. These are synthetic differences. Detectability in the mission requires the full correlated tracking noise and orbit model. [Range fits](data/range_geometry.json) · [Earth-only and joint forcing controls](data/geometry.json)

A second readout uses two hypothetical held clocks, opposite each other on lunar $x$ at $R+50$ km. Use TDB epochs, remove the known direct tide, kinematic corrections and a static frequency offset in each mission window. Even induced angular degrees cancel between opposite points. After order-zero calibration the near–far and constant hypotheses differ in their 197 daily mean fractional rates by $3.00\times10^{-22}$ RMS. Their largest signed daily difference is $+5.15\times10^{-22}$ on 7 September 2012, equivalent to **+44.5 attoseconds in that day**. This is a conditional prediction for an explicitly specified pair of clocks, subject to the same input tidal histories. The spacecraft flew a ranging experiment. [Daily clock forcing](data/clock_days.csv) · [Clock observable and exterior bound](derivation.md#what-a-clock-can-read-outside)

## What the inferred shear contrast means

For a uniform elastic interior, the reciprocal work calculation fixes a signed radial weight. To use it consistently, set the degree-three spherical baseline to that same interior's $k_3^0=0.0104830$. The observed $k_{30}$ then requires $\lambda=0.00006113$. At the degree-two calibrated rigidity, a profile $\delta\mu/\mu=A(r/R)\,\mathbf p\cdot\mathbf n$ predicts $\lambda=-0.00687582A$. Thus $A=-0.889\%\pm0.181$ percentage points. Near and far surfaces have opposite departures from the reference, so their full contrast is twice the stated amplitude. The uncertainty comes only from the quoted order-zero measurement at fixed reference and orbit transfer. The $m=1,2,3$ forecasts become 0.01630, 0.01593 and 0.01619 using this consistent reference. [Exact mechanical weight](derivation.md#deriving-the-material-coefficient-from-shear-work) · [Numerical inputs and outputs](results/comparison.json)

Any small bounded radial profile on this reference has $|\lambda|\le0.0107273\,\sup|c|$. The central observed excess therefore needs at least **0.570%** peak contrast, with a 0.116 percentage-point scale from $k_{30}$ alone. The bound is first order around a homogeneous reference. Keeping the same linear-depth template only within the inner half requires a coefficient of −6.48%, whose maximum inside that support is 3.24%. Confined to the outermost tenth, it requires −8.65% at the surface. These larger examples indicate the extra sensitivity to nonlinear elasticity that follows from localizing the contrast. Many different profiles have the same integrated work.

For a forward numerical example, impose 1% surface softening, linear in radius, without using $k_{30}$ to set it. The four effective orders are 0.01658, 0.01703, 0.01661 and 0.01690. The 1% is an imposed material scenario. Park et al.'s 1% forward curve has its own harmonic normalization, mantle layering, crust and seismic constraints. Their inferred temperature additionally depends on mineral physics. Seismically constrained shear moduli and density profiles determined outside the GRAIL Love-number fit are the next independent input for the weighted material response. [Published reference structure and inversion](https://doi.org/10.1038/s41586-025-08949-5) · [Authors' layered tide solver](https://github.com/mroviranavarro/LOV3D_multi)

## Rebuild the data

Run from the repository root. The stored tables run offline with the standard library. The following commands reproduce the source extractions and both orbit observation operators into a local build directory. Use Python with NumPy and PyMuPDF for the published figures, and NumPy, SciPy and jplephem for the orbits. Matplotlib is optional for the summary figure. The two main tables are read from their HTML cells, the Fig. 1 forward-model bars from vector coordinates and the April arc records from the original embedded raster. The separately cited LOLA and earlier GRAIL control values are transcribed in their input file. [Control values and references](data/lunar_controls.csv)

~~~sh
mkdir -p build/material-tides/raw build/material-tides/extracted
curl -fLsS https://www.nature.com/articles/s41526-023-00254-7/tables/1 -o build/material-tides/raw/drops-table.html
curl -fLsS https://www.nature.com/articles/s41586-025-08949-5/tables/1 -o build/material-tides/raw/park-table.html
curl -fLsS https://www.nature.com/articles/s41586-025-08949-5.pdf -o build/material-tides/raw/park.pdf
python3 -m gravity.material_tides.extract_tables --raw build/material-tides/raw --out build/material-tides/extracted
python3 -m gravity.material_tides.arc_points --pdf build/material-tides/raw/park.pdf --out build/material-tides/extracted
python3 -S -m gravity.material_tides.orbits --out build/material-tides/raw/horizons
curl -fLsS https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp -o build/material-tides/raw/de440s.bsp
curl -fLsS https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/moon_pa_de440_200625.bpc -o build/material-tides/raw/moon_pa_de440_200625.bpc
OPENBLAS_NUM_THREADS=1 python3 -m gravity.material_tides.geometry --raw build/material-tides/raw/horizons --spk build/material-tides/raw/de440s.bsp --pck build/material-tides/raw/moon_pa_de440_200625.bpc --out build/material-tides/extracted
OPENBLAS_NUM_THREADS=1 python3 -m gravity.material_tides.ranging --marks build/material-tides/extracted/grail_april.csv --raw build/material-tides/raw/horizons --spk build/material-tides/raw/de440s.bsp --pck build/material-tides/raw/moon_pa_de440_200625.bpc --out build/material-tides/extracted
python3 -m gravity.material_tides.study --out build/material-tides/reproduction --plot
~~~

The orbit manifest identifies every public request and hashes its data rows, omitting the varying generation timestamp. The geometry file records both kernel hashes. The simulator reads the study's archived CSV and JSON files. [Per-source manifest](data/orbit_sources.csv) · [Reference solutions and signed residuals](results/comparison.json)
