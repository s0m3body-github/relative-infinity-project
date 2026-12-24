# From one electron mass law to a galaxy spectrum, a lensing spectrum and a clock

## The energy and momentum that move

Set $c=\hbar=1$ and write $x=\phi/M_{\rm Pl,red}$. The trial has a canonical kinetic energy, a quadratic potential $m^2x^2/2$ in reduced Planck units, and a rest energy for each electron proportional to $1+dx^2/2$. Today's measured electron mass fixes the proportionality. Varying the same rest energy in the field action and the material action gives both a source for the field and the force on matter. Charged constituents move with the baryons. We treat binding and gas pressure with the ordinary recombination and plasma prescriptions. This trial uses the usual weak cosmological metric for light and gravity. The project's local exchanges have yet to determine its scalar potential or its coupling. [Homogeneous model, initial conditions and normalization](../derivation.md) · [Coupled scalar cosmology](https://arxiv.org/abs/2405.10358)

Use conformal time, the cold-dark-matter synchronous gauge, $v=x'$, $y=\delta x$, $M=h'/2$, and a comoving Fourier wave vector of magnitude $k$. Matter densities below include the factor $8\pi G/3$. Let $C=H_0^2\Omega_{e,\rm bare}d/a^3$, $Q=Cx$, $B=Q/\rho_b$, and $\mathcal H=a'/a$. The homogeneous scalar feels $x''+2\mathcal H x'+a^2(m^2x+3Q)=0$. The baryons obey $\rho_b'+3\mathcal H\rho_b=Qv$. The independent perturbations are the baryon number contrast $\delta_n$, its velocity divergence $\theta_b$, and the scalar displacement and velocity. After restoring the usual photon drag and gas-pressure terms in the baryon equation, the new terms are fixed by

$$
\begin{aligned}
\delta_n'&=-\theta_b-M,\\
\theta_b'&=-\mathcal H\theta_b+B(k^2y-v\theta_b)+\text{gas pressure and photon drag},\\
y''+2\mathcal H y'+[k^2+a^2(m^2+3C)]y&=-vM-3a^2Q\delta_n,\\
\delta\rho_b&=\rho_b\delta_n+Qy .
\end{aligned}
$$

The scalar contributes $\delta\rho_\phi=(vy'/a^2+m^2xy)/3$, $\delta P_\phi=(vy'/a^2-m^2xy)/3$ and momentum divergence $J_\phi=k^2vy/(3a^2)$. Put $J=\rho_b\theta_b+J_\phi$. Direct substitution, in the pressureless material sector, gives

$$
\delta\rho'+3\mathcal H(\delta\rho+\delta P)+J+(\rho+P)M=0,
\qquad J'+4\mathcal HJ-k^2\delta P=0.
$$

In the second identity, differentiating the material mass gives $Qv\theta_b$. The change of velocity cancels that term and adds $Qk^2y$. Differentiating the scalar momentum supplies the opposite spatial force. Omitting the material force leaves a residual $-Q(k^2y-v\theta_b)$. The exact-rational unit test includes a state where both the spatial mass contribution and the force are nonzero. The source work and the two momentum terms matter even for perturbations with small amplitude. [Executable conservation identities](exchange.py) · [Synchronous perturbation conventions](https://arxiv.org/abs/astro-ph/9506072)

We specify a homogeneous, stationary field at $10^7$ K and hold it fixed before that preparation. The scalar initially has zero independent fluctuations. The ordinary species start in the adiabatic growing mode. Metric and baryon perturbations subsequently source the scalar. The patched CLASS code integrates the oscillations through today and includes both changing material inertia and the scalar force in first-order tight photon–baryon coupling. HyRec receives the electron mass at each time. The stress and resulting gravitational potentials determine lensing. We assume flat expansion, a cosmological constant, 3.046 massless effective neutrino species for the forecasts, and common initial electron, ion and gas motion. These inputs matter for transferring primordial power between epochs. [Solver patch](class-coupled.patch) · [Earlier acoustic calibration](../../README.md) · [A published effective-fluid treatment of the freely oscillating limit](https://arxiv.org/abs/2201.10238)

## What the surveys measure

**Calibration.** At each trial period and coupling we determine the initial displacement from the DESI DR2 compressed distance ruler and an external $H_0$. The two central rates are 73.50 and 70.39 km/s/Mpc. The uncertainties are 0.81 and 1.94 respectively. The density and ruler errors have correlation −0.92. The WMAP9 primordial amplitude, tilt and baryon density carry their published-chain covariance within the transferred subset. We also vary optical depth and helium. The WMAP-only fixed-electron reference uses its full retained cosmological covariance. WMAP inferred these quantities within standard cosmology, and the distance summary assumed a flat late expansion. A joint fit to the original primary skies and galaxy observations could change these inputs. At low rates a positive displacement can only shorten the ruler. We set the excess to zero where the observed central ruler at those inputs is already longer than the zero-field value and retain the resulting ruler residual. All six red-giant trials encounter that boundary at the negative one-step $H_0$ displacement. [Correlated calibrations](../../evolve.py) · [Six previous galaxy-ruler fits](../oscillator-results.json)

**DESI.** We use the public DR1 v1.0 pre-reconstruction, rotation-corrected power-only likelihood for the combined northern and southern luminous red galaxy sample at $0.4<z<0.6$. The observable's *value* field already contains the shot-subtracted measured spectrum. We use 30 numbers at $0.045\le k<0.120$ h/Mpc to calibrate galaxy bias, a constant stochastic monopole and independent leading $k^2P$ monopole and quadrupole corrections. The ten reserved numbers cover $0.020\le k<0.045$ h/Mpc and include both angular moments. We use the supplied covariance incorporating the survey's systematic terms. The measured window maps 349 theory wavenumbers in each of $\ell=0,2,4$ into the observed bins. [DESI release and likelihood documentation](https://data.desi.lbl.gov/doc/releases/dr1/vac/full-shape-bao-clustering/) · [Release team's reader](https://github.com/cosmodesi/desi-kp-cosmological-likelihoods/blob/7d51f4f86dc3bee6bf10f1a684913c943a89a844/dr1/read_clustering_statistics.ipynb) · [DESI analysis paper](https://arxiv.org/abs/2411.12021)

At effective redshift 0.510 we use the density-weighted baryon-number and cold-dark-matter transfer as the galaxy tracer, holding those tracer weights fixed across the derivative. The velocity term uses its scale-dependent logarithmic growth from two nearby redshifts. This assumes galaxies follow the cold flow. The power is $(b+f(k)\mu^2)^2P_{\rm cb}(k)$ before the stochastic and smooth corrections. We convert the comoving angular and radial coordinates to the DESI fiducial geometry, integrate 48 angular quadrature points and apply the survey window. The fitted smooth terms partly protect the test from nonlinear galaxy physics. Removing both drives the high-rate calibration χ² from 23.00 to 57.44 for the field trial, with 30 readings and respectively four or two fitted parameters. The evidence supports keeping those terms in this restricted fit. DESI uses a more detailed full-shape model in its cosmological analysis. [Spectrum and window calculation](analyse.py) · [Calibration and forecast](conditioning.py)

Let $T$ denote calibration bins and $S$ the withheld bins. With $K=C_{ST}C_{TT}^{-1}$, the conditional prediction is $t_S+K(y_T-t_T)$. Its measurement covariance includes $C_{SS}-KC_{TS}$ and the nuisance estimate $(J_S-KJ_T)V_b(J_S-KJ_T)^T$ with $V_b=(J_T^TC_{TT}^{-1}J_T)^{-1}$. The Jacobians include the fitted bias as well as the linear nuisance terms. The estimator profiles those linear terms and brackets every positive stationary point of the remaining quartic in bias. At the high-rate central field its fitted bias is 1.684. The reported long-wave scores reuse correlated sky regions for the original distance calibration. We carry the released within-spectrum covariance and apply no combined distance–growth significance. [Instrument and fit protocol](protocol.md)

**ACT.** We use convergence, the focusing of microwave light by intervening matter. CLASS returns $L(L+1)C_L^{\phi\phi}/(2\pi)$, giving $C_L^{\kappa\kappa}=[L(L+1)]^2 C_L^{\phi\phi}/4$. The ACT-only v1.2 baseline window has support from $L=40$ through 763 and ten bands after dropping the first two and last six entries. We use the collaboration's lensing-only covariance marginalized over the primary microwave response. The direct likelihood function uses 796 simulations for its inverse-covariance correction of $784/795$. The collaboration's Cobaya wrapper uses 792, shifting the high-rate field's fixed-input χ² from 61.527 to 61.523. The collaboration's direct likelihood reproduces all ten binned predictions to $4.5\times10^{-16}$ in the displayed power units. [ACT archive](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_lh_info.html) · [Likelihood source](https://github.com/ACTCollaboration/act_dr6_lenslike/blob/5d54308ec60acbf545fd4e46a10091cc6f8a2237/act_dr6_lenslike/act_dr6_lenslike.py) · [Measured power](https://arxiv.org/abs/2304.05202) · [Cosmological interpretation](https://arxiv.org/abs/2304.05203)

Linear evolution gives the scalar's Weyl potential directly. For the primary score we apply the multipole-dependent ratio of ordinary Halofit to linear lensing power, evaluated at that trial's background input parameters with fixed electron mass. This approximates late nonlinear structure in the coupled model. Using only linear lensing power gives high-rate χ² of **20.15** for the field and **20.98** for constant electrons. Using just the first four baseline bands gives **11.30** and **12.00**, against 9.49 at 95%. The corresponding low-rate field scores are **15.53** for all ten linear bands and **4.79** for the first four baseline bands. [All alternatives and nuisance responses](forecasts.json.gz)

## Which field histories survive?

The primary score adds the covariance of the conditional forecast under external inputs. We displaced every independent direction of their Cholesky factor by ±1 standard deviation, refitted the drag ruler, recomputed the cosmological spectra and recalibrated the galaxy tracer. Central differences supply the forecast derivatives. For the primary high-rate field, completely frozen inputs give χ² of 9.33 at DESI and 61.53 at ACT. Propagating the inputs changes these to 9.13 and 20.53. The full external covariance matters.

| Field period (Myr) | Coupling | High-rate DESI | High-rate ACT | Red-giant DESI | Red-giant ACT |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,311 | 1 | 6.93 | 18.00 | 7.33 | 14.06 |
| 131 | 1 | 6.41 | 22.19 | 7.12 | 14.08 |
| 13.1 | 1 | 6.53 | 24.17 | 6.93 | 13.59 |
| 1,311 | 16 | 9.25 | 21.27 | 7.80 | 14.28 |
| 131 | 16 | 9.22 | 21.02 | 7.80 | 14.28 |
| 13.1 | 16 | 9.13 | 20.53 | 7.79 | 14.26 |

This is a finite grid of specified histories. For example, the slow, higher-density field narrowly passes the high-rate ACT threshold of 18.31. We selected neither its period nor its coupling using ACT. Searching the grid and reporting the best of six as a new independent measurement would overstate the evidence. The lower-distance ordinary reference gives ACT χ² of 14.27. [Paired measurement records](records.py) · [Independent published constraints on coupled fields](https://arxiv.org/abs/2502.04432)

As a check on the linearized input errors, we drew two independently scrambled Sobol sets of 32 Gaussian calibration vectors for each distance scale. For every vector we refitted the ruler and recomputed the native perturbations, nonlinear reference and galaxy forecast. In the red-giant field trial nine of the first 32 and ten of the second 32 landed on zero field. We estimated each mixture's mean and total covariance from its full recomputations and simulated 2,048 Gaussian instrument-noise vectors per calibration draw. For the high-rate field the fraction at least as discrepant as ACT was **2.04% and 2.23%** in the respective runs. For ordinary electrons it was **1.55% and 1.72%**. The red-giant field gave **16.56% and 16.11%**, constant electrons **16.34% and 15.93%**. DESI gave about 52% for the high-rate field and 66% for the red-giant field. These are finite sampling checks conditional on the external calibration distribution and Gaussian instrument noise. Both the boundary and the nonlinear parameter responses were active in this check. [Sampling code](input_draws.py) · [Results for both scrambles](input-draws.json)

## How many forecast tables are needed?

For two windowed forecasts $p,q$, define $D^2=(p-q)^TC^{-1}(p-q)$. Use the experiment's fixed measurement covariance for ACT and the conditional measurement covariance for DESI before adding nuisance or calibration variance. This choice asks how far the signed forecasts are apart on the same measurement scale. A distance of one is the noise of the optimally weighted single contrast in that direction. This distance gives a tolerance for reporting a prediction. A probability for accepting or rejecting a model additionally depends on the observed vector and the scoring protocol.

At high rate and coupling 16 the 131 Myr prediction is within **0.039842 DESI** and **0.238754 ACT** units of either other period. At coupling one, the three pairwise ACT distances exceed **4.003852, 8.372293 and 4.460545**. A single forecast within one of two possible answers would put them within two of one another by the triangle inequality. Hence all three answers at coupling one require distinguishable messages at tolerance one. Three codewords suffice by sending the period index. The test computes squared distances with exact rational arithmetic on the archived decimals, symmetrizes the covariance and takes outward square-root bounds with integer arithmetic. This certifies the stored band vectors and metric. Extending it to a continuous mass interval, new tracers, or the physical accuracy of the solver requires additional bounds. [Reproducible finite certificate](resolution.py)

Allowing an unrestricted multiplicative factor on the faster, higher-density forecast changes the extreme-pair ACT distance from **8.372** to **2.076** with a fitted factor of **1.2835**. The slow-to-middle distance falls from **4.004** to **0.175**. This additional fit is diagnostic. The primary forecasts keep the primordial normalization tied to WMAP. [Scores with and without amplitude information](forecasts.json.gz)

## Transferring the phase to the clock

A comoving clock samples $-d x \dot{x}/(1+dx^2/2)$ under the earlier transition and composition assumptions. We identify the field at the apparatus with its homogeneous cosmological value. Environmental sourcing would require a local field solution. The two high-rate settings from the previous clock study give native drifts of +1.36 and −2.45 in units of $10^{-17}$/year. The earlier background tabulation gave +1.21 and −2.60. The signs survive that numerical change, although both settings still miss ACT on their frozen high-rate inputs.

For the red-giant example we took the negative primordial-amplitude direction in the external covariance after inspecting its ACT response. At the WMAP pivot 0.002/Mpc this sets $10^9 A_s=2.34025$, down from 2.40915, and shifts the correlated optical depth. This amplitude was common to both clock forecasts. We reran the acoustic calibration on 81 equally spaced expansion rates, selected two opposite clock signs, then verified with native perturbation and clock solves. The two closest selected settings, 70.4015 and 70.4020 km/s/Mpc, give +0.408 and −0.762. The second pair, 70.4005 and 70.4045, was selected after the scan to test whether assigning one reading could exceed the clock error. Its refined DESI scores are 7.742 and 7.743, its ACT scores 16.659 and 16.674 with instrument and galaxy-training errors at fixed cosmology. Its refined drifts differ by 9.057 in the clock units. The half-difference lower bound on any common reading is 4.528. The two-pair calculation demonstrates the ambiguity using explicit allowed inputs. Their relative frequency in the physical universe is a separate inference. [All scan values and native comparisons](clock-examples.json) · [External clock record](https://doi.org/10.1103/PhysRevLett.126.011102)

## Rebuild from the public files

Run from the project root using Python with NumPy, SciPy, h5py and Matplotlib, git and a C/C++ toolchain. Build the previous acoustic calibration binary as described in the parent study. The coupled perturbation binary uses its own single patch on a pristine copy of the same CLASS revision. The DESI file has SHA-256 digest 9ee36802183942595ea54b09b61686dedb337a5655ec1003889843082aaa949b. The ACT v1.2 tarball has SHA-256 digest bbcde3bcacd7c9a97138c4873c8a1217635a18504d15c4f86b1fba39d3601085. [Previous binary build](../derivation.md#rebuilding-the-forecasts) · [CLASS v3.4.4](https://github.com/lesgourg/class_public/tree/3ad9caf3f9425cc7d6e17298e82c5b7b61f7bee3)

~~~sh
study=cosmology/expansion_rate/acoustic/recombination/supplies/growth
module=cosmology.expansion_rate.acoustic.recombination.supplies.growth
work=build/field-growth-reproduction
mkdir -p "$work"
git clone https://github.com/lesgourg/class_public.git "$work/class"
git -C "$work/class" checkout 3ad9caf3f9425cc7d6e17298e82c5b7b61f7bee3
git -C "$work/class" apply "$PWD/$study/class-coupled.patch"
make -C "$work/class" -j4 class
curl -fL 'https://data.desi.lbl.gov/public/dr1/vac/dr1/full-shape-bao-clustering/v1.0/data/likelihood/likelihood_spectrum-poles-rotated_syst-rotation-hod-photo_LRG_GCcomb_z0.4-0.6_thetacut0.05.h5' -o "$work/lrg.h5"
curl -fL 'https://lambda.gsfc.nasa.gov/data/suborbital/ACT/ACT_dr6/likelihood/data/ACT_dr6_likelihood_v1.2.tgz' -o "$work/act.tgz"
tar -xzf "$work/act.tgz" -C "$work" v1.2/clkk_bandpowers_act.txt v1.2/binning_matrix_act.txt v1.2/covmat_act_cmbmarg.txt v1.2/covmat_act.txt
export OPENBLAS_NUM_THREADS=1
python3 -m "$module.spectra" "$work/class/class" build/osc-class/class "$work/runs" --scans
python3 -m "$module.analyse" "$work/runs/scan-index.json" "$work/lrg.h5" "$work/v1.2" "$work/forecasts.json.gz"
python3 -m "$module.clock_examples" "$work/class/class" build/osc-class/class "$work/runs" "$work/lrg.h5" "$work/v1.2" "$work/clock-examples.json"
python3 -m "$module.input_draws" "$work/class/class" build/osc-class/class "$work/runs" "$work/lrg.h5" "$work/v1.2" "$work/input-draws.json"
python3 -S -m "$module.records" > "$work/bands.csv"
python3 -m "$module.plot" "$work/growth-and-clock.png" --forecasts "$work/forecasts.json.gz" --clocks "$work/clock-examples.json"
~~~

The initial displacement and cold matter subtraction use the earlier tabulated present field abundance. In the native high-rate fast solves the recovered density differs from that input by about 0.0000003 of critical density at coupling 16 and 0.0000084 at coupling one. The native coupled solver gives a drag ruler of 138.149636 Mpc on the primary high-rate trial, within 0.00003 Mpc of its earlier independent tabulation. Resolving twice as many background samples, tightening the integration tolerances and photon coupling switch and reducing the redshift spacing changes the primary DESI band predictions by at most 0.0061% and the ACT bands by 0.052% with the nonlinear transfer held fixed. The clock examples also refine both of the spectra used to form that transfer. At zero field a separately compiled pristine CLASS binary reproduced the entire sampled cold-tracer power, logarithmic growth, lensing spectrum and drag ruler exactly for linear and Halofit runs. These are numerical convergence checks. [Native solver settings](spectra.py) · [Clock transfer and refinement](clock_examples.py)
