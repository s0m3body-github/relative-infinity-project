# A conserved matter source and one clock on a refining grid

Prepare two freely falling density profiles at rest, with their mass distributions overlapping. A marker at the centre of the first sends a pulse to the centre of the second, receives it back and counts its own cycles. On a periodic weak geometry the field that moves the two bodies also sets the duration of this trip. For the positive mesh tilt the count per unit weak coupling changes by −1.24932017 on the 128-cell grid. Its limiting coefficient is −1.25089618. Any two aligned grids with at least 128 cells per side differ in that coefficient by at most **0.022536**. The corresponding bound on the other tilt is **0.023681**. This calculation covers the first variation in source strength about the specified preparation. [Exact rational tails](results/bounds.json) · [Solved readings and both recoils](results/echo.json)

## Which gravitational waves can be controlled?

For the existing half-step action, both wave polarizations have a positive conserved energy on **every** nonconstant spatial frequency of both tilts, including frequencies between the original grid samples. Its comparison with a spatial-and-temporal difference norm stays uniform toward zero frequency. Mean strain and mean rate propagate by a separate exact affine law. The proof uses exact rational polynomial bounds on the torus, an analytic expansion at the origin and a constraint reduction. It leaves the growing modes of the original full-step and independent-diagonal updates in the record. [Proof and fixed-duration estimate](energy.md) · [Original counterexamples](../README.md)

## A source that gives energy back to the field

On each plane of constant logical $z$ put one material shear amplitude $s$ per site, with an initially smooth cosine profile across the planes. The three tangential lengths give $u=b_{xy}-b_x-b_y$. The material contribution to the dimensionless slab action per time interval is $M(s_{j+1}-s_j)^2/2-h^2K(s_j-u_j)^2/2$. Here $M=2$, $K=0.7$, and $h$ is the logical step. The generalized forces from the same spring are opposite. The geometry source is the tangential vector $(-1,-1,1,0,0,0)K(s-u)$ in edge-length units. Every one of these tangential edges has zero phase change along a plane, so the load annihilates all four vertex displacements at **every** temporal frequency. Adding one normal edge load on the alternating plane mode gives a displacement residual of 4. This is a linear material stress model with a specified rest frame.

Advance the original slab equations including the spring and the material inertial equation. Measure all eight crossing equations, the six shared spatial equations, the field energy change and the material kinetic work. For a recurrence $Bq_{j+1}+Dq_j+B^*q_{j-1}=-h^2F_j$, multiplication by the centred difference gives the field work $\operatorname{Re}F_j^*(q_{j+1}-q_{j-1})/2$. The spring energy on a pair of slices is $K\operatorname{Re}[(s_j-u_j)^*(s_{j+1}-u_{j+1})]/2$. Over 64 positive-tilt steps the field gains 0.24168748 energy units, the material motion gains 0.06838946, and the spring loses 0.31007694. Each term is also evaluated from the independent field or material energy. The uniform forced bound follows from the same vacuum estimate. [Material evolution](source.py) · [All constraint and work residuals](results/source.json) · [Forced estimate](energy.md#accumulation-in-a-forced-calculation)

## Preparing the clock and the two bodies

Use a unit three-torus in logical spatial coordinates $X$ and the short time row $b_0=(1/4,\pm1/12,-1/14,0)$. Let $\kappa^2=-b_0^2$ and let $B_{ij}=b_i\cdot b_j+(b_0\cdot b_i)(b_0\cdot b_j)/\kappa^2$ be the physical rest-space metric in those coordinates. A unit proper-time clock and light speed one set the readout scale. Body A has mass 2 at $X=0$, B has mass 1 at $X=(1/4,0,0)$. Each profile is $W(X)=\prod_i[1+\cos(2\pi X_i)]$, translated to its centre. It has unit coordinate integral. Subtract the uniform total mean density from the source. This specifies perturbations about a homogeneous background and satisfies the integrated flat periodic constraint. The preparation differs from an isolated positive-mass binary. The two tilt signs also move the lattice rest vector relative to the profiles. Each refinement comparison holds its own physical preparation fixed.

Use the action $S_R-8\pi G\sum m\,\Delta\tau$ at weak order. Depositing the source by the same centred local cubic cardinal B-spline used for reading a field gives a resolved time-edge load. At order $G$ the unperturbed worldlines remain straight in this source variation. Linearity makes their sum a stationary conserved source. A temporal edge at fixed $X$ has zero vertex-displacement difference at stationary frequency. Its mean-subtracted weight is therefore exactly compatible with all the discrete constraints. The material trajectories acquire an acceleration of order $G$. Feeding this displacement back into the field source changes the field first at order $G^2$. Calculations at that order would require the corresponding moving currents, binding stress and nonlinear field terms.

At nonzero logical Fourier index $n\in\{-1,0,1\}^3$, write $\rho_n=2^{-\#\{n_i\ne0\}}(2+e^{-i\pi n_x/2})$ and $D_n=\prod_i\operatorname{sinc}(\pi n_i h)^4$, where $\operatorname{sinc}(x)=\sin(x)/x$. Varying the material action gives

$$
S\bar q=-{4\pi G h^2\over\kappa}\rho_n D_n e_{\rm time},
\qquad \phi_n=-{\bar q_{\rm time}\over2\kappa^2}.
$$

The same $\phi$ enters the clock rate $1+\phi$ and the material acceleration $-B^{-1}\nabla\phi$. Averaging that force with each body's deposited density gives its centre-of-mass recoil. The real even field response and the common deposition and force weights give $2a_A+a_B=0$ exactly. The clock is carried by the central material element, whose acceleration can differ from its whole body's average.

Specify the initial separation by its proper value $L=\sqrt{B_{11}}/4$ in every run. Prepare both markers instantaneously at rest relative to the stationary source frame and use a field already in stationary equilibrium, with zero incoming free wave. At zeroth order the echo takes $2L=0.5333011460$. Let $a_{A\parallel},a_{B\parallel}$ be the accelerations of the central elements projected along the arm. Keeping first-order terms in the two null legs and the emitter's proper time gives

$$
\delta\tau=2L\phi_A-2\int_0^L\phi\,dl+
                L^2(a_{B\parallel}-2a_{A\parallel}).
$$

The reflector moves for time $L$ and the emitter moves for time $2L$. The two directed shift integrals cancel on the return. Fixing initial proper length cancels the direct spatial-ruler integral. This is one emitter's count between two contacts. The three-dimensional sources, unsourced mean and initial proper separation specify which reading the bound covers. [Clock and recoil](experiment.py)

| Cells per side | Echo coefficient, positive tilt | Recoil of A, positive tilt | Echo coefficient, negative tilt | Recoil of A, negative tilt |
| ---: | ---: | ---: | ---: | ---: |
| 16 | −1.15489047 | +1.31804697 | −1.09648040 | +1.33691608 |
| 32 | −1.22597811 | +1.38076544 | −1.17261744 | +1.40543184 |
| 64 | −1.24460716 | +1.39704739 | −1.19278265 | +1.42334401 |
| 128 | −1.24932017 | +1.40115683 | −1.19789848 | +1.42787324 |
| Weak continuum limit | −1.25089618 | +1.40253014 | −1.19961048 | +1.42938759 |

Recoil is the first **logical coordinate** component of the mass-averaged acceleration per unit coupling. Body B has minus twice this value. The clock response is a proper-time coefficient per unit coupling. The coordinate-unit choice is common to all subdivisions of each setup.

We independently marched the sourced slabs past the return event using the initial stationary data. Four slant edges fix each new vertex gauge and the clock's pure time edge remains a solved variable. Across both tilts and all four grids the largest change in the reconstructed echo coefficient from time marching was $1.1\times10^{-9}$. We also cut the torus at $X_x=1/4,3/4$, eliminated each interior independently and summed the two boundary tractions on their shared trace. The zero-mean condition is imposed once on the whole box. The maximum difference from the unsplit echo was $2.6\times10^{-11}$. Both are floating-point cross-checks. The exact equivalence for matching internal boundaries follows from elimination of the same block equations. [Causal advance](retarded.py) · [Two-region solver](split.py)

## How much can further subdivision change the same reading?

Restrict the exact stationary physical determinant and its time-edge cofactor to each of the 26 excited harmonics. With $x=2-2\cos(2\pi/N)$ they are respectively $x^2 D(x)$ and $x H(x)$ for rational polynomials $D,H$. Symmetry gives ordinary polynomials via the cosine recurrence. The inverse time-edge response is $H(x)/(xD(x))$. The code verifies coefficientwise at the origin that $H(0)/D(0)=-8\kappa^4/(n^TB^{-1}n)$. This fixes the Newtonian normalization including the physical volume per coordinate volume. [Susceptibility and long-wave test](transfer.py)

For all $N\ge N_0$ take $0\le x\le (2\pi_{\rm hi}/N_0)^2$. Subtract the value at zero in the numerator and bound each polynomial term by its absolute coefficient times this upper power. Bound $|D(x)|$ below by its constant magnitude minus the remaining absolute sum. The sine inequality $\sin y\ge y-y^3/6$ encloses the other factor $(2\pi/N)^2/x$. Cubic deposition is a contraction. Per mode its maximum Fourier error is $\sum_i(2\pi n_i/N)^2/6$. The cubic interpolant reproduces linear functions and has variance $h^2/3$ per axis about the evaluation point, giving the same uniform absolute bound along the entire ray. Its first derivative at a cell centre uses $\sin\theta/\theta$ on the differentiated axis. Sum the resulting absolute errors for both clock terms, both marker accelerations and both mass-weighted recoils. Double the one-grid bound to cover any two grids above the threshold. Only rational inputs, directed integer square roots and $333/106<\pi<355/113$ enter these bounds. [Certificate](bounds.py) · [Thresholds up to 1024 cells per side](results/bounds.json)

For either tilt, all aligned grids from 256 onward differ in the echo coefficient by at most 0.005920. From 1024 onward the bound is 0.000370. Multiply by $|G|$ in the chosen mass and length units to get the corresponding bound on the linear term in the clock reading. The nonlinear remainder is unknown. A first-order quasistatic record and a time-dependent material shear test are now available. A nonlinear retarded binary with its evolving binding stress remains open.

## Reproduce

Use the Python environment described in the parent study. The pinned NumPy, SciPy and python-flint versions are in the vacuum-wave requirements. Run from the repository root with assertions enabled. [Dependencies](../../vacuum_wave/requirements.txt)

~~~sh
export OPENBLAS_NUM_THREADS=1
build/vacuum-wave/env/bin/python -m unittest gravity.spatial_cell_test.refinement.test_study
build/vacuum-wave/env/bin/python -m gravity.spatial_cell_test.refinement.positivity
build/vacuum-wave/env/bin/python -m gravity.spatial_cell_test.refinement.origin
build/vacuum-wave/env/bin/python -m gravity.spatial_cell_test.refinement.source
build/vacuum-wave/env/bin/python -m gravity.spatial_cell_test.refinement.experiment
build/vacuum-wave/env/bin/python -m gravity.spatial_cell_test.refinement.bounds
~~~
