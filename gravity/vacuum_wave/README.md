# Can the finite field equation predict a later tidal response?

**Yes on a smooth weak-wave branch. Unrestricted evolution on the tested meshes fails a stability check.** The previous study supplied the curvature inside a wave patch. Here we supply initial intervals on one past slab, impose the vacuum constraints, and solve for later intervals using the linearization of the project's own interior-edge balance. We reserve two later transport loops for readout. On one mesh the four signed screen predictions approach the GR reference, with relative errors of 0.79–1.79% at 256 cells per wavelength. A change to the mesh geometry lets an additional mode swamp the smooth signal. Exact rational arithmetic proves that both principal meshes admit a growing wavelength-two-cells mode even after removing coordinate freedom. [Paper](Hajduch_Vacuum_Wave.pdf) · [Reproducible bundle](Hajduch_Vacuum_Wave_Study.zip) · [Prior benchmark](../../foundations/local_dynamics/README.md)

The unrestricted update below has growing modes. A different spatial-diagonal prescription at half the original step now has a uniform energy bound and a sourced two-body test. [Derivation and scope](../spatial_cell_test/refinement/README.md)

These tests check the equation’s internal consistency. No measured gravitational-wave strain, binary mass, fitted propagation speed, or preferred physical lattice scale enters them. At zero background deficit the first derivatives of sin, sinh and the Regge angle response agree. Every linear result here applies to the Regge reference with the same discretization and initial data. Nonlinear Hajduch evolution, a source law and the origin of a computational cycle remain open. [Project field equation, §§2 and 6](../field_equations/hajduch_finite_gravity.md) · [Regge](https://doi.org/10.1007/BF02733251)

A later material study generates a wave from a controlled redistribution of moving mass, recovers both interferometer signs under prompt propagation, and gives a causal alternative with opposite signs in the same gate. [Source calculation and measured detector comparison](../../foundations/local_dynamics/contact_clock/waves/README.md)

## Physical setup and the held-out observable

Work in units c = 1 and one longitudinal wavelength = 1. The unperturbed laboratory is a freely falling inertial tetrad. The central body releases two ideal neighboring probes with their velocities parallel transported along two spacelike arms. When a fixed interval of proper length D has elapsed on the central body, compare each probe's velocity to the central velocity by transport back along its transverse arm. A calibrated oscillator of length ℓ per cycle delimits this interval by D/ℓ local cycles. No distant clock reading enters. The calculated observable is the transverse relative velocity per unit infinitesimal incoming strain, expressed in the central screen. This is an ideal geometrical comparison. Instrumental light propagation and finite detector calibration would enter an experimental measurement.

The closed calculation transports the initial central velocity out to the probe, forward with the probe, back along the later arm, then back along the central worldline to the release frame. At first order both freely falling worldlines can be evaluated on their background paths. Changes in path, elapsed coordinate time at fixed local count, and transported screen axes enter an already first-order closed transport or cancel in a flat background. The loops start at (t,x,y,z) = (0.1131, 0.1731, 0.2713, 0.3617), have duration 0.1613, and use arms (0.131, 0.087) and (−0.071, 0.143) in the transverse plane. Generic offsets avoid a path running down a mesh face. These choices stay fixed through refinement and between tilts. Even the coarsest reported readout starts after the initial slab.

The reference is a weak plane wave with transverse metric ε P f, where f = exp[2πi(z−t)], P₊ = diag(1,−1), and P× interchanges x and y. Complex coefficients carry the signed cosine and sine records. A real incident wave is obtained by taking the corresponding real part. For the above loop orientation the reference screen vector is

    b_GR = ½ [∂ₜ f(t + D,z) − ∂ₜ f(t,z)] P r.

This follows either by transporting the initial velocity around the four sides in transverse-traceless gauge or by integrating K = ½ P ∂ₜ²f in the weak plane-wave tidal equation. It is evaluated after the solve. Large tabulated errors on an unstable mesh refer to the derivative at ε = 0. Interpreting a large derivative as finite physical strain would leave the linear regime. [Exact plane-wave geometry](https://arxiv.org/abs/1704.05997) · [Finite encounter and loop derivation](../../foundations/local_dynamics/README.md)

## One interferometer in two coordinate systems

A distant mirror has a worldline. Its coordinate position, a spatial length at a chosen instant, and the arrival phase of reflected light are different quantities. This control calculates the last of these in an ideal equal-arm Michelson interferometer. It supplies the incoming wave independently. The earlier finite vacuum solve predicts tidal transport loops. Whether Hajduch’s material exchange generates the directional optical response used here remains open. [Two descriptions of the test masses](https://arxiv.org/abs/gr-qc/0406009) · [Round-trip response and arm cavities](https://arxiv.org/abs/0808.3805)

Prepare a freely falling beam splitter and two freely falling mirrors at relative rest in an initially flat region. Each empty arm has one-way light time $T=L/c$. A continuous common laser has proper angular frequency $\omega_0$ on the beam splitter. Use one ideal reflection in each perpendicular arm and compare returning arm 2 phase minus returning arm 1 phase at the **same reception event**, at beam-splitter proper time $2T$. Subtract the empty phase. In this convention the signal is $\omega_0(\delta T_1-\delta T_2)$. The two emissions may occur at different times. Actual Advanced LIGO adds resonant cavities, suspensions, optical sensing and feedback in its calibration. [LIGO calibration paper](https://doi.org/10.1103/PhysRevD.95.062003)

Specify a weak normally incident pulse on the region’s boundary with transverse perturbation $A P_{ab} f(t/T-z/(cT))$. Here $P$ fixes the polarization, $A$ is small and $f(s)=140(s/2)^3(1-s/2)^3$ on $0\le s\le2$, zero elsewhere. Its mean during the empty round trip is one. The slice before the wave and the slice at reception have the same arm lengths. The calculation retains the coefficient of $A$ in the received phase. No clock rate, polarization or gain is fitted to that phase.

Let $\mathbf n,\mathbf m$ be the two empty arm directions and $d=(\mathbf n^\mathsf{T}P\mathbf n-\mathbf m^\mathsf{T}P\mathbf m)/2$. In transverse-traceless coordinates the mirrors stay at fixed coordinates. Integrating the two null legs gives the normalized phase coefficient $Y=(\delta T_1-\delta T_2)/(2TA)=d\int_0^2 f(s)\,ds/2=d$. This uses the finite light travel time throughout the pulse.

For an independent coordinate check use transverse coordinates $X^a=x^a+A f P^a{}_b x^b/2$ and keep $t,z$ unchanged. The transverse spatial metric is Euclidean to first order in this chart. The reflection point moves and the metric acquires time–space terms along the light path. The endpoint contribution is $d f(1)$. The optical propagation contribution is
$$
 \frac d2\left[-\int_0^1 s f'(s)\,ds+
                   \int_1^2(2-s) f'(s)\,ds\right].
$$
The clock at the beam splitter uses proper time in both charts. For the aligned plus polarization the two contributions are $35/16$ and $-19/16$ and sum to **1**, the reading in the fixed-mirror chart. A seven-node quadrature evaluates each polynomial integral exactly. Rotating the coordinate axes and transforming both wave and arm components consistently also preserves the result. [Executable calculation with exact arithmetic](interferometer.py)

| Physical preparation, plus wave fixed | Signed phase coefficient $Y$ |
| --- | ---: |
| First arm parallel to the plus axis | $1$ |
| First arm along $(120,119)/169$ | $+239/28561$ |
| First arm along $(119,120)/169$ | $-239/28561$ |

The last two physical orientations differ by less than half a degree. For a common isotropic perturbation $P\propto I$, arm exchange symmetry gives zero in all three preparations. Any candidate giving identical propagation histories and identical material responses to both arms has that limitation. A finite network can encode directions in its links or boundary state. A discriminating test is to specify how those data propagate, derive the clock, mirror and optical responses, and forecast both signs at fixed calibration. The values in the table are GR benchmarks for a supplied wave. They are separate from a measurement and from a prediction of which wave an accelerating source emits. Run the check with the standard library from the project root using `python3 -S -m gravity.vacuum_wave.interferometer`.

## Mesh and vacuum operator

Take a finite spatially periodic lattice and a finite sequence of time slabs. In background (t,x,y,z), the physical basis vectors are 1/N times the following rows.

    e₀ = (1/2, ±1/6, −1/7, 0)     e₁ = (0,1,0,0)
    e₂ = (0,1/4,1,0)              e₃ = (0,1/7,1/5,1).

Each spatial logical period contains N cells. There are 24 ordered four-simplices in each hypercube, one for each way of walking along the four basis directions. Opposite tilts at fixed spatial edges give different interval geometries. A common Lorentz transformation of the entire mesh is a separate invariance check. Translation symmetry reduces the full linear equations exactly to one Fourier sector, constant in the two transverse logical directions and with phase θ = 2π/N per longitudinal cell. Other longitudinal sectors are examined separately for stability. This does not test every direction of propagation in three dimensions.

Each edge carries its perturbation in squared interval divided by ε/N². In a simplex use the four edges from its first vertex as a basis. Their Gram matrix is g with entries (q₀ᵢ + q₀ⱼ − qᵢⱼ)/2. The constant derivative with respect to local edge qₑ is Dₑ. Let nᵢ be the barycentric covectors, Sᵢⱼ = nᵢ g⁻¹ nⱼᵀ, and Uₑ = −n g⁻¹Dₑg⁻¹ nᵀ. For the triangle opposite vertices i,j, put its two edge vectors in the rows of F and write gₕ = FgFᵀ. With a common overall action sign, the flat first-variation matrix receives the following contribution to row a and column b:

    −√|det g| / 4 · tr(gₕ⁻¹ F Dₐ Fᵀ)
       · [Uᵦᵢⱼ − Sᵢⱼ (Uᵦᵢᵢ/Sᵢᵢ + Uᵦⱼⱼ/Sⱼⱼ)/2].

To obtain it, vary the dihedral angle through its covector cosine. The angle derivative contains the bracket divided by the oriented square root of Sᵢᵢ Sⱼⱼ − Sᵢⱼ². That determinant is det gₕ / det g in the simplex basis. Multiplication by the area derivative cancels the hinge square root; continuing the common simplex volume to Lorentzian signature leaves one overall phase. The deficit variation is minus the sum of the incident angle variations. Terms multiplying a background interior deficit vanish. The code sums all triangle contributions, checks each simplex block is symmetric, and assembles shared edges including the longitudinal translation phase. As an independent normalization check, assembling this Jacobian on the earlier four-cell star at q = −2, b = 5/2, L² = 8 gives the analytic derivative 7/(4√2) of its interior vacuum balance. It follows by differentiating the previous one-edge source equation at zero mass. Every simplex has Lorentzian signature from its flat embedding. Integer/rational Gram calculations verify every nontrivial proper face is non-null for both principal tilts. The minimum absolute proper-face Gram determinant on the **unscaled** simplex is 89/441. [Mesh assembly](mesh.py) · [Exact implementation](certificate.py) · [Lorentzian angle conventions](https://arxiv.org/abs/1908.10022)

## Initial data, constraints and evolution

One slab has 22 amplitudes, comprising seven spatial edges below, eight crossing edges and seven spatial edges above. Write S for the 22 × 22 assembled slab matrix. An initial estimate for each edge comes from integrating the incident linear metric along that background edge. The integral is a phase times sinc. We project this 22-vector onto the kernel of the eight crossing-edge rows of S in the ordinary Euclidean norm of the normalized edge amplitudes. The projection is a stated initialization choice. The first slab is the complete discrete past history supplied to the second-order equations. There are no specified future intervals.

For each new slab its seven lower intervals are inherited. Set its eight crossing-edge balances to zero and its seven lower spatial edge balances to minus the previous upper contributions. These 15 equations determine 15 new intervals modulo four displacements of the new vertices in the Fourier sector. We take the minimum-norm solution and check **all** balances, including redundant rows. Repeatedly adding a different pure vertex displacement supplies an alternate gauge. The coefficient matrix has rank 11 on the tested nonzero wave numbers; the exact alternating case is certified separately. A relative singular-value threshold of 10⁻¹¹ defines numerical rank. [Evolution](evolution.py) · [Constraint residuals and initialization corrections](results/evolution.csv) · [Vertex displacement in linearized Regge theory](https://arxiv.org/abs/1411.5672)

A second initialization diagnoses which sector fails. The eight crossing constraints leave 14 amplitudes in a slab. Quotienting the eight vertex displacements on the two slices leaves six. We diagonalize the induced advance on these six dimensions. For the positive tilt we separately propagate only its two unit-modulus eigenmodes with negative phase, specifying their mixture by the two components of the initial transverse strain. Their phases and amplitudes throughout the interior come from the discrete equations. This imposes a radiation-branch restriction in addition to the vacuum equations. It uses neither later loop as input. The unrestricted calculation retains the extra pair as well. [Mode separation](modes.py) · [Quotient spectrum](results/modes.csv)

## Parallel transport and frame checks

The ten solved intervals reconstruct a constant metric perturbation h in each simplex. Across a common tetrahedral face with normal covector n, continuity of its induced metric gives h_right − h_left = n⊗m + m⊗n. Choose nᵀv = 1 to compute m = Δh v − n(vᵀΔh v)/2. The linear face transport is I − g₀⁻¹ m nᵀ, where g₀ is the background metric in lattice coordinates. It maps tangent vectors continuously and preserves the metric to first order. The path walker crosses simplex boundaries in order. At this order the product is the identity plus the sum of the jumps. It checks the shared face and its induced metric at each crossing.

We cross-check that derivative with the full ordered product of isometries for small positive and negative perturbations of the solved intervals. For s_L,R = nᵀg_L,R⁻¹n, the exact face map is I + [√(s_L/s_R) g_R⁻¹n − g_L⁻¹n] nᵀ/s_L on the branch continuous from flat space. At N = 16 on the negative tilt the central finite difference agrees with the linear screen output within 1.3 × 10⁻¹⁰. These perturbed intervals are used solely to test transport. For the four records the maximum change on injecting vertex displacements is below 3 × 10⁻¹⁴, and below 2 × 10⁻¹³ on rebuilding and re-solving the mesh after an x boost of speed 0.6c with the apparatus transformed too. [Path and face transport](transport.py) · [Numerical controls](results/controls.csv)

## Results

The table gives the **largest** complex-vector norm error over both arms and both polarizations, divided by the corresponding GR vector norm. It measures deterministic approximation error at fixed inputs. Individual signed components and both real quadratures are included in the tables.

| Cells per wavelength | Negative tilt, unrestricted | Positive tilt, unrestricted | Positive tilt, two incoming modes |
| ---: | ---: | ---: | ---: |
| 8 | 199% | 363% | 67.3% |
| 16 | 56.4% | 2,765% | 27.6% |
| 32 | 13.4% | 2.76 × 10⁶ % | 8.55% |
| 64 | 7.82% | — | 9.37% |
| 128 | 3.27% | — | 3.31% |
| 256 | 1.79% | — | 1.94% |

We stopped the unrestricted positive-tilt series at N = 32 after its growing solution dominated both polarizations. The negative-tilt trend concerns the selected smooth initial Fourier mode only. Mesh crossings produce nonmonotonic errors at intermediate resolutions. There is no universal convergence order or certified continuum error bar here. As a signed example, at N = 256, negative tilt, plus polarization and arm 1, the cosine-quadrature screen record is (−0.19445,+0.12786), against (−0.19694,+0.13079). [Every loop and benchmark](results/loops.csv) · [Refinement figure](results/refinement.svg)

## Exact stability result and research decision

At θ = π adjacent longitudinal cells alternate signs. This is an allowed perturbation on any even periodic grid. All translation phases and all matrix entries are rational. We assemble a separate rational slab, remove the coordinate displacements, and obtain a 6 × 6 rational evolution matrix Q. Exact identities certify that constrained data advance consistently, that the four new-vertex displacements span the nullspace of the slab solve, and that the induced advance agrees modulo gauge. Q has a reciprocal monic characteristic polynomial. The full rational coefficients are released.

- On the **positive tilt**, det(λI−Q) has opposite signs at 2.24 and 2.25. It therefore has a real eigenvalue strictly in that interval. The growing mode survives the quotient.
- On the **negative tilt**, write the same polynomial as λ³ p(λ+1/λ). The cubic p has a strictly negative rational discriminant. A nonreal root of p corresponds to a reciprocal pair of λ off the unit circle, so at least one has modulus greater than one. The numerical spectral radius is about 1.40. This short-wave failure coexists with good smooth-wave predictions on the same mesh.
- In a numerical screen over two tilts, four time-to-space spacings (1/4, 1/3, 2/5, 1/2) and 32 longitudinal phases per shape, every shape admits at least one growing mode. This is a finite search over the stated meshes. [Exact certificates](results/certificates.json) · [All sampled phases](results/stability_scan.csv)

The growth has an intrinsic edge-length diagnostic. On the alternating Fourier sector, take the four squared spatial interval changes on one slice and form L = q_xyz − q_xz − q_yz + q_z (subscripts name lattice directions, all from one vertex). Changes of vertex coordinates cancel from L. For both tilts, the six rows L, LQ, …, LQ⁵ on the six-dimensional quotient have exact rank six. Thus six consecutive scalar records determine the entire quotient state in this sector. A rule forcing this diagonal combination to vanish at every slice would eliminate every nonzero alternating solution, including the oscillatory responses. It cannot selectively remove the unstable pair.

A wavelength of two cells shrinks with refinement. At a fixed physical duration the number of updates grows with N. Thus an off-circle multiplier bounded away from one defeats uniform stability over unrestricted initial perturbations in this family. Small residuals certify consistency with the linear equations at a given step; they do not control that growth. The input wave was manufactured, and the shared linearization cannot distinguish Hajduch from Regge or GR experimentally.

**Decision.** Retain the two transverse solutions as a benchmark and record the unrestricted update on these meshes as unstable. The next theoretical task is to identify the extra pair in terms of changes in edge geometry and derive an invariant local constraint or a different local update. A candidate repair must preserve the known tensor responses, propagate its constraints, and pass the same wavelength-two-cell certificate without deleting modes by hand. Establish stability for generic wave vectors and unsymmetrized local data before using this evolution to predict radiation from matter. A successful vacuum repair would still need a physical oscillator law, backreaction and a flux normalization.

The [spatial cell follow-up](../spatial_cell_test/README.md) proves that no propagated rational linear constraint selects the four desired amplitudes from the old alternating mode. It derives an alternative from a common spatial embedding of each cube, records its failures at the original cadence and proves a fixed-box result at half that step.

## Reproducibility

The study includes the calculated data, source, figure and paper. From the project root or the extracted study root, use Python 3.12 and enable assertions. No external observational products are required.

```sh
python3 -m venv build/vacuum-wave-env
build/vacuum-wave-env/bin/pip install -r gravity/vacuum_wave/requirements.txt
OPENBLAS_NUM_THREADS=1 build/vacuum-wave-env/bin/python -m gravity.vacuum_wave.analyse --out build/vacuum-wave-results
build/vacuum-wave-env/bin/python -m gravity.vacuum_wave.certificate
typst compile gravity/vacuum_wave/paper.typ build/vacuum-wave-report.pdf
```

The floating-point solve, frame controls and resolution study are numerical diagnostics. The short-wave certificates consist of bounded-size rational matrix operations and sign tests. The paper embeds the released figure; rerunning the analysis with its default output path also refreshes that figure. [Analysis driver](analyse.py) · [Dependency versions](requirements.txt)
