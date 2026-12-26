# Does the growing vacuum mode point to a wrong state variable?

The preceding wave study let the body diagonal of each spatial cube vary independently. Its unrestricted weak-field equation admitted a growing disturbance. This study first asks whether a local constraint can rescue the existing advance. It then changes one assumption about the spatial state and repeats the same tests.

The original-periodic-box test below now has a finite-duration extension. A positive energy controls the short-step linear branch at all spatial frequencies, including forced updates with the specified conserved sources. [Derivation and scope](refinement/README.md)

**Decision.** Retire the search for a rational linear constraint that keeps four tensor-wave amplitudes of the old six-dimensional advance. An exact algebraic obstruction rules out that route on both tested meshes. Keep a spatially flat elementary cell as a *conditional weak-field candidate*. It fails for some directions at the original time step. At half that step both tilts pass an all-time stability certificate for every nonconstant mode of an 8 × 8 × 8 periodic box. The old state still fails at the same shorter step. There is no physical justification yet for a preferred spatial slicing or elementary cadence. [Paper](Hajduch_Spatial_Cell_Audit.pdf) · [Study bundle](Hajduch_Spatial_Cell_Study.zip) · [Previous wave solve](../vacuum_wave/README.md) · [Test protocol](protocol.md)

## Why adding a constraint to the existing equation fails

Fix one nonconstant Fourier mode alternating in the longitudinal direction of the earlier periodic lattice. After satisfying the constraints and removing coordinate freedom, let Q denote the rational six-by-six advance. Two tensor polarizations evolving in both directions would ordinarily require four independent amplitudes. A propagated rational linear restriction would make their span an invariant four-dimensional subspace of Q. In a basis adapted to that subspace the matrix would be block triangular, splitting its characteristic polynomial into factors of degrees four and two.

In fact the degree-six characteristic polynomial is irreducible over the rationals for *each* of the earlier tilts. The program reconstructs those polynomials from the original geometry and reduces their monic coefficients modulo primes at which the denominators have inverses.

| Time-edge tilt | Prime | Reduced monic polynomial |
| --- | ---: | --- |
| Positive | 53 | x⁶ + 21x⁵ + 6x⁴ + 22x³ + 6x² + 21x + 1 |
| Negative | 11 | x⁶ + 6x⁵ + 3x⁴ + 3x³ + 3x² + 6x + 1 |

For prime p the exact computation gives x^(p⁶) ≡ x modulo the polynomial, and gcd(f, x^(pʲ) − x) = 1 for j = 2 and 3. The first identity restricts irreducible-factor degrees to divisors of six and excludes repeats. The two gcds leave only degree six. Monic reduction then proves irreducibility in characteristic zero. Consequently there is no nonzero proper rational invariant subspace at this wavelength. Even in a finite tower of square-root extensions every remaining irreducible factor must have degree divisible by three, by the degree formula for field extensions. A rational frame change cannot remove the instability either. [Exact proofs and polynomials](results/certificates.json) · [Proof implementation](exact.py)

There is also a restriction on attempts to evade this result by making a translation-invariant stencil singular only at the alternating frequency. Write z for the longitudinal shift. The slab entries are Laurent polynomials in z with rational coefficients. Near z = −1 the old quotient can be represented by a rational matrix regular there. One construction picks nonvanishing pivot minors for the constrained state basis and the gauge slice at −1; formal adjoints replace z by 1/z and transpose. The new-vertex solve has four displacement null vectors and a nonzero eleven-row minor there. Prescribing those gauge directions gives a rational inverse on the relevant subspace. Equivalently, the normal-matrix inverse and the rational kernel chart used in the previous certificate are regular at −1. Any rational propagated tensor sector on a generic band would factor the characteristic polynomial over Q(z). Its monic factors are regular at −1 because their coefficients are integral over the local ring of rational functions regular there, which is integrally closed. Specialization would give the forbidden factorization, with degrees preserved. This argument concerns a regular linearization and a stationary, translation-invariant, finite rational stencil on this one-parameter family. It places no such restriction on changes to the equations themselves, nonlocal spectral postulates or dynamics on a different state space.

Higher-order curvature terms with zero first variation about flat geometry leave Q unchanged. In particular, the project’s sin/sinh response and the Regge angle response have this same linearization. The result locates an obstruction in the existing weak-field construction. It establishes no general failure of finite mathematics, GR, or a five-dimensional interpretation. [Field equation and weak-field expansion](../field_equations/hajduch_finite_gravity.md) · [Regge’s original formulation](https://doi.org/10.1007/BF02733251)

## One change of geometric premise

Assume that on each chosen spatial slice the eight vertices of one elementary cube admit a common Euclidean three-dimensional embedding to first order. The cube may be skew. Its boundary consists of twelve side edges and one diagonal across each of its six faces. Adjacent cubes can still carry intrinsic spatial curvature along shared edges. This premise is stronger than allowing the six tetrahedra inside the cube to develop curvature around their shared body diagonal.

Label the vertices by three bits, from 000 to 111. Write q for a first-order change in a squared interval. Define the six middle side edges as the edges from a vertex with one set bit to a vertex with two set bits. The geometry gives the exact tangent relation

    2 q_body = sum(q on the six face diagonals) − sum(q on the six middle side edges).

To verify it, write each edge change as 2(eⱼ − eᵢ)·(δxⱼ − δxᵢ). The matrix from the 24 vertex-displacement components to the 18 boundary changes has rank 18. Adding the body diagonal leaves its rank at 18. The displayed relation annihilates that entire matrix and fixes the unique relation up to scale. An invertible linear change from a unit cube to a skew parallelepiped preserves the relation by an invertible change of displacement coordinates. Thus six finite boundary contributions of each sign, and the coefficient two, follow from the geometry. They have no fit to the wave results. [Cell diagram](results/cell_geometry.svg) · [Rigidity and gauge checks](exact.py)

Let E reconstruct the spatial diagonal on each of the two slices of a slab. Keep all eight time-crossing interval types. In the weak-field quadratic action we first substitute the new independent variables and then vary. The resulting slab matrix is E* S E, where S is the old slab operator and the star is the Fourier adjoint. The projected residual can vanish even if the old residual has a component normal to the new state space. This is precisely where the dynamics change. Merely imposing the displayed equation after the old advance is excluded by the irreducibility result. Coordinate displacements of the old geometry lie in the image of E. On the tested nonconstant modes the physical state modulo displacements has dimension four. [Cell evolution](cell.py) · [Linearized Regge gauge freedom](https://arxiv.org/abs/1411.5672)

## What succeeded and what failed

Both states use the same two skew meshes, spatial lengths, periodic boundaries and zero-source weak-field slab operator. The shorter-step control halves the *whole* time-edge vector, including its spatial shift. Its physical direction stays fixed. The ratio of the coordinate time step to the longitudinal spacing changes from 1/2 to 1/4. Halving the step was a diagnostic after the diagonal failure. There is no estimated quantum of time, damping parameter, extra coupling, or removal of modes by hand.

| Tests on the 8³ box | Old edges, positive tilt | Old edges, negative tilt | Flat spatial cell, positive tilt | Flat spatial cell, negative tilt |
| --- | ---: | ---: | ---: | ---: |
| Growing nonconstant Fourier sectors, original step | 511 | 363 | 7 | 196 |
| Growing nonconstant Fourier sectors, half step | 511 | 119 | 0 | 0 |

Counts in this table use numerical eigenvalue moduli greater than 1 + 10⁻⁷, including conjugates. The exact tests below establish the two zeros for the replacement and provide failing examples for the old update at the same shorter step. The spatially constant mode has different constraints and is outside this comparison. [Individual numerical spectra](results/spectra.csv) · [Rational certificates](results/certificates.json)

At the original step, the replacement passes the purely longitudinal alternating test on both tilts. With alternation in both y and z, the positive-tilt advance has a real eigenvalue strictly between −2.73 and −2.72, and the negative tilt has one between −2.22 and −2.21. Exact polynomial signs certify both witnesses. Removing the extra canonical pair improved the spatial state count and still allowed growth in the remaining four amplitudes. The instability cannot be attributed solely to a spurious fifth and sixth amplitude. The claim of unrestricted stability at this original cadence is rejected.

At the shorter step, every one of the **511 nonconstant Fourier sectors** of this finite periodic box is power bounded for both tilts. Here power bounded means arbitrarily many linear time steps have bounded amplification on this fixed grid, after removing coordinate freedom. Any mean-zero superposition satisfying the constraints inherits the finite-grid result, including data without plane symmetry. This permits transient amplification and supplies no grid-independent bound. A separate numerical scan at 16³ found zero growing sectors among 4,095 on each tilt. [Exact finite-grid results](results/finite_grid.csv) · [Larger numerical scan](results/finer_grid_check.csv)

## How the all-time certificate works

For a periodic box of side eight every translation phase is a power of an eighth root of unity. Work over the rationals by representing a primitive root of order 2d as multiplication by t on Q[t]/(tᵈ + 1), with d = 1, 2 or 4. Translation acts as a signed permutation of rational coefficients. One such block includes all Galois-conjugate wave vectors in its group. The 147 nonzero groups cover 511 wave vectors. We check the actual multiplicity and count every wave vector once.

The exact slab is assembled from all 24 simplex Hessians of the earlier calculation. Rational elimination checks that coordinate displacements satisfy the constraints, that consecutive pure-gauge slabs satisfy the spatial equations, and that four new-vertex displacements account for the missing rank. The calculation advances a basis of the remaining states and verifies the redundant equations and the next slab’s constraints exactly. It then removes vertex displacements by a pivot gauge and verifies the full state reconstruction on the quotient.

For the advance Q the program checks the rational characteristic polynomial is reciprocal. Writing p(λ) = λʰg(λ + 1/λ) reduces the circle test to real roots of g on [−2,2]. Sturm variations count its distinct interior roots. Endpoints are checked separately. A square-free minimal polynomial excludes defective unit-modulus roots, which could otherwise produce polynomial growth. At the shorter step every group satisfies both tests. A failing combined group at the original step shows that at least one constituent fails; the algebraic test alone need not identify each member. The independent numerical comparison checks this distinction group by group. All certificates use finite integer or rational operations. [Exact matrix and root code](exact.py) · [Group enumeration](certify_grid.py)

## Do freely falling probes still respond?

We used the previous two physical arms, reference proper interval and signed parallel-transport observable. At the earlier time slab, integrate a weak plus or cross metric perturbation along its edges. Project into the allowed initial states using the same norm on the full interval measurements for either parameterization. Advance *all* allowed reduced states. Later edge values and both later loop records are withheld. For oblique waves, rotate the apparatus into the transverse screen and express arm lengths and duration in units of the physical wavelength. The complex screen vector measures relative velocity per unit infinitesimal incident strain, covering cosine and sine quadratures. The continuum benchmark uses the change of the strain’s first derivative across the central reference interval. [Original readout](../vacuum_wave/README.md#physical-setup-and-the-held-out-observable) · [Exact GR plane-wave geometry](https://arxiv.org/abs/1704.05997)

| Incident logical wave indices | Worst vector error, 32 | 128 | 256 cells per logical period |
| --- | ---: | ---: | ---: |
| (0,0,1) | 15.83% | 2.54% | 1.44% |
| (0,1,1) | 25.37% | 4.54% | 2.86% |
| (1,−1,1) | 32.28% | 10.15% | 5.92% |

These shorter-step figures take the worse of both tilts, both polarizations and both arms for each direction. Fixed logical period gives different physical wavelengths for the three directions. The signed results, initial projections and residuals are preserved for both cadences. The 256-cell calculations probe three smooth wave vectors; they certify no other high-frequency mode on that grid. The percentages compare against a prescribed mathematical solution. No measured detector strain or clock redshift was fitted. [All probe readouts](results/loops.csv) · [Figure](results/comparison.svg)

## What this changes about the theory

The old six-amplitude evolution is a poor starting point for a stable rational four-amplitude gravity law on these meshes. Giving the body diagonal an independent physical state is unnecessary to reproduce the two weak-wave responses tested here. A different choice of state, made before variation, can give stable evolution on an entire finite test grid without tuning a coupling. The finite result does not uniquely select flat spatial cells. It implicates the combination of state, evolution and grid cadence. In particular, the shorter step alone leaves growing modes in the old state, and the state change alone leaves growing modes at the original step.

The positive conserved energy for both of these tilts is derived in the refinement study below. Any general model of Hajduch’s thesis must also explain how a physical locality selects spatial cells or gives equivalent predictions for different slicings, which local process fixes event intervals, and how matter exchanges energy with the field. These results concern the linear vacuum sector shared with Regge gravity. They do not validate the underlying five-dimensional interpretation.

The [sourced calculation](../budget_exchange/README.md) obtains an exact long-wavelength stress response and a quantitative error bound from these same shorter-step cells for stationary sheet sources. Stability under changes of cell shape or cadence beyond the two fixed refining mesh families remains open.

The refinement study now proves a positive conserved wave energy on the entire punctured spatial frequency domain and treats the homogeneous mode separately. A smooth material oscillator exchanges energy with the geometry. Two smooth mass profiles produce balancing recoil and an echo whose first-order coefficient has an explicit all-finer error bound. [Proof and numerical experiments](refinement/README.md)

## Reproduce

Run from the project or extracted bundle root with Python 3.12 and assertions enabled. Use the [pinned dependencies](../vacuum_wave/requirements.txt). The full rational grid proofs can take several minutes.

```sh
python3 -m venv build/spatial-cell-env
build/spatial-cell-env/bin/pip install -r gravity/vacuum_wave/requirements.txt
OPENBLAS_NUM_THREADS=1 build/spatial-cell-env/bin/python -m gravity.spatial_cell_test.certify_grid --out build/cell-results
OPENBLAS_NUM_THREADS=1 build/spatial-cell-env/bin/python -m gravity.spatial_cell_test.analyse --out build/cell-results
OPENBLAS_NUM_THREADS=1 build/spatial-cell-env/bin/python -m gravity.spatial_cell_test.verify --out build/cell-results
typst compile gravity/spatial_cell_test/paper.typ build/cell-report.pdf
```

The PDF uses the released figures. The extracted study includes the prior solver modules imported by these commands. The exact and numerical scans use separate matrix assemblies and different choices of coordinate gauge. The matched-time controls and the larger-grid check were added after the original-step failure was seen. [Initial protocol and follow-up control](protocol.md)
