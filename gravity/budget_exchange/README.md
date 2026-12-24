# How does the gravity of moving energy relate to a local process count?

The vacuum wave equation also predicts the field of the specified conserved sheet sources. Consider weak, stationary patterns of conserved stress on parallel sheets. Both mesh tilts and each of three sheet orientations give the same long-wavelength coupling. For two streams of massive matter the dimensionless interaction weight per pair of proper rest densities is **2Γᵣₑₗ² − 1**, where Γᵣₑₗ uses their relative motion. The normalization comes from the existing gravitational equation and the universal metric coupling of matter. This is the linear Einstein result in the sector tested. A shared change of observer leaves the weight invariant. [Illustrated report](Hajduch_Gravity_of_Moving_Energy.pdf) · [Code, data and proofs](Hajduch_Budget_Exchange_Study.zip)

## The budget and the interaction

Take a weak static region with timelike static observers. Use isotropic coordinates, a zero shift, and reference time t normalized in the weak-field exterior at infinity. Write u = U/c² for the positive Newtonian potential divided by c². A stationary clock advances by A dt, a spatial rod measures B |dx|, and a local static observer measures β = B |dx/dt|/(Ac). To first order A = 1 − u and B = 1 + k u. Here k labels alternative spatial responses. For a spatially isotropic metric with the usual Newtonian normalization it equals the PPN parameter γ. In this reference the process capacity f = dτ/dt, movement and gravitational potential obey the project's identity

    f² + A² β² + (1 − A²) = 1.

This follows for every B. It does not select k. The terms are dimensionless clock and motion factors. A state's actual rate of distinguishable transitions also depends on its internal Hamiltonian and energy spread. Potential depends on the surrounding matter and boundary data. Treating 1 − A² as the local material energy density would, for instance, assign density to an empty spherical shell interior from a nonzero constant potential. [Process Budget Theory, §§3–5](../../foundations/process_budget/process_budget_theory_baseline_v1_2.md)

For an ideal compact body let W = mc² + Eᵢₙₜ be its total proper rest energy, counting each contribution once. Assume minimal metric coupling, negligible tides across the body, and internal variables that enter the translational Hamiltonian only through W. A single Hamiltonian then supplies the clock rate and the source conjugate to u. With p the canonical spatial momentum in these coordinates,

    H = A √(W² + c²|p|²/B²),       f = ∂H/∂W,       J = −∂H/∂u.

The internal Hamilton equations acquire the multiplier f by the chain rule. For an oscillator with proper frequency ν₀ its count between local emission and reception is ν₀∫dτ. This assumes a calibrated oscillator. A general quantum system can operate below its capacity. For the following derivatives evaluate at u = 0, hold p fixed, write Γ = H/W and β = c|p|/H:

    f = 1/Γ,                 J/W = Γ(1 + kβ²),
    ∂J/∂W = −∂f/∂u = (1 − kβ²)/Γ.

J has units of energy. It is the coefficient loading this particular potential variation, or equivalently the derivative of the body's action per reference time. A change of the source velocity convention changes the derivative. At k = 1, increasing proper internal energy at fixed momentum gives ∂J/∂W = Γ⁻³, while the whole body's J/W increases with speed. For β = 3/5 the clock factor is 4/5, J/W is 17/10, and the incremental response is 64/125. Holding velocity fixed while adding internal energy would instead give 17/10 for the increment. These are mathematical predictions for ideal matter in this model. [Exact mass-shell derivatives](records.py) · [Process response table](results/process.csv)

## Obtaining the stress coupling from the finite gravity equation

Use signature (−,+,+,+), x⁰ = ct and the shorter time edge of the preceding spatial-cell study. Vary a conserved weak matter source through δSₘ = ∫Tᵃᵇδgₐᵦ d⁴x/(2c) about flat space. This is the independent physical input of universal coupling. The project’s edge normalization gives the reduced source equation S q = −4πG V₄ Lᵀw/c⁴. Here S is the flat derivative of the gravitational edge balance, V₄ = 1/4 in unit cell coordinates, Lq is the average tangent metric on the sheet and w packs the contravariant stresses, doubling off-diagonal entries. A full lattice layer of tangential stress is placed at each integer sheet with amplitude proportional to zⁿ. Its cell-averaged density defines w. Negative Fourier amplitudes can describe a density contrast. No isolated negative mass is needed. Probe with a second conserved sheet and read its contraction with the resulting metric. Averaging uses the six equal-volume tetrahedra in a sheet unit cell. Tangential uniformity makes these loads orthogonal to linearized vertex displacements. A stationary phase means constant on each sheet history, including its timelike tangent direction. The three lattice-normal covectors are spacelike, so each family has a frame in which its profile is static. [Finite field equation and normalization](../field_equations/hajduch_finite_gravity.md) · [Prior spatial state](../spatial_cell_test/README.md) · [Linear lattice gravity constraints](https://arxiv.org/abs/1411.5672)

For each orientation there are six tangential stress components. After extracting the inverse squared physical wave number and the common factor 8πG/c⁴, the exact response matrix tends to

    Dₐᵦ,𝒸𝒹 = gₐ𝒸 gᵦ𝒹 + gₐ𝒹 gᵦ𝒸 − gₐᵦ g𝒸𝒹.

Here g is the flat metric induced on the three-dimensional sheet history. Thus contraction with two stresses yields 2 T₁:T₂ − tr(T₁)tr(T₂). Inserting pressureless matter T = ρ₀ c² v⊗v, with v the dimensionless unit four-velocity, gives the normalized weight 2(v₁·v₂)² − 1. In the rest frame of one stream, dividing by Γ to convert the other's proper-time element into reference time gives Γ(1+β²), exactly the k = 1 matter response above. For conserved tangent light streams the same contraction, per product of frame energy densities, gives 2(1 − cos θ)². Parallel and opposite rays distinguish direction even when each carries the same energy. These are numerator factors in a linear field response. The potential profile, propagation kernel, stresses and geometry still determine any force or observable. In particular, an observer boosting both bodies together cannot create gravitational collapse by this rule. The same tensor contraction is known from massless spin-two exchange in four spacetime dimensions. The finite calculation uses the earlier Hajduch/Regge matrix without supplying that contraction as input. [Exact calculation](field.py) · [Independent boost and null checks](verify.py) · [Dvali et al., Eq. 34](https://arxiv.org/pdf/1005.3497)

### A finite precision result in this sector

On a chosen spatial axis let z = exp(iθ) be the translation phase and x = z − 1. Collapse the upper and lower slice coordinates for stationary layers, retaining the geometric body-diagonal constraint. The resulting symbol has 14 interval variables. Four vertex displacements are pure gauge for z ≠ 1. Four independent edges crossing the layers fix the gauge. The two rational lifts from the smaller spatial state have degrees at most one in z and 1/z and the original symbol has Laurent powers from −1 to +1. Multiplying the gauge-fixed symbol by z² gives a 10 × 10 polynomial matrix P of degree at most four. Five rational evaluations determine it. The gauge checks at those five points consequently hold identically. Symmetry under transpose and z ↔ 1/z supplies the left null vectors.

The determinant has degree at most 40 and each probed adjugate entry has degree at most 36. We compute both using exact rational solves at 41 distinct points. The calculation checks every limiting entry against D and independently solves the alternating z = −1 system. A floating full-space solver using a different gauge checks 24 further cases. For θ tending to zero both the source pole and its four-dimensional normalization are recovered. At θ = 0 the uniform mode is outside the inversion. For each axis d the squared physical wave number in unit lattice lengths is (g⁻¹)ᵈᵈ θ². Using 2 − z − 1/z in place of θ² gives exact rational response functions. For |x| ≤ δ on the principal long-wave arc, θ²/|x|² lies between 1 and 1/(1 − δ²/4), by integrating the derivative of arcsin. We include this difference in the numerical certificate. We also bound the full reduced determinant away from zero after removing its zero at x = 0, so a canceled pole cannot hide a singular solve.

For a normalized rational entry N(x)/D(x) with D(0) = 1, sum the absolute nonconstant coefficients of N − N(0)D times δʲ and divide by 1 − Σ |Dⱼ|δʲ, with the sum over j ≥ 1. Use this denominator only when positive. Both numerator error and the wave-number correction vanish as δ goes to zero. Halving δ therefore terminates for every positive rational absolute tolerance for a matrix entry on these six families. This yields a relationship between numerical cell size and precision for a *sourced stationary response*. It supplies no bound on arbitrary dynamical waves or on uncertainty in a physical law. [Rational polynomials and determinant factors](results/response_polynomials.json) · [All certificate bounds](results/response_bounds.csv)

| Maximum phase increment, expressed as | Absolute error on each normalized entry, worst of six cases |
| --- | ---: |
| abs(z − 1) ≤ 1/32 | < 3.97 × 10⁻⁴ |
| abs(z − 1) ≤ 1/64 | < 9.85 × 10⁻⁵ |
| abs(z − 1) ≤ 1/1024 | < 3.83 × 10⁻⁷ |

For a sinusoid with N cells per logical period, |z − 1| = 2 sin(π/N) ≤ 2π/N. The last row, for example, suffices at N = 6,500 or larger. No physical cell length enters. [Response and convergence figure](results/response.svg)

## Two gravitating bodies and one clock

This part uses the weak static isotropic reduction with Newtonian field normalization. The plane calculations above justify the tested long-wave responses. Extending them to the superposition of *all* orientations in a spherical field is a correspondence assumption. We did not solve two compact moving sources on the full spacetime lattice. Use transparent, nonoverlapping, approximately rigid thin spherical shells with negligible pressure compared with their energy density. Weak binding and support stresses affect the field at higher order. The center of A carries a point emitter and reference oscillator comoving with its shell, and B an ideal instantaneous transponder. Ignore light backreaction, rotation and external tides. Give both centers zero initial velocity in an asymptotically inertial isotropic chart, the initially quiescent shell fields, and no incoming radiation or independent free field at the order considered. Integrate over one light round trip. The sources' displacements are first order in G, so their changes in the first-order metric and the emitter's squared speed enter at higher order.

Write a = Gm_A/c², b = Gm_B/c². At leading order the pair energy is −Gm_Am_B/D and the initial accelerations are +c²b/D² and −c²a/D² along the line from A to B. This common Newtonian coupling is the same one fixing A = 1 − u. For coordinate center distance D, let I = ∫u dl along the initial straight ray. The shell interiors have constant potential. Shell radii R_A,R_B may use their zeroth-order lengths here.

    I = a[1 + ln(D/R_A)] + b[1 + ln(D/R_B)],     u_A = a/R_A + b/D.

Each leg receives (1+k) I in coordinate light distance, from B/A. At zeroth-order reflection and reception the respective displacements are −a/2 and +2b. The emitter clock contributes −2D u_A. Combining the two legs yields

    c Δτ_A = 2D + 2(1+k)I − 2D u_A − a − 2b + second-order terms.

For a matched *physical* release, fix the initial proper axial separation L in the initially static slice orthogonal to the comoving apparatus. A chain of locally calibrated rods defines this setup. No remote clock reading enters the returned count. Since L = D + kI to first order, the physical result simplifies to

    c Δτ_A = 2L + 2I − 2L u_A − a − 2b + second-order terms.

Use L for D inside first-order terms. Thus this particular radial echo loses its dependence on k. It can jointly check clock, light and recoil bookkeeping. Its agreement cannot select the gravity coupling. In the reproducible fixture L = 12, R_A = 1, R_B = 3/2, a = 2ε and b = ε in one length unit. The coefficient of ε in c Δτ_A lies between −33.901490317489 and −33.901490317488. The interval bounds evaluation of the linear coefficient only. At reception v_A/c = ε/6 and at reflection v_B/c = −ε/6 to first order. Their different event times explain the equal magnitudes for unequal masses. At the same reference time the impulses sum to zero. Multiply Δτ_A by the proper oscillator frequency to get cycles. These are illustrative calculations. [Coordinate and proper-baseline results](results/echo.csv) · [Earlier reduced two-body model](../mutual_fall/README.md)

For general radial profiles, three differently spaced releases cancel the entire shape contribution. The resulting signed echo difference is fixed by the independently observable relative acceleration. Central clocks and an interior test mass separate the cases in which a mass alone suffices. [Finite source calculation and data comparisons](../../foundations/finite_math/two_body_echo/README.md)

**Joining two regions.** The code splits the optical integral into one, two and four pieces, including boundaries inside both shell profiles. Logarithm arguments telescope exactly before rational enclosure. Independently, the initial Newtonian field stress is (∂ᵢU ∂ⱼU − δᵢⱼ|∇U|²/2)/(4πG) with U = c²u. Integrate the inward momentum flux across the midplane at s = D/2, outside both shells for this check. The two self terms integrate to zero on the full plane. The cross term on a disk of radius R gives Gm_Am_B[1/s² − 1/(s²+R²)]/4. Its full-plane value is Gm_Am_B/D², the same force obtained from varying the pair energy. The code retains the self terms for a finite disk and encloses the missing flux. The flux table gives coefficients of ε² in units G = c = 1 for the shell fixture. This tests composition for the initial Newtonian forces and the first-order ray, with the stated boundary fields. [Fluxes and finite tails](results/boundary_flux.csv)

## What observations constrain

For light crossing the exterior near a mass, the leading delay follows by integrating (1+k)u along the ray; the transverse deflection involves the transverse gradient of the same integral. Changing solar impact parameter or comparing angular separations retains the coefficient that canceled for the rod-matched radial echo. The identification with k assumes weak isotropic metric coupling for both matter and light and an independently determined solar GM. The comparison uses the teams' published PPN estimates and their tracking, propagation and calibration assumptions. Neither result measures the gravitational source of a fast laboratory body. We performed no new raw-data fit and combine no likelihoods.

| Published record | Inferred k | Difference from k = 1 in units of quoted error |
| --- | ---: | ---: |
| Cassini two-way frequency shift near the 2002 solar conjunction, multifrequency tracking to suppress solar plasma | 1.000021 ± 0.000023 | +0.91 |
| VLBA differential solar bending, four radio sources at three bands in 2005, phase-referenced, principally 43 GHz | 0.9998 ± 0.0003 | −0.67 |

A purely conformal metric (B=A, k=−1) gives zero leading solar propagation coefficient, while a clock-only metric with fixed spatial lengths (B=1, k=0) gives half the observed scale. Both choices obey exactly the same capacity identity. Keep these as failed weak solar responses in this class. The finite sourced calculation returns k=1 in the tested limits and the extension to spherical sources agrees with both published estimates. Cassini was already used in the project and offers no new independent evidence from its reuse. [Cassini discovery paper](https://doi.org/10.1038/nature01997) · [VLBA study](https://arxiv.org/abs/0904.3992) · [Source values](observations.csv) · [Residuals](results/comparisons.csv)

## What this says about the five-dimensional proposal

There is a simple obstruction to using one body’s speed alone as a universal gravitational charge. Lorentz transformations carry any future-pointing unit timelike velocity into any other. A scalar function of that velocity alone is therefore constant. Two unit velocities supply the nonconstant invariant −v₁·v₂. A material rest frame or a gravitational boundary reference can also supply a second physical input. The weak-field assumption still applies to the resulting stresses, however large the relative speed.

Local comparison of two streams needs their relative velocity. No absolute translational speed is needed for the leading pairing. A common scalar allowance can summarize how a chosen clock rate changes once the geometry is known. Obtaining how energy and motion source gravity required an additional premise connecting matter action to geometry. The finite vacuum operator then selected the same stress weights for density, motion and light in the tested sector, without a separate coefficient for each. Whether the computational component has independent dynamics, or the local rest energy and its internal Hamiltonian already exhaust its role here, remains open. No bound on total energy, a limiting concentration or a universal bounce follows.

A test that would extend the result is a compact moving source with a conserved stress history, solved on the same finite cells using the coupling derived here, with the clock, recoil and outgoing energy read from that solution. Recovering source, clock and light response in arbitrary directions and under changes of slicing would give the five-dimensional interpretation a stronger foundation. Failure would identify a missing part of the local state or field law.

The [radiating binary follow-up](../compact_binary/README.md) derives the full quadratic spacetime response on both meshes, then uses its weak retarded solution to calculate the orbital reaction and a count between tidal maxima. It verifies the leading boundary balances and identifies a null-ray obstruction to applying the stationary inverse estimate.

## Reproduction

From the project or extracted bundle root use Python 3.12, assertions enabled, and the [pinned packages](../vacuum_wave/requirements.txt). The records calculation requires only the standard library. Exact matrix certificates use FLINT rationals. NumPy supplies index arrays and the existing mesh topology. Floating comparisons and the figure are separate from the proof.

```sh
python3 -m venv build/budget-env
build/budget-env/bin/pip install -r gravity/vacuum_wave/requirements.txt
OPENBLAS_NUM_THREADS=1 build/budget-env/bin/python -m gravity.budget_exchange.field --out build/budget-results
python3 -m gravity.budget_exchange.records --out build/budget-results
OPENBLAS_NUM_THREADS=1 build/budget-env/bin/python -m gravity.budget_exchange.verify --out build/budget-results
build/budget-env/bin/python -m gravity.budget_exchange.figure --out build/budget-results
typst compile gravity/budget_exchange/paper.typ build/budget-paper.pdf
```

For another numerical target, append e.g. `--tolerance 1/1000000000` to the field command. Use the exact rational upper bound column for comparisons. The response JSON stores numerator and denominator coefficients in ascending powers of z − 1. Its rows and columns use the ordered tangent components 00, 11, 22, 01, 02, 12 in the projected Cartesian chart, with the omitted spatial axis specified in each key. The PDF uses the released figure. For the PDF, source text and ancillary code, start with the links at the top. This is a linear weak-field calculation. The finite certificate refers to a normalized field response and the echo enclosure refers to a first-order coefficient. Neither supplies a nonlinear error bound for a real system.
