# A local source and its returned work

23 December 2026 · [Protocol](protocol.md) · [Earlier normalization](../derivation.md) · [Numerical comparisons](README.md)

## What is assumed

A cell carries the perturbation of a displacement and the past and present values of the retarded field. The initial state is flat apart from a specified stationary field. In the release experiment the held deformation and its stationary field are already present. Propagate only their changes. A common time coordinate belongs to the rest frame of the periodic box. Length is in box sides, G = c = 1, the metric signature is −+++ and no free wave is incoming. The source is a linear perturbation of matter, with signed density and momentum deviations. Positivity or subluminal transport of the underlying material would require an explicit background. The definition of a cell supplies neither this background nor a clock made from matter.

Assume universal linear coupling to a conserved symmetric stress tensor, a single massless retarded propagator and the stationary clock and ruler coefficients. With the earlier conventions these give

    (Δₜ + L) hₐᵦ = 16π (Tₐᵦ − ηₐᵦ T/2).

Here L is the **positive** spatial operator and Δₜ the centred second time difference. These assumptions import the linear metric response. See [Carroll on trace reversal](https://arxiv.org/abs/gr-qc/9712019) and [Flanagan and Hughes on the stress needed for the quadrupole reduction](https://arxiv.org/abs/gr-qc/0501041). The [earlier orbit calculation](../derivation.md) includes binding stress in its leading mass moment. The experiment here prescribes an internal material mode instead of solving a stellar equilibrium.

## Which difference must be used twice?

Let h = 1/N denote the pitch. On a staggered lattice a scalar sits at a vertex, the i component of a current half a step along i, a diagonal stress at a vertex and an off-diagonal stress half a step along each of its two axes. Use a forward difference Dᵢ⁺ times a real symmetric finite filter, and Dᵢ⁻ = −(Dᵢ⁺)† for its divergence. Differences between a diagonal stress and current use D⁺, those between off-diagonal stress and current use D⁻. Shift the Fourier phases to the component locations. Each difference then has symbol i gᵢ. For the centred control all components instead sit on nodes. Let X be a symmetric unit tensor, f a unit-sum site profile, B = div(X f), A = div B. For a displacement Q use

    2 T⁰⁰ = A Q
    2 T⁰ⁱ = −Bᵢ δₜ⁻ Q
    2 Tⁱʲ = Xᵢⱼ f Δₜ Q.

A factor h⁻³ converts site amounts into densities. The momentum timing is half a tick earlier than Q. Its forward difference gives the acceleration of Q. These definitions satisfy both continuity equations by cancellation for every history, even on an incompatible wave operator. The original doubly backward stress difference must be shifted one tick to align it with the mass term. This preserves its squared transform. Keeping its old phase would violate this particular momentum convention.

For a free wave the temporal symbol z = 4 sin²(ω Δt/2)/Δt² equals the spatial eigenvalue λ. Put r = |g|²/λ and s = Σ gᵢ⁴/λ². At nonzero λ the signed work uses the contraction T:T* − |tr T|²/2. For trace-free X, removing the common squared acceleration and profile leaves

    1 − 2 |X g|²/λ + |g·Xg|²/(2λ²).

For a diagonal difference and an off-diagonal shear, each of unit norm, average over the cubic permutations. For a unit isotropic trace use X = I/√3 including the trace term. The three weights become

    D = 1 − 2r/3 + (3s − r²)/12
    O = 1 − 2r/3 + (r² − s)/6
    H = (r − 1)(r + 3)/6.

These expressions apply to the individual tensor preparations used here. On the old projected control use r = 1 and replace s by s/r² wherever g is resolved. Its trace response vanishes. The work of the pure trace therefore forces r = 1 at each nonzero mode if the two procedures are to agree mode by mode. A longitudinal shear for propagation on an axis also gives 1 − r. Simply reversing the error in r moves the negative work to another component.

This gives the proposed common principle for this linear sector. **Take the wave operator to be the adjoint square of the same differences that conserve the source, and return the field by adjoint variation of that source.** Then λ = |g|². The transverse projector is needed only for a comparison. The uniform mode has no direction. The complete compact pulse returns its mean velocity to zero. Account separately for the uniform inertia in a release.

## Geometry and instrument

Write pᵢ = 4 sin²(kᵢ h/2), P = Σ pᵢ and Sᵢ = 1 − a pᵢ − b (P − pᵢ). Use gᵢ = 2 sin(kᵢ h/2) Sᵢ/h. To leading order gᵢ = kᵢ(1 − b h² |k|²) + O(h⁴) precisely when b = a + 1/24. Thus λ = |k|² − 2 b h² |k|⁴ + O(h⁴) and m = 40 b is the mean squared link length of the [earlier convention](../step.md). At small k the static Green function is proportional to 1/|k|². With the same 4π source normalization the infinite-volume limit is 1/r in space, giving the inverse-square force. The finite-box test reads the response to a step before the continuum image returns.

The original face operator has h²λ₀ = Σ pᵢ(1 − pᵢ/60 − (P − pᵢ)/10). The first local approximation keeps a = 1/120 and b = 1/20. Squaring Sᵢ adds Σ pᵢ(1 − Sᵢ)² to h²λ₀. Leaving λ₀ unchanged violates the equality even with the new differences. The [first local operator](link_results.json) has 62 nonnegative off-centre bonds and preserves the leading spatial correction. Its fourth angular moment still misses by 13/300.

For a signed Laplacian coefficient c(d) off the origin use w(d) = |d|² c(d)/6. Direct multiplication of the three finite polynomials gives the [angular equation](direction_results.json)

    Σ w(d) (d₁⁴ − 3 d₁² d₂²)/|d|⁴ = 35/432 − 43a/9 + 92a²/3 = 0.

Each coefficient is at most quadratic in a. The [exact interpolation](directions.py) uses rational arithmetic and independent evaluations. The larger root has negative bonds and Sᵢ changes sign. It also has a zero at a nonzero continuous wave vector along the body diagonal. The smaller root a ≈ 0.0193641506470887 has all 62 bonds positive and Sᵢ ≥ 0.43429. Its fourth spatial and directional conditions both hold. Neither sixth residual vanishes. Uniqueness applies only within this linear, cubic-symmetric family. No observation selected it.

Use the earlier cancellation of leading integrated pulse error, σ² = (Δt/h)² = m/3. For the positive root, 0 < Sᵢ ≤ 7/6 − bP. Hence

    Δt² λ ≤ (40 b/3) P (7/6 − bP)² ≤ (40/3) 4 (7/6)³/27 < 4.

This bound uses the positive factor and does not apply to the rejected root. It is a stability bound for free waves. The [first moment receiver](instrument.md) uses the derivative of λ/2 in wave-vector space. In position space the same result comes from taking the first moment of every signed spatial link. The comparison retains both old interpolations. The discrete dependency region extends beyond the continuum light cone. Measurable precursors on a finite mesh would need a separate physical bound.

## How a local return changes a material coordinate

For trace-free X and one spatial wave vector set V = |Xg|² and U = |g·Xg|². The reciprocal force in units of 2π times the squared profile transform is

    K(z) = (z² − 2Vz + U/2)/(λ − z)
    W = 1 − 2V/λ + U/(2λ²)
    K(z) = U/(2λ) + (W − 1) z + W z²/(λ − z).

The coefficient 2π follows from the factor 16π, two factors 1/2 in the source and its variation, and the metric coupling h:T/2. The retarded prescription enters the inverse. The material spring and inertia are defined at zero frequency. Remove the first two terms once because the calibration already includes them. At λ = 0 the entire kernel is −z and belongs to inertia. The [direct calculation](tensor.py) computes these subtractions from the spatial mass and current patterns with a static Green function, independently of W. Each cell then advances its mass, momentum and stress waves by finite shifts. At each step the adjoint source reads the mass field with half weight, the forward difference of the current with coefficient −2 and the second difference of the stress with coefficient one. This last acceleration contains the current material acceleration, which is solved algebraically. There is no future input.

For independent verification write gₖ² = 2π Wₖ |f̂ₖ|² including multiplicities. This gₖ denotes a mode coupling, distinct from the difference vector g. Let q be the spring displacement, Q = q − 1 the released perturbation and yₖ the response per unit coupling. The reduced equations are

    M (Δₜ q + Ω² q) = Σ gₖ² Δₜ yₖ
    Δₜ yₖ + λₖ yₖ = Δₜ q.

Initialize two equal samples of q = 1 and yₖ = 0. The sign of the mutual term follows from a kinetic cross term −Σ gₖ² q̇ ẏₖ. A third check advances a single unprojected field w with source Q f. Its returned force uses the polynomial λ² − 2Vλ + U/2 acting by finite shifts and local material constants. The equivalence follows from y = Q − λw for a unit modal source. Grouping modes by cubic symmetry speeds the independent energy check. Only the real-space calculation demonstrates the finite range of the field update. A single extended coordinate and the precomputed static calibration still involve the whole body.

At two adjacent ticks denote a forward velocity by v, and the next sample by a plus sign. Twice the conserved discrete energy is

    M (v_q² + Ω² q q⁺) + Σ gₖ² (vₖ² + λₖ yₖ yₖ⁺ − 2 v_q vₖ).

Subtract successive values and substitute both equations. The cross terms cancel. Keeping the wave drive while removing its force breaks this identity. Positive kinetic energy requires M > Σ gₖ². Positive half-step energy also requires Λ = 4/Δt² above every λ and

    M (Λ − Ω²) > Σ gₖ² Λ²/(Λ − λₖ).

This is the Schur complement of the field block in the step stability test. The uniform mode has been removed. The finite field energy includes reversible energy near the source. A drop in mechanical energy on a single tick need not be escaped radiation.

## The point-source obstruction

In the two cubic sectors W = (1+s)/4 or (3−s)/6, with 1/3 ≤ s ≤ 1 after the common square. Thus 1/3 ≤ W ≤ 1/2. A point source of fixed measured inertia needs M > (2π/3)(N³ − 1). Refinement eventually violates that necessary bound for every finite M in this calibrated model. Reducing the time step cannot restore positive kinetic energy.

For the compact product profile the sum over modes of |f̂|² is N³ Σ f² by Parseval. At integer NR ≥ 2 the one-dimensional window has unit-normalized squared sum 3/(4NR), obtained by summing the cosine and its square. Thus the three-dimensional sum is (3/(4R))³ independent of resolution. Subtract one for the uniform mode. Multiplying by π supplies an upper bound on the required kinetic correction. Finite size changes the dynamics as well. In each Cartesian direction the continuum transform is sinc(x)/(1−x²), with x = Ω R nᵢ/π, sinc(x) = sin(πx)/(πx) and removable values at ±1. The angular integral uses the squared product and the appropriate directional tensor weight.

For weak coupling and a long sinusoid of unit amplitude the point quadrupole averages Ω⁶/10 in outgoing power and MΩ²/2 in mechanical energy. The predicted fractional loss rate is Ω⁴/(5M) times the squared-profile angular average divided by 2/5. This uses the same [leading quadrupole normalization](https://arxiv.org/abs/gr-qc/0501041) as the previous [reaction comparison](https://arxiv.org/abs/0903.1122). Release from rest, a four-period record, finite pitch and conservative response all affect the numerical rate. The signed differences are diagnostics. They give no independent source radius for a binary.
