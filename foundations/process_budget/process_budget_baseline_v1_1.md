# Process-rate budget — baseline v1.1
27 November 2026

Working hypothesis: physical transformations are fundamental; time measures and compares them. The proposed common budget for motion, gravity and internal change is an interpretation to investigate, not an established independent physical mechanism.

## 1. Nonrotating baseline
For the Schwarzschild exterior (r > 2m, m = GM/c²), with v measured by a local static observer and t normalized to a clock at infinity:

    f² = (dτ/dt)² = (1 − 2m/r)(1 − v²/c²)
    g = 2m/r
    g + (1−g)v²/c² + f² = 1

An ideal clock carried with the process measures τ. The equation is exact in its domain, not a weak-field approximation.

## 2. Rotating extension: Kerr exterior
Assume an uncharged, stationary Kerr black hole with mass M and angular momentum J. Use Boyer–Lindquist coordinates (t,r,θ,φ), with t in seconds and normalized at infinity. Define

    m = GM/c²,  a = J/(Mc)
    Σ = r² + a² cos²θ
    Δ = r² − 2mr + a²
    A = (r² + a²)² − a² Δ sin²θ
    α² = ΣΔ/A
    ω = 2marc/A
    r₊ = m + sqrt(m²−a²)

For r > r₊ and |a| ≤ m, use a local zero-angular-momentum observer (ZAMO), who rotates at angular velocity ω. Its measured velocity components are

    v_r = sqrt(Σ/Δ) (dr/dt)/α
    v_θ = sqrt(Σ) (dθ/dt)/α
    v_φ = sqrt(A/Σ) sinθ (dφ/dt − ω)/α
    v² = v_r² + v_θ² + v_φ²

The Kerr line element in this form is

    c² dτ² = α²c² dt² − (Σ/Δ)dr² − Σdθ²
             − (A/Σ)sin²θ(dφ−ω dt)².

It gives the exact budget identity

    g_K = 1 − α² = 2mr(r²+a²)/A
    f = dτ/dt = α sqrt(1−v²/c²)
    g_K + (1−g_K)v²/c² + f² = 1.

For a = 0, this reduces to the Schwarzschild baseline. Rotation affects the lapse and the definition of spatial velocity through frame dragging. No independent sixth budget term is required for this representation.

## 3. Quantum bound
For a sufficiently localized, closed quantum system with a time-independent internal Hamiltonian in its proper frame, an initially pure state needs at least

    τ_Q = max[πℏ/(2ΔE), πℏ/(2(E−E₀))]
    R_Q = 1/τ_Q = 2 min(ΔE,E−E₀)/(πℏ)

of proper duration to reach an orthogonal state. E is mean internal energy, E₀ the ground energy, and ΔE the energy standard deviation. This is an upper bound on inverse orthogonalization duration, not a universal clock frequency.

For constant f along the transition, define R = 1/Δt, the inverse duration in asymptotically normalized coordinate time:

    R ≤ R_Q α sqrt(1−v²/c²)
    g_K + (1−g_K)v²/c² + (R/R_Q)² ≤ 1   (R_Q > 0).

For varying f, use instead

    ∫[t₁,t₂] α(t) sqrt(1−v(t)²/c²) dt ≥ τ_Q,
    R ≤ R_Q (1/Δt) ∫[t₁,t₂] f(t) dt.

The quantum assumption can fail for a driven, strongly tidally perturbed or open system; appropriate generalized quantum bounds would then be needed.

## 4. General rotating/dynamic geometry
In a chosen 3+1 decomposition with lapse α, shift β^i (in coordinate units per second) and spatial metric h_ij, write

    c²dτ² = α²c²dt² − h_ij(dx^i + β^i dt)(dx^j + β^j dt)
    v² = h_ij(dx^i/dt + β^i)(dx^j/dt + β^j)/α²
    f = α sqrt(1−v²/c²).

The formula is a kinematic identity where the slicing is regular; α need not be ≤1 in arbitrary slicings, so 1−α² is not generally a nonnegative budget. For real rotating stars, the Kerr metric is not generally their exact exterior: use the actual metric in this formulation.

## 5. Scope and unresolved questions
- The budget is reference-dependent, not a demonstrated conserved resource or independent local law. The Kerr lapse tends to zero at the horizon in these coordinates; that does not mean freely falling processes stop locally. The Kerr formula here is exterior only.
- This baseline does not resolve singularities, forbid backward causal loops or derive a finite-density cosmic bounce. Those remain proposed goals.
- Standard continuum mathematics is retained for this first stage; finite-precision reformulation is deferred as requested.

## References
- Kerr lapse and ZAMO frame dragging: https://academic.oup.com/mnras/article/477/3/3927/4963751
- Unified orthogonalization bound: https://arxiv.org/abs/0905.3417
