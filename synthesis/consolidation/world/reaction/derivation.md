# From the retarded signal to recoil

[Protocol](protocol.md) · [Calculations](README.md) · [Angular average](field.py) · [Reaction](law.py) · [Forward update](evolve.py)

## What the static test can fix

Use geometric units, signature −+++ and a flat asymptotic reference. Assume a linear, isotropic, parity-even massless tensor exchange with the **same retarded Green function** for each component, no extra modes, no derivative couplings, and the metric coupling to conserved stress. In the restricted Lorentz covariant family take

    h_ab = G_ret * (A T_ab + B η_ab T),    T = η^ab T_ab.

The Green function evaluates the source at the retarded time and divides by distance. The low-speed clock and rod in the [stationary preview](../model.md) have first-order terms 1 − U and 1 + U for positive U. For a static mass, T₀₀ = ρ, T = −ρ. Consequently A+B = 2 and −B = 2, giving A = 4, B = −2. The acceleration is ∇U for U = M/r. At fixed clock normalization a half ruler response would give A = 3 and B = −1. The trace-reversed divergence for a conserved source is proportional to −(A/2+B)∂T. Requiring its vanishing for arbitrary traces also selects the unit ruler response. These arguments reuse the metric and propagation hypotheses. They cannot select them from a static attraction alone. [Trace reversal in the linear theory](https://arxiv.org/abs/gr-qc/9712019)

Conservation converts twice the integrated spatial stress into the second derivative of the mass moment. The [binary control](../../../../gravity/compact_binary/README.md) includes the gravitational binding stress. Its trace-free spatial integral is the trace-free part of −μ M n⊗n/r for unit separation direction n, total mass M and reduced mass μ. Omitting it breaks the identity. Use I for the trace-free mass quadrupole. The far wave is A Λ I″/(2R) with the transverse trace-free projector Λ, evaluated at retarded time. This leading reduction requires the conserved completion. [Quadrupole derivation and the matter-only problem](https://arxiv.org/abs/gr-qc/0501041)

The angular average of Λ is 2/5 times the identity on the five-dimensional trace-free space. Isotropy makes it scalar, and each projector has trace two. The six axis directions and eight body diagonals reproduce the average exactly when the axes share 2/5 of the weight. The [rational check](field.py) tests a complete basis and the trace. The axis-only and corner-only defects between diagonal and off-diagonal responses are 1/6 and −1/9.

With the same propagator the regular odd part of the near field is −A I‴/5. Here the leading odd coefficient follows by expanding the retarded kernel and averaging Λ, with the time-symmetric part assigned to the conservative interaction. The local tidal acceleration is half the second time derivative contracted with relative position, hence −(A/10) I⁽⁵⁾ r. This is the known leading reaction at A = 4 in these coordinates. See the [earlier derivation](../../../../gravity/compact_binary/README.md) and [radiation reaction calculation](https://arxiv.org/abs/0903.1122). There is no independent strength for radiation in this construction. The general static case alone does not determine the odd kernel or any material delay.

## Work and torque for arbitrary fixed delay

Lengths are now in initial semimajor axes a, time in inverse initial mean motions 1/Ω, and orbital energy per reduced mass in units of (aΩ)². With relative position (x,y) define

    q = ((x²−y²)/2, xy, (x²+y²)/(2√3))
    T q = (−2q₂, 2q₁, 0)
    ε = (2/5) (μ/M) (MΩ)^(5/3).

T now denotes the generator of rotations about the orbital normal. Twice the squared three-vector norm gives the squared trace-free tensor norm in the orbital plane. Let D copy a signal from d earlier, rotating its planar components by a fixed angle. The preview uses d = 2aΩ and angle 2d. Set Z = (1+D)/2 for its two contacts. Prompt emission has Z = 1. The order-reduced acceleration is

    r″ = −r/|r|³ − ε (∂q/∂r)ᵀ Z q⁽⁵⁾.

Use Newtonian derivatives inside the perturbation. For storage this is a proposed reaction, extending the prompt result. The equal opposite forces follow from dependence on relative position. Net linear radiation momentum vanishes at pure quadrupole order. Only the normal angular momentum is tested. Energy and angular momentum of a general three-dimensional material system are outside this calculation.

Write p = q′, b = q″, u = q‴, v = Zu, C = Zb. The mechanical rates divided by ε are −p·v″ and −Tq·v″. The reversible near terms in the same normalization are

    E_near = p·v′ − b·v
    J_near = Tq·v′ − Tp·v.

After adding their derivatives the rates reduce to −u·v and −Tb·v. The outgoing fluxes are v·v and TC·v. The two missing stores are

    E_line = ¼ ∫[t−d,t] u·u ds
    J_line = ¼ ∫[t−d,t] Tb·u ds + ¼ Tb(t)·Db(t).

Differentiate the endpoint term. Skew symmetry of T gives (Tb·Du − TDb·u)/4. Since the fixed rotation commutes with T and preserves the norm, the two line derivatives are u·v − v·v and Tb·v − TC·v. Thus mechanical, near, line and cumulative outward changes add to zero in each channel. These are exact response identities on a prescribed smooth history. The Newtonian substitution into a perturbed orbit retains them to first order in ε. The separation into near and mechanical terms is coordinate dependent.

For pure free flight the source reaction stays prompt. Both waves acquire just the delay and the two line integrals have coefficient one with no endpoint term. A receiver that sees an average of two arrivals while the source stays prompt is different. Its balance fails for eccentric motion. Time-dependent rotation introduces a derivative of the rotation matrix. The [exact pulse](law.py) uses midpoint values of b and first differences for u. It tests the line identities, the missing angular endpoint, a frame flip and the empty tail, independently of the continuous derivative expansion.

## Reading the changing orbit

Let W and J be mean outward energy and angular momentum in these normalized units and k = √(1−e²). The time derivative of the dimensional orbital period and the intrinsic eccentricity derivative are

    dP/dt = −6π ε W
    de/dt = Ω ε k² (J/k − W)/e.

These follow by varying the Newtonian binding and angular momentum. Use the eccentricity vector directly at zero eccentricity. For the prompt law the reference averages are 16(1+73e²/24+37e⁴/96)/k⁷ and 16(1+7e²/8)/k⁴. The axial component contributes power but no axial angular momentum. A planar mode n contributes 2/n times its power to J, including the negative sign for negative n. Consequently one common multiplier of both losses generally fails. The [spectral calculation](law.py) uses a separate true-anomaly current and keeps both signs. The signed reference is the [leading Peters result](https://doi.org/10.1103/PhysRev.136.B1224).

For a harmonic with detuning ν from the transported rotation, the stored power fraction is cos²(νd/2). At fixed eccentricity its first loss is quadratic in d, hence of relative order (aΩ)² for a crossing. Conventional next-order radiative and orbital corrections also enter at this relative order. The tiny differences in the table are predictions of the specified truncations. They cannot by themselves identify a departure from general relativity. The linear reactive phase of the complex response contributes to the in-plane direction change. Its isolated value is not a full prediction of periapsis advance.

The [independent integrator](evolve.py) starts at pericentre with the relative position and velocity. It constructs the incoming history by integrating the unperturbed pair backwards one delay plus a guard sample. For the forward calculation it retains the last completed samples, interpolates the fifth derivative cubically and uses fourth-order Runge–Kutta. No future value is used. It evolves the derivative with respect to ε at zero alongside the unforced motion. Separate positive and negative perturbations retain feedback in the finite trajectory. After one initial period, compare the energy, angular momentum and both eccentricity-vector components. The finite trial strength is 10⁻⁴/(2πW_prompt) and half that magnitude. Central differencing and fourth-order extrapolation check the derivative. This diagnostic amplifies the signal. It does not assert accuracy at second order in physical radiation reaction.
