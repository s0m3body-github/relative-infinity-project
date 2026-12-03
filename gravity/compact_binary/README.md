# One clock on a radiating pair of bodies

The J0651 forecast uses the circular limit of the following weak-field energy balance. [Eclipse times, stellar inputs and forecast](j0651/README.md)

## A conserved source and both forces

Set M = m₁+m₂ and μ = m₁m₂/M. Let r be the relative vector, r its norm where unambiguous, and n its unit direction. In the weak field the reduced particle Hamiltonian contains Σ(m c² + p²/2m) − Gm₁m₂/r. Its derivative with respect to a body's proper rest energy at fixed momenta and positions is 1 − v²/(2c²) − U_other/c² through the retained clock order. Its position derivative gives equal and opposite attractions. Both results follow using the same mass for inertia, internal energy and the source. The scalar Newtonian action density −|∇U|²/(8πG)+ρU gives ∇²U = −4πGρ.

The conserved source for radiation must include the exchange that accelerates the bodies. Use T⁰⁰ = ρc², T⁰ⁱ = cρvᵢ and Tⁱʲ = ρvᵢvⱼ + tⁱʲ, summing the separate matter currents. The initial binding stress is

    tᵢⱼ = (∂ᵢU ∂ⱼU − δᵢⱼ |∇U|²/2)/(4πG).

Its divergence is −ρ∂ᵢU, precisely the negative force density in the Newtonian momentum equation. For point centers take only the bilinear cross field and the force from the *other* center. The cross term is locally integrable and gives the distributional momentum identity; the singular self terms have already been removed. This is the leading conserved effective stress history, evaluated on the conservative ellipse to compute the first radiation. Kinetic and binding contributions to T⁰⁰ and their accompanying energy current correct the emitted quadrupole at higher order. At the order needed for mechanical energy the Newtonian total includes particle kinetic and binding energy, and the wave and reversible terms below account for the first dissipative change. The effective stress should not be used as an exact relativistic dust tensor.

Conservation and integration by parts give 2∫Tⁱʲ d³x = d²(Σm xᵢxⱼ)/dt². The surface term from the cross stress falls as 1/r at a remote integration sphere. Equivalently its volume integral is −Gm₁m₂ nᵢnⱼ/r. The particle kinetic term alone violates this moment identity for the orbit. A conserved completion with the same leading mass quadrupole and sufficient spatial decay has the same integrated source at this order. The selected stress is the spatial stress of the Newtonian field; its use as the first binding contribution is an explicit weak-field completion. A nonperturbative conserved stress for the full finite sine/hyperbolic-sine law has yet to be derived.

Write I = μ STF(r⊗r), where STF removes the spatial trace. The retarded linear solution gives hᵀᵀ = 2G Λ Ï(t−R/c)/(Rc⁴) to leading order at wave-zone radius R. Λ projects transverse to the outgoing direction and removes the trace. Higher source multipoles are suppressed by the ratio of orbital speed to c. The quadratic action gives dP/dΩ = c³R² ḣᵀᵀ:ḣᵀᵀ/(32πG). Angular integration yields P = G I⁽³⁾:I⁽³⁾/(5c⁵).

The *same retarded field* acts back on the bodies. The regular odd part is half the difference of retarded and advanced solutions, a decomposition of the chosen retarded solution. At long wavelength the scalar kernel gives −∂ₜ/c from [S(t−R/c)−S(t+R/c)]/(2R). The on-shell angular average of Λ acting on a trace-free tensor is 2/5 of the tensor. With ∫T = Ï/2 in its trace-free part, the spatially uniform odd TT field near the source is −4G I⁽³⁾/(5c⁵). Taking its tidal acceleration gives the leading radiation-reaction acceleration on each center, −2G I⁽⁵⁾ x/(5c⁵), in local tidal coordinates. The fifth derivative is evaluated on the conservative solution (perturbative order reduction). Different coordinate gauges redistribute instantaneous mechanical and field energy. [Retarded reaction derivation in the literature](https://arxiv.org/abs/0903.1122)

Directly contracting this force with the velocities gives

    dE_mech/dt + P + dE_near/dt = 0,
    E_near = G [İ:I⁽⁴⁾ − Ï:I⁽³⁾]/(5c⁵).

The derivative of this reversible near-field contribution averages to zero over a conservative cycle. We independently integrate the dissipative work and torque, and obtain the negatives of the outgoing power and angular momentum flux. The latter is 2G εᵢₐᵦ Ïₐⱼ I⁽³⁾ᵦⱼ/(5c⁵), orbit averaged. The secular shrinkage therefore follows from recoil and from the outward energy readout. [Orbit, forces and source checks](binary.py) · [Phase-resolved output](results/orbit.csv)
