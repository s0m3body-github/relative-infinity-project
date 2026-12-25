# Can a freely recoiling body remember the shape of the incident light?

**Relative Infinity™ · 25 December 2026 · Numerical predictions before the new trajectories**

[Earlier reflector](../reflector/README.md) · [Degenerate memory](register-protocol.md) · [Microwave test](microwave-protocol.md)

The project lead supplied the split, response formula, information bound and cost inequality. These tests use no new experimental data. A spring mode, an excitation reader and a separate autonomous counter test different statements. No claim that the combined apparatus has already been derived.

## Fixed inputs

**Correction before running the loaded receiver.** In the [initial registration](https://github.com/s0m3body-github/relative-infinity-project/commit/93adaf70f837768dcd679dd7262d56a122bac9f0), I halved the one-step rapidity a second time. The [first numerical run](initial-passive.json) recovered the ratios but failed the absolute split. The original proposal specified the correct half-lobe integral. All original comparisons and tolerances remain in force. The corrected passive results are a replay after that failure.

Use c = M = 1 including the blank apparatus. From rest, K = 0.01 gives H = 1+2K/M, the final exponential of rapidity. Two equal rapidity steps require first energy K/(1+√H) and second energy K minus that first amount. Set the mechanical period to 384, ω = 2π/384. Each positive acceleration lobe has duration 48 and shape sin⁴(πt/48), with integral of the half lobe equal to (log H)/2.

In a design proper time u prescribe either twice this lobe or two half lobes at 0 and d. Test d/384 = 1/6, 1/4, 1/3, 1/2, 3/4 and 1. Include empty input. Precompute h₀(u) = exp(∫a du). The incoming label satisfies ds/du = 1/h₀ and the complex derivative f(s(u)) = h₀ √(a/2) exp(−i u). This designs the field, including carrier phase. No velocity from the simulation enters that preparation. The actual elapsed time follows dτ/du = exp(η)/h₀. Read at common τ = 768 and 1152, long after the last drive. Include every tail.

First drive the unloaded linear displacement x″ + ω²x = −a. Score energy per unit attached mass and full complex state x′ + iωx. At the six separations predict ratios 0.75, 0.5, 0.25, 0, 0.5, 1. At one period require equal states, at half a period zero state. Require normalized errors below 10⁻⁸ and compare integrating the second-order equation with a Fourier integral. Check both split energies, final ideal rapidity, empty and a time translation of the drive. A zero denominator has no ratio.

## Coupling two possible physical readers

Keep the previous one-sided free point receiver. Use g = λ²/2 = 16, 64, 256. Attach either, both or neither of the following. They are model choices.

* A lumped proof mass m = 0.01 with rapidity ξ and internal extension x. Use x′ = tanh(ξ−η), ξ′ = −ω²x / cosh(ξ−η), potential mω²x²/2 carried by the face, reciprocal rest-frame force +mω²x on it. Use the same probe equations at m = 0 for an unloaded diagnostic only. This local internal mode does not describe the spatial stress propagation of an extended spring.
* An internal coordinate z of unit effective inertia with energy (z′² + ω²z²)/2. Put b = exp(−βz), β = 1 when present and 0 otherwise. The field oscillator has Hamiltonian U = b (|p|² + |q|²)/2. Use q′ = bp, p′ = −bq − λ(A+C), C = λq′/2, A = f exp(−η), and z″ = −ω²z + β U. The same b affecting the readout changes the wave response.

The face mass is 1−m plus its spring, z and U energies. Its rapidity derivative is [−2 Re(C* A)+mω²x] divided by this mass. Include the bead's four-momentum. Integrate the lab transmitted and returned energies from the outgoing waves. At rest start all amplitudes, displacements and velocities at zero. Compare mechanical energy per attached mass using cosh(ξ−η)−1 + ω²x²/2. For each reader compare states at the same proper time, including their phase and both persistence endpoints. A moving face can oscillate against its payload even with fixed centre-of-momentum velocity.

**Decisions.** Keep the ideal identities separate from the loaded results. At g = 256 and m = β = 0 expect all six mechanical energy ratios within 0.02 of ideal. At m = 0.01 do not impose an ideal cancellation. Record the change at half and full periods. At a single lobe expect the excitation-only record amplitude √(2E_z) to decrease at each increase of g, and the mechanical-only amplitude per square root of mass at g = 256 to remain within 10% of its unloaded ideal. Where relevant use both-present cases as adverse tests. For identical input and g compare against the unloaded trajectory including both outgoing energies. Also test a tenfold smaller load at the two extreme separations and the single lobe.

At g = 64 use randomized starting phase in time (wait 0–16 units), opposite ±1% field-amplitude errors, missing second lobe, a third lobe and empty controls. Use the same settings across the four reader choices. Do not normalize these changed incident energies back to K. At each step count both outgoing channels, the moving loaded body and every storage energy. Require energy, momentum and final return identity residuals below 10⁻⁵ relative to incident energy, with 0.01 scale when empty. Require the retained-energy lower bound within the same numerical allowance. Use two time resolutions and require changes in the final lab energies below 10⁻⁵ K and changes in the two memory amplitudes below 10⁻⁴ of log H. Preserve all failures.

The cost inequality concerns the complete rest energy increase Δ. A record encoded by a phase at fixed internal energy can have Δ = 0. The calculations do not supply a universal work cost per bit.
