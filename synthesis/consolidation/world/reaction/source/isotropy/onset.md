# Is there a spatial rotation that makes every launch balance?

24 December 2026 · [Measured simulation channels](spatial.md) · [Earlier histories](torque_results.json)

Keep the same three wave operators, steady isolated calibration, held field, actuator and seven preparations. The sensor is linear in the field, spatial, time independent and fixed for the two tick lengths. It rotates density, momentum and stress within their own channels. No temporal mixing, added angular reservoir or detector fitting is allowed in this test. Angular impulse is in the two tensor coordinates, divided by MΩ. The lattice is at rest, G = c = 1. Read the integrated source and static discrepancy through the first update after the impulse, before changing a physical law.

## A combination that removes the sensor

Let J₊, J₋, J₀ be the cumulative extra impulses for the forward, reverse and rest launches at the same tilt. Quadratic dependence on the two initial coordinates gives

    E(δ) = (J₊ + J₋)/2 − J₀.

By superposition this equals the reading for the kick alone with the initial tensor set to zero. This operation does not require a separate launch or a fit. The pure kick is k = (−1,+1)/√2, the tick is δ, mᵢ = M−Bᵢ and vᵢ = MΩ kᵢ/mᵢ. Use the same physical time unit on every grid.

At tick zero there is no field and no initial coordinate in this combination. At tick one q = δv, incoming velocity is v, acceleration is −δ diag((MΩ²+Dᵢ)/mᵢ) v, and the only returned field is the stress δ S v. The density and momentum drives at zero both vanish. A fixed spatial sensor can affect the stress term at this tick only at order δ³ in integrated impulse. The static position subtraction is also cubic in δ. The remaining term is −δ v ∧ (C₁ v)/(MΩ), where C₁ = diag(B) minus the instantaneous stress contact. Thus exactly

    E(δ) = a δ + b δ³,
    a = MΩ (C₁,₂₂ − C₁,₁₁) / (2 m₁ m₂).

The letter b here denotes an unknown instrument-dependent coefficient. At two different tick lengths u and v, elimination of this coefficient gives a lower bound on the largest absolute discrepancy among the six original readings,

    |a u v (v² − u²)| / [2(u³ + v³)].

Check this identity by direct returns for all four instruments. Also test a change of the stress reading at fixed holding and impulse protocol. Keep the two physical radii, both inertias, three placements, fixed product and [111] symmetry controls. Compare all common cases against the 10⁻¹⁰ reproduction scale. A lower bound below that scale is inconclusive numerically. These are inequalities on the specified simulated readings. The two tick lengths are different numerical resolutions, and the shared sensor hypothesis matters. A simultaneous exclusion at both steps does not exclude tuning an instrument separately at each step. An even combination need not explain the much larger odd kicked signal.

The [complete trial](spatial.md) also contains the two opposite signs separately. Keep the odd combination and determine its density, momentum, stress and static contributions on the actual trajectory. This calculation does not assume a material support supplying any discrepancy.
