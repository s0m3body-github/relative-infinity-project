# A rotation test that reads the actuator

23 December 2026 · [Free release](../README.md) · [Material force](../motion.md) · [Field measurement](../../derivation.md)

Start with a quiescent isolated lattice and zero deformation, using the same two principal quadrupoles, inertia, spring and links as the releases. Prescribe a small displacement history and read the complete external force needed to achieve it. Finish at zero displacement and velocity. This is a new driven diagnostic of the same linear law. A prescribed actuator is an extra device. There is no binary or measured force in this test.

Use the [001] plane. Compare equal unit deformations in the two principal directions, which differ by 45 degrees in physical space. Compare a tilted line e = (1,1)/√2 with its reflection. Let δ be the step and R be the radius in sites. In the rest frame with G = c = 1 the isolated force with zero past is

    f[j] = (M I − B) Δq[j] + (MΩ² I + D) q[j] − Σ_{r≥1} P[r] q[j−r].

Here B and D are the original diagonal matrices and P is the original retarded return. Define work by the sum of f[j] dotted with (q[j+1] − q[j−1])/2. Use δ times the sum of q[j] ∧ f[j] for angular impulse. Normalize respectively by MΩ² and MΩ. The latter is equivalent to dividing the physical angular impulse by 2MΩ. Keep the two units separate.

An isolated one-tick displacement in either principal direction requires work P[1]/2 in that direction. Compare two drives on the tilted line, with equal first spikes, then a second spike of equal or opposite sign two ticks later. The difference in angular impulse, same sign minus opposite, is δ(P[2]₁ − P[2]₂) before normalization. The spring and inertia, even with arbitrary symmetric static adjustments common to the two histories, drop out. This also applies to the contact and first-neighbour time terms. Reversing the tilt negates the angular contrast. Do not select a calibration or a rotation measurement by minimizing this result.

Use the exact compact cubic-power sphere at every integer and half-integer radius from 2 through 32 sites. Test the positive two-site and signed four-site placements, the geometry clock, δ = h/2 and δ = h/4. Calculate both short-lag differences as rational polynomials at the specified algebraic link coefficient. Bracket the smaller root rationally. Cross-check against a Fourier sum on a domain larger than the support of the two lags, keeping all signs and zeros. Require discrepancies below 10⁻¹⁰ in units of the larger one-tick return. A nonzero value is a finite-pitch counterexample even when small. A spike narrows under refinement. Test smooth drives of fixed physical duration separately.
