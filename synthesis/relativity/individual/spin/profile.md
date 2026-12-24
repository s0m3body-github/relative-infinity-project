# Direct search for the smallest optical cost of a timing overlap

The [fixed-geometry trial](light.json) found large light-curve costs. Its example maximized three timing margins. This follow-up instead minimizes the measured Gemini optical residual with physical feasibility constraints. It is an inverse fit informed by the measured survey, with the original 0.25, 0.2 and 577 assumptions frozen.

Use positive decay magnitudes in units of 10⁻¹² s/s. Write [L,H] for the measured survey band, G for the prompt magnitude at zero spin work, p for the power ratio and U = pG/(1−f). Keep the mass, radius, inclination and both primary velocity cuts of the [two-radius study](protocol.md). Require pH ≥ L, G ≤ H and U ≥ L. These are necessary and sufficient for some one common spin work to put both predictions in the band, since the prompt magnitude must lie in the intersection of [G,G/(1−f)] and [L/p,H].

* **Shared** imposes those three constraints alone.
* **Overlap** also requires U ≥ G, so an exact decay in the survey band can be shared by the two ranges after fitting spin work separately.
* **Central** requires G ≤ the survey centre ≤ U. This is the strongest version of the overlap question.

For each objective run two distinct starts, the archived unconstrained light fit and the larger-radius interval example. Vary all eclipse parameters including both velocities. Use the same signed primary velocity constraint, finite shutters, exposures and block error scales for each comparison. The [calibrations](calibrations.jsonl) are the ten earlier training records with the same full exposures. Check the original weighted cost before optimizing. Use the two apertures, both brightness prescriptions and all five instrument settings. Record the signed residuals and boundary slacks. Work slightly inside the constraints and verify the resulting physical states by independent 96-bit interval evaluation. The achieved excess χ² omits optimization penalties. It gives an upper bound on the minimum cost of a feasible example. A poor value, optimizer failure or absence of examples provides no global exclusion or probability. Multiple starting points are a local sensitivity test.
