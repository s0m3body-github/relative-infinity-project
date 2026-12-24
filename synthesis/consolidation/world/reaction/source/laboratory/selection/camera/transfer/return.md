# Do the same atoms survive the return?

[Full pulse paths](ladder.md) · [Independent peaks](protocol.md)

For a fixed pulse sequence let X be the product of the intended full-transfer and waiting-arm survival probabilities on each link from 1 to n/2−1, once per link. Normalize the incident ensemble by the selector, the central mirror probability and the phase-averaged two-port response of the two half pulses. This is the distribution w of atoms counted by the two-recoil model. The same atom experiences the same conditions twice on each additional link. The calculated count after dividing out spontaneous loss is therefore

    E_w X² = (E_w X)² + Var_w X.

This is an exact re-expression of the simulated count. The mean here carries the central mirror, waiting-arm and analyzer weights. It generally differs from the ratio in the one-way exposure. The mean alone cannot predict a repeated selection. The variance term increases the surviving count because the same velocities are favoured twice.

Hold the two marginal distributions of X fixed. If the second selection were independent of the first on this weighted ensemble, the count factor would be (E_w X)². A mixture with repeat probability ρ gives (E_w X)² + ρ Var_w X. For the most adverse possible association, pair the first distribution in increasing quantile order with the second in decreasing order. For a ≤ b and c ≤ d the cost ac+bd is at least ad+bc. Exchanging pairs in this way proves the minimum. Integrate exactly over the combined quantile breaks including unequal weights. The largest value is the original repeated count. These are mathematical checks. A physical disturbance can alter the marginals, velocities or phases. Independent redrawing does not specify the momentum source, conserve local energy or establish coherence.

Apply the same measured loss factors at 55, 75 and 95, normalize to two recoils, retain all six incident spreads and five optical conventions. Compare counts to the original two errors, then repeat with the 0.5% extraction allowance on each count. Keep the 90-recoil record out of the first intersection of intervals for a common ρ at 16, 30 and 60. Predict the range at 90 before intersecting it separately. The three earlier readings have already been examined in this research. Treat a feasible interval as an inverse diagnosis. The opposite-quantile bound allows a different association at each order. No timing or contrast passes follow from count feasibility.

Reuse the exact parent hashes in the [original comparison](ladder_results.json). Check each static count against that archive to 10⁻¹¹. Keep all earlier physical and numerical discrepancies. Score this sensitivity separately from the registered simulator.
