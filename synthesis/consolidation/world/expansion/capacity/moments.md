# Recovering clock comparisons at fixed resolution

The [earlier grid](grid_results.json) conserved demand but its cell averages changed 78 of 888 optical/Cs decisions at n = 128. For example, in the primary coexpanding control (111), the physical response is exactly zero. Even there the stationary mesh at zero offset gave g = −2.4894953 × 10⁻⁶, outside the accepted optical range. This is a retrospective repair. Freeze the same geometries, observations, derivative, response bits, uncertainties and numerical counterexamples.

## What extra information is needed?

Give each cell the Legendre coefficients through degree L of the line density in grid coordinates and its instantaneous derivative at fixed y. Degree zero uses only the mean and mean rate. Degree one adds where the demand sits within the cell. Compute the inputs for both translated profiles directly by Gauss integration of their specified initial shapes and local velocity. This additional information is unavailable from a single mean in general. There is no adjustment to the supply, the transported demands or their sharing rule.

Evaluate two choices. Use the whole cell, or track the two support edges and restrict each line integral to the common occupied segment in the cell. The latter requires knowing where each pattern ends. In each segment the density and its rate are polynomials of degree at most 2k. A common segment of zero length contributes zero. Project the **instantaneous rate field** and density separately. The exact product vanishes at a moving support edge, so no additional endpoint term enters the integrated rate. At finite degree this estimates the continuum derivative directly. It need not equal the derivative of an approximate moving partition.

In y coordinates write f = b q(by−c), b = a^(m−β) and c = X₀a^(δ−β). The derivative with respect to ln a is (m−β)f + b q′(by−c)[(m−β)by − (δ−β)c]. Use orthonormal Legendre coefficients, including the normalization on each physical integration segment in y. Compute the squared norm left after projection as total squared norm minus the sum of squared coefficients. The required quadrature order integrates the squared polynomials and each projected coefficient. There is no transfer of the analytic pair overlap or its slope into this estimator.

## Error and decision

For the cross integral, the projection error is bounded by the product of the two residual norms. For the derivative, apply that argument first to the rate of A with B and then to A with the rate of B. For two products with absolute errors e and d, propagate |x|d + |y|e + ed. Apply the prefactor D/(2ca^(3m)) and its derivative to the three lines. Record any raw negative loss. Project the estimated loss onto the physical range [0,1/2], which cannot increase its distance from the true loss. Keep the separately estimated derivative. If estimated loss, slope and their input errors are F, g, e_F and e_D (error in dF/d ln a), an absolute error bound for g is

    (e_D + |g| e_F) / max(1/2, 1 − F − e_F).

This is a real-arithmetic bound for the prescribed profiles. Carry a separate 10⁻¹¹ numerical allowance and test it against every analytic value. This allowance is a numerical check, not an interval proof of machine arithmetic. Preserve the earlier upwind errors. The new comparison evaluates the exact transported demand and does not correct a numerically smeared input.

Compare degree 0, 1, 2, 4 and 2k on the same fixed and comoving meshes. Use every scale for the error tests. At a = 1 score the pre-existing microwave central optical (010) and cavity (011) decisions. Each signed interval must lie fully inside or strictly outside its measurement band to decide. Report trials with overlapping cutoffs separately. Retain the first degree that resolves both and every unresolved case. Flag a changed degree-zero baseline on whole cells, a violated bound, a definite wrong decision, or an error above 10⁻¹¹ on the common segment at degree 2k. Keep the original individual failures even if the new estimate agrees.
