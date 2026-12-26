# How Extended Clocks Measure Spacetime

## Notes for independent mathematical review

[Illustrated article](extended-clocks/README.md) · [Manuscript](extended_clocks.md) · [Local analytic proof](analytic_response.md) · [Exact profiles and identities](moment_response.md) · [Frozen tests](extended_forecast.md) · [Reproduction ledger](runs.md)

**Claim under review.** Start with [classical conformal covariance](extended_clocks.md#1-which-time-does-the-instrument-measure). The classical unit-mass Thirring matter equation in the supplied metric gives the positive prescribed mass in flat coordinates. A calibrated central phase reading has a tidal rate coefficient $K$. For any two distinct bare solitary waves with exactly equal $K$ the even, decaying, fixed-charge linear susceptibility has a second local branch of zeros with $0<\nu/k<1$ near the origin. Its [fourth-order sign proof](clock_fourth.md) is computer assisted. The claim is independent of the reciprocal cosmological histories.

### A short route through the proof

1. Differentiate the [stationary transform](moment_response.md) at fixed physical k. With $Q=4a,\ \omega=\cos a$, verify the $1/(4\cos a)$ normalization of the stationary susceptibility and $K=(\partial_a I_2)/(8\cos a)$. Check which signs change under exchange of the clocks.
2. Reconstruct the four forced rows in [the analytic appendix](analytic_response.md) from the two complex evolution equations. In particular check that the port-sum measurement uses the **time derivative** of the imaginary variation. The constant phase mode cannot be divided by zero frequency.
3. At zero frequency verify the half-line flux constraint and both remaining freedoms. The centre condition excludes translation through $B'(0)>0$. The derivative of the integrated charge fixes the phase coefficient through $dQ/d\omega=-4/\sin a$. Verify bounded continuation in the weighted spaces and that the multiplier disappears for a physical drive.
4. Check the even transformed solution on the matter characteristic. With $u=\nu^2,v=k^2$, analyticity and uniqueness imply divisibility of the difference by $u-v$. After exact matching the quotient starts at $Au-\Delta Jv$. The [original appendix](analytic_response.md#4-the-second-curve-and-all-its-truncations) calls the pair coefficients $T,J$. The new calculation uses $T,J$ for each clock and $A=\Delta T$.
5. Reconstruct the [projection](clock_fourth.md#1-remove-the-unknown-fourth-order-profile). In particular check the sign of the charge tangent, the zero constant term of the upper boundary polynomial in §2 and the subtraction for the shifted logarithmic moment in §3. Compare each single coefficient with the original four-row recursion and the signed differences with the [complex sidebands](clock_fourth_checks.md#how-the-dynamic-cross-check-works).
6. [Reproduce both derivative inequalities](clock_fourth.md#5-rational-certificate-for-both-inequalities) on the full angle interval. Verify the integrated error on the log kernel and its derivative separately. Multiplication by the common negative $K$ reverses both inequalities. The conclusion $0<\Delta J<A$ makes the second root simple. Check the implicit function argument and remainder $O(k^{2n+6})$ when the branch is truncated after $k^{2n}$. Equality of the leading order requires a nonzero omitted coefficient.

### Additional stationary theorem for review

Read [the derivative identity and classification](clock_mechanics.md) independently of the dynamic analyticity proof. Check the normalization of I₂ versus EB, the integration constant when recovering B, and the singular endpoint at zero charge. For the finite-range comparison verify the strip of analyticity, hold physical L fixed, and distinguish the spatial weight of a force gradient from the same spatial weight in the clock perturbation. Confirm the strict concavity and two-angle argument analytically. The [second tangent solve](moment_tangent_results.json) differentiates charge on the unforced family, whereas the first changes the imposed field at fixed charge. The [initial numerical failures](moment_link_first.txt) remain part of the record. The result requires no gravitational interpretation or extrapolation to a moving apparatus.

For the [charge perturbation theorem](extended_clocks.md#32-a-preparation-limit-for-every-distinct-matched-pair), check the interval of h, the factor of four and the endpoint limits. A finite difference using the rounded input is a separate check from the implicit exact match. Verify joint regularity in a compact neighbourhood of the two charges for the order estimates. The reported crossover is a magnitude equality. The sign of the shift determines whether the two terms cancel. Retain the [original precision failure](charge_shift_first.txt) and the [independent derivative](turn_review_results.json).

### Independent attempts to disprove the example

| Challenge | Evidence to compare | What would narrow the claim |
|---|---|---|
| Locate a missed kernel vector or an accumulation of poles at zero | [Constrained inverse](analytic_response.md#2-bounded-inverse-at-zero) | Invalidate the analytic branch argument for the chosen class |
| Recompute the coefficient without a fitted slope | [Rational moments](clock_bounds.py) and [polylogarithms](clock_fourth.py) | A counterexample to either normalized derivative inequality would invalidate this global sign argument |
| Excite a second frequency or substitute the force reading | [Two-tone and fixed-range controls](clock_bounds_results.json) | A large RMS change at fixed pair verifies tuning dependence. A wrong-probe match would weaken discrimination at that range |
| Perturb the matching inputs | [Printed and refined coefficients](scale_findings.md#1-predicting-where-the-clocks-agree) and [withheld directions](clock_path_order_results.json) | Fixed rounding can reintroduce a lower order |
| Replace forced solutions by initial-value experiments | [Preparation and radiation controls](extended_controls.md) and [signed histories](common_findings.md) | Failure of broadband collapse limits a claim about actual released clocks |

The sufficient neighbourhood depends on an inverse norm. Its largest admissible radius remains open. The sign proof controls the coefficients at zero. It gives no continuation through a continuum threshold, nonlinear stability or universal convergence for arbitrary preparation. The [supplied numerical comparison](clock_fourth_checks.md#the-exact-pair-and-the-supplied-checks) covers specific points using different variables and an extrapolation. It predates the global sign proof.
