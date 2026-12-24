# How Extended Clocks Measure Spacetime

## Notes for independent mathematical review

[Illustrated article](extended-clocks/README.md) · [Manuscript](extended_clocks.md) · [Local analytic proof](analytic_response.md) · [Exact profiles and identities](moment_response.md) · [Frozen tests](extended_forecast.md) · [Reproduction ledger](runs.md)

**Claim under review.** On the infinite line take a centred massive Thirring solitary wave, prescribed positive mass, unit propagation speed and unit cubic strength. The instrument reads the negative phase rate of the port sum at its symmetry centre, divided by its undisturbed rate. The even, fixed-charge, spatially decaying forced susceptibility has a local analytic expansion in squared frequency and squared wavenumber. Its first differential coefficient is determined by the stationary source. Two exactly matched charges can admit a second local branch of zeros under explicit nondegeneracy assumptions. All claims about cosmological preparations and reciprocal fields can be removed from this review.

### A short route through the proof

1. Differentiate the [stationary transform](moment_response.md) at fixed physical k. With $Q=4a,\ \omega=\cos a$, verify the $1/(4\cos a)$ normalization of the stationary susceptibility and $K=(\partial_a I_2)/(8\cos a)$. Check which signs change under exchange of the clocks.
2. Reconstruct the four forced rows in [the analytic appendix](analytic_response.md) from the two complex evolution equations. In particular check that the port-sum measurement uses the **time derivative** of the imaginary variation. The constant phase mode cannot be divided by zero frequency.
3. At zero frequency verify the half-line flux constraint and both remaining freedoms. The centre condition excludes translation through $B'(0)>0$. The derivative of the integrated charge fixes the phase coefficient through $dQ/d\omega=-4/\sin a$. Verify bounded continuation in the weighted spaces and that the multiplier disappears for a physical drive.
4. Check the even transformed solution on the matter characteristic. With $u=\nu^2,v=k^2$, analyticity and uniqueness imply divisibility of the difference by $u-v$. After exact K matching the quotient starts at $Tu-Jv$. Require $T\ne0,\ J/T>0,\ J/T\ne1$. Check the implicit function argument and the remainder $O(k^{2n+6})$ when the branch is truncated after $k^{2n}$. A nonzero omitted coefficient is needed for equality of the leading order.

### Additional stationary theorem for review

Read [the derivative identity and classification](clock_mechanics.md) independently of the dynamic analyticity proof. Check the normalization of I₂ versus EB, the integration constant when recovering B, and the singular endpoint at zero charge. For the finite-range comparison verify the strip of analyticity, hold physical L fixed, and distinguish the spatial weight of a force gradient from the same spatial weight in the clock perturbation. Confirm the strict concavity and two-angle argument analytically. The [second tangent solve](moment_tangent_results.json) differentiates charge on the unforced family, whereas the first changes the imposed field at fixed charge. The [initial numerical failures](moment_link_first.txt) remain part of the record. The result requires no gravitational interpretation or extrapolation to a moving apparatus.

For the [charge perturbation theorem](extended_clocks.md#32-a-preparation-limit-for-every-distinct-matched-pair), check the interval of h, the factor of four and the endpoint limits. A finite difference using the rounded input is a separate check from the implicit exact match. Verify joint regularity in a compact neighbourhood of the two charges for the order estimates. The reported crossover is a magnitude equality. The sign of the shift determines whether the two terms cancel. Retain the [original precision failure](charge_shift_first.txt) and the [independent derivative](turn_review_results.json).

### Independent attempts to disprove the example

| Challenge | Evidence to compare | What would narrow the claim |
|---|---|---|
| Locate a missed kernel vector or an accumulation of poles at zero | [Constrained inverse](analytic_response.md#2-bounded-inverse-at-zero) | Invalidate the analytic branch argument for the chosen class |
| Recompute T independently of the fitted slope | [Frequency convention](frequency.md) and [precision inputs](clock_digits_results.json) | A change of sign of $J/T$ would exclude the second real branch for this pair |
| Perturb the matching inputs | [Printed and refined coefficients](scale_findings.md#1-predicting-where-the-clocks-agree) and [withheld directions](clock_path_order_results.json) | Fixed rounding can reintroduce a lower order |
| Replace forced solutions by initial-value experiments | [Preparation and radiation controls](extended_controls.md) and [signed histories](common_findings.md) | Failure of broadband collapse limits a claim about actual released clocks |

The sufficient neighbourhood depends on an inverse norm. Its largest admissible radius and rigorous enclosures of the numerical fourth coefficients remain open. No continuation through a continuum threshold, nonlinear stability or universal convergence for arbitrary preparation is assumed. The numerical examples test those parts of the argument accessible to computation. They do not certify every analytic hypothesis. No external review or peer acceptance is implied.
