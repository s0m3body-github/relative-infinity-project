# Testing every shell radius in the finite calculation

Take the two positive kernels and all measured intervals from the [cross-experiment protocol](transfer.md). Include the 8.95 cm upper result alone, then require all Stanford standard successes, finally all 24 as an adverse case. At Florence use the published transfer and repeat with the nominal apparatus. Preserve the frozen strength first. Ask separately what shared renormalization is necessary if that calibration is released. Treat the published minus nominal contribution in two ways. Keep either the entire difference or only the 7 µrad ellipse offset additive when strength changes. Keep the originally propagated errors fixed. This is a sensitivity test of the calibration.

## Cover the gaps between radii

Use a uniform grid in t = 1/b. Cover 47 mm to 1.024 m with extra knots outside each end. All smaller shells have zero loss in both on-axis calculations. Each loss is a signed sum of integrals of (1/d − t)₊ against positive measures. For Stanford separate the four arms. For Florence separate both faces of each column and the two sampled hardware arms. The absolute-weight sum C(t) is convex, including terms integrated analytically over an annulus.

For an interval i to i+1, the chord error of each positive term lies between zero and the smaller of θ Dᵢ and (1−θ) Dᵢ₊₁ at fractional position θ. This follows by extending the neighboring two secants. D is the second difference at a knot. Thus the absolute error for the signed sum is at most (Dᵢ + Dᵢ₊₁)/4 for C, by the harmonic versus arithmetic mean inequality. Use a further numerical allowance and check the convexity defect. Repeat with a different spatial and time mesh. The interpolation argument is exact for each finite quadrature in real arithmetic. Differences between quadratures and floating-point checks are numerical diagnostics.

## A checkable inequality

Let p(b) be the vector of gravity phases per unit strength and y ± e the observed intervals after fixed offsets. For every nonnegative combination of shells with total strength A and every vector u,

    u·y − |u|·e ≤ u·prediction ≤ A max_b u·p(b).

Find weights by linear programming. Independently evaluate both sides using those weights, guarding the right side by the chord error. Retain the nonzero weights and radii, signed residuals, slack and mesh comparison. If the numerator exceeds a positive upper bound on the denominator, even an arbitrary positive mixture at A = 1 is excluded in the specified calculation. Independently test one radius at any common positive strength by intersecting the necessary inequalities on each interval. A nonempty enclosure alone proves no solution.

The hard radius cutoff bounds the class. No strength inferred from the atom data is an independent calibration. Changing the calibration mechanism itself would require a separate calculation for the torsion balance.
