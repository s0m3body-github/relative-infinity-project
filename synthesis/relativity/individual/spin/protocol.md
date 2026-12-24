# Can unknown spin work hide the timing difference in J0651?

Retain the [fixed-quarter test](../README.md#j0651--preserve-the-harder-calibration), one return from each star, profile 577 on the primary, the same secondary, and both inertia factors 0.2. No decay, calibration or error bar is changed. The spin variable describes the fraction of secular synchronous spin work. The surface fit has its own instantaneous Roche assumption.

Let G be the positive magnitude of the prompt rate at zero spin work, p the power fraction after the return and f the full spin feedback. The two magnitudes are G/(1−sf) and pG/(1−sf) for 0 ≤ s ≤ 1. At one shared s their difference is (1−p)G/(1−sf). For an observer who lacks an independent s, the signed distance from the slow end of the prompt range to the fast end of the delayed range is

$$
d = G\left(1-\frac{p}{1-f}\right).
$$

Positive d leaves a gap. Negative d gives an overlap of width −d. Equality at a magnitude U requires s = (1−G/U)/f for prompt and (1−pG/U)/f for delayed. These are **different** nuisance values. Neither a shared prediction at the same spin work nor a measurement of spin follows from them.

In a circular orbit with q = K₁/K₂ and fractional radii r₁ and r₂, f = 0.6 [(1+1/q)r₁² + (1+q)r₂²]. The existing stellar transfer gives p from those same three quantities, the fixed storage fraction and the two dimensionless returns. Thus the sign test is independent of the overall orbital scale. It is also independent of inclination at fixed ratios. The magnitude G and the constraints from the real timing band still require the physical scale.

## Search and adverse checks

1. Preserve all ten named fits, 800 archived orbit-resampled draws and both velocity calibrations. Score the signed gap, the measured interval, the optical cuts and the eight later and eleven adverse arrivals separately. The resampled draws remain conditional sensitivity checks. Retain the original material and full-spectrum controls. Repeat the existing regression tests including both preparation fingerprints.
2. Seek two allowed states with exactly the same masses, inclination, primary radius and both velocities. Change only the secondary radius between 0.0123 and 0.0161 solar radii, inside both original two-error boxes. Use 12 scrambled Sobol blocks of 16,384 four-dimensional locations, seeds 221240–221251. Require one common spin value at which both states and both rate formulas pass the survey. Separately ask for a strictly positive gap at one radius and an overlap containing the measured central rate at the other. Rank by the smallest of the three strict timing margins in units of 10⁻¹² s/s. Retain sampled failures and check the winning two states with outward interval arithmetic. This is a timing-selected feasibility test.
3. Challenge the examples against the actual 690-exposure optical data. Fix both speeds, inclination and radii at each example. Fit only light fractions, the three epoch offsets, secondary delay and linear terms, with the original velocity error and block calibration. Report the excess weighted residual against the unconstrained fit on identical data. Check five and seven pixels, both brightness prescriptions, alternate time header, inclusive mask, comparison ensemble and denser integration. This step tests whether the independent rectangular input cuts conceal correlated constraints from the eclipse shapes. No probability threshold or new observational pass is assigned.
