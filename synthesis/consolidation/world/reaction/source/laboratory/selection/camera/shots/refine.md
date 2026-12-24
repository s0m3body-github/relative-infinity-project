# Resolve the distant-delay phase before interpreting a camera imbalance

[First finite-camera calculation](windows.md) · [Distant-delay variance ratio](refit.md)

The original velocity grid has spacing 2/density mm/s. At 60 recoils and +100 µs the slow modulation advances by about 6 radians in a single 0.125 mm/s step. This aliases the rapidly oscillating signal. The earlier coarse result remains flagged. Its fine and coarse grids also sampled different trajectories.

Here fix the three detection choices and every fine-grid mean d and zero-delay contrast C from the archived finite camera. Those two numbers preserve the relative weight of missed and scattered atoms. If a new grid gives intended amplitude A at zero delay, express the constant port intensities in its units as (d, 1−d) A/C. Only the relative signal variation with delay and its numerical bounds change. Compare densities 32, 64 and 128 with 192, 192 and 384 pulse slices and 64, 64 and 128 centre subdivisions respectively. Keep the same 0.005 and 0.01 checks on the final pair, and flag changes over 0.0001 in the tighter variance tail bound. These are grid sensitivities. The finite-path and imaging assumptions still apply.

## A sharper upper tail for the four 60-recoil wings

If the ratio of extreme variances is at least R, an ordered pair exceeds R. Condition on the phases. For each possible numerator i, increase its noncentrality to λᵢ = 20 (κ rᵢ/0.020)² with the same radius and gain bound as before. Drop the denominator's noncentrality to zero. This change can only increase the chance of exceeding R since each added pair of degrees of freedom in the Poisson mixture adds a nonnegative independent draw. Independent Gaussian errors across shots and delays with common w ≥ 0.020 are still required. Each ratio is bounded by the survival probability of a noncentral F with 19,19 degrees of freedom and noncentrality λᵢ. Sum over the three potential denominators for each numerator. Retain the smaller of this bound and the earlier whole-sample mixture bound at each setting. Neither accounts for post-selection of the statistic.
