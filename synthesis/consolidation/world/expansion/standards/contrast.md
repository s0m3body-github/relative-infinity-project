# Do the two radial endpoints alone rule out the strong clock trial?

This is a retrospective check after the [13-component comparison](distances.json). Take the lowest and highest redshifts with radial observations in the same file, and their full two-by-two covariance. Do not select an intermediate pair for extra leverage. The endpoints reuse the measurements, so the two tests cannot be combined as independent evidence.

For R = (1+z_high)/(1+z_low), m = p+q, and a constant coordinate acoustic ruler, the predicted ratio r of high to low DH/rd is

    r = R^m E(z_low)/E(z_high)
    R^(m−3/2) ≤ r ≤ R^m.

The bound follows by varying Ωₘ between 0 and 1 in the supplied late matter plus constant term family. The squared E ratio is a fractional linear function with negative derivative. No calibration of H₀, Ωₘ within that range, or positive overall ruler length remains. This argument would need revision for an evolving acoustic pattern, spatially varying clocks, or a different history family.

If the data are X and Y in increasing redshift order, use Y − rX with variance Vyy − 2rVxy + r²Vxx. This contrasts the measured quantities directly. An unknown denominator never receives a Gaussian ratio error. The contrast is zero in expectation for the specified r. Invert the signed 1.96-error condition for the measured ratio interval, then intersect with model support. The smallest squared standardized contrast is zero if Y/X is supported. Otherwise take the closest support endpoint. The supplied cross-covariance is zero and the two readings are positive, so this also minimizes the absolute standardized contrast. With the full survey covariance, Cauchy-Schwarz makes any one squared standardized contrast a lower bound on the squared residual for the entire measured vector for that prediction.

Use this as a necessary condition under the published Gaussian measurement model, with the original 13-reading threshold as a conservative cross-check for fixed predictions using measurement covariance only. The separately calibrated original score also propagates nuisance uncertainty and remains unchanged. Intervals inferred from these endpoints are neither new forecasts nor universal constraints on every proposed computational history.
