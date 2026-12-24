# An external timing comparison for J0651

[Conference abstract](https://indico.nbi.ku.dk/event/1161/contributions/9128/) · [J. J. Hermes, Copenhagen, July 2019](https://speakerdeck.com/jjhermes/a-0-dot-3-percent-measurement-of-orbital-decay-in-the-12-dot-75-min-wd-plus-wd-j0651-plus-2844) · [Earlier survey limit](ceiling.md)

## Status and source trace

The previous [rate bound](ceiling.json) was run before locating the numerical slides. The following comparison was designed after reading them. The 2019 conference presentation describes the study as approaching submission. It reports almost eight years of monitoring. Treat these numbers as preliminary published-in-slides results. The original observation table, full covariance, acceleration correction and timing likelihood are unavailable in this record. The observations overlap earlier data. Keep the existing survey, earlier timing failures and parity counts unchanged.

I read the values on the original slide images. URLs use zero-based file numbers. The figure axis uses BJD TDB. The signed derivative below is in 10⁻¹² s/s. Retain the graph units and its printed errors. Compare to the annual values only for a rounding check with a 365.25-day Julian year.

| Slide | Quantity |
|---|---|
| [13](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_12.jpg) | Single-lined system. Primary mass 0.261 ± 0.010 and secondary mass 0.509 ± 0.029 solar masses. Primary projected velocity amplitude 617.9 ± 5.8 km/s. Temperatures 16,700 ± 200 and 10,370 ± 360 K. |
| [15](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_14.jpg) | Light-curve primary mass 0.252 ± 0.010, radii 0.03596 ± 0.00091 and 0.01319 ± 0.00033 solar radii, inclination 86.3° ± 1.0°. |
| [16](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_15.jpg) | Eclipse derivative −9.090 ± 0.023, reduced χ² 0.962. Printed point-mass GR −8.34 ± 0.65. Annual eclipse value −0.28688 ± 0.00072 ms/year. |
| [17](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_16.jpg) | Ellipsoidal modulation derivative −9.122 ± 0.070, reduced χ² 1.20. Annual value −0.2879 ± 0.0022 ms/year. |

Use the same circular Keplerian orbit, period fixed by the four early eclipse origins and angular momentum feedback as in [the inertia test](protocol.md). Compare the reported derivative directly to the intrinsic model at zero external correction. If the upper magnitude is below the lower observational edge, report how negative an additive apparent-minus-intrinsic correction would have to be to touch that edge. No motion or timing correction is assumed to be known exactly. The printed point-mass prediction and error characterize the authors' reference. Separately compute our prompt, zero-spin reference from the stated masses, and allow the same profile inertias and range of spin-ups under GR and the quarter-delay law.

## Fixed comparisons

Use the Brown calibration with its existing radius, inclination and projected-velocity cuts. Separately use the updated radii, inclination, primary velocity and secondary mass with either the spectroscopic primary mass or the light-curve primary mass. Both updated choices share other inputs. Keep each box at one and two printed marginal errors. The narrower Brown velocity interval is 616.9 ± 5.0 km/s. The independent archival velocity control is looser. These rectangles ignore unknown correlations. A point satisfying the imposed cuts is a feasibility demonstration and carries no probability. Neither optical mass is fitted to the new derivative.

For each box check each timing reduction separately at one and two printed errors. Keep the signed residuals relative to both, and keep the original eight and eleven eclipse controls. Never multiply likelihoods. Compare with the fixed historical inertia choice of 0.2 per star, the profile inertias, and the 0.07 and 0.205 inertia caps. Retain the 294 and 97 tabulated modes, and separately let the secondary return have arbitrary phase with magnitude ≤1 plus the previous normalization allowance.

Enclose each dimensionless response on 1,024 frequency panels by its endpoint rectangle and second-moment padding. Check against direct complex sums. For each cell, bound each component in absolute value by the largest padded endpoint magnitude in every touched panel. For fixed companion modes substitute the component bounds in the quarter amplitude at both ends of α. Convexity controls every intermediate α. For free phase use the [triangle inequality](protocol.md). Bound each lever and the prompt magnitude from above. Test 8, 16, 32 and 64 subdivisions of each of the two masses and two radii. Reject a cell only for disjoint projected velocity intervals over all allowed inclinations. Count every cell. Each bound includes the entire independent spin-up range.

Separately search near both primary mass edges and the largest compatible secondary mass. Check representative radii including both edges. Choose a spin-up in [0,1] if possible. Recheck the point using the independent direct sums, 96-bit outward rounding and the original signed arrival calculation. Count no upper bound as a witness. An unresolved interval remains open.
