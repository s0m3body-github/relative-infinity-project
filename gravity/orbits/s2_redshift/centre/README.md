# Can one static field predict both the S2 orbit and the radio signal?

[Completed results and limitations](results.md) · [Offline verification](results.md#audit)

[Six scheduled studies and collection](runs.md) · [Radio protocol](radio.md) · [Local storage experiment](field.md)

Protocol frozen on 16 December 2026. [Published stellar data and original calibration](../README.md) · [Earlier joint protocol](../joint.md) · [Numerical discrepancy](repair.md) · [Project field law](../../../../foundations/five_dimensional_model/clock_and_fall/README.md)

## Objective state and motion

Use one quiescent spherical source with mass length q, no incoming waves and zero spin. In the static reciprocal link model neighbouring regions exchange the difference of log clock rates times conductance. In an empty layer the resistance is the difference of reciprocal isotropic radii. Constant flux q from the interior to the unloaded outer boundary at infinity gives u = q/r. The exactly composable law uses local clock rate f = exp(−u) and ruler factor h = exp(u). These functions also set the coordinate light speed cf/h. This is the stationary sector. The motion of the source, production of its monopole, nonlinear radiation and the material derivation of the ruler remain open. No dark interior or photon law follows from the S2 fit alone.

Assume universal material proper rate $W=\sqrt{f^2-h^2 v^2/c^2}$ and extremize the accumulated free material phase, with Lagrangian $-mc^2 W$. Time is that of an asymptotically stationary observer. Write $A=-d\log f/du$, $B=d\log h/du$. Momentum per mass is $h^2\mathbf v/W$, conserved energy per mass is $c^2 f^2/W$. Differentiation gives

$$
\ddot{\mathbf r}=\frac{GM}{r^3}
\left[-(A f^2/h^2+Bv^2/c^2)\mathbf r+
2(A+B)(\mathbf r\cdot\mathbf v)\mathbf v/c^2\right].
$$

For the exponential law A = B = 1. Its weak expansion agrees with the previous first post-Newtonian acceleration. The integrator uses the full expression. The independent spherical GR reference uses isotropic $f=(1-u/2)/(1+u/2)$ and $h=(1+u/2)^2$. Also test the [single reciprocal transfer](../../../compact_binary/strong_fall/derivation.md) with the GR clock and h = 1/f. Deliberate alterations set h = 1 with the exponential clock, or f = exp(−u−u²/2) with the exponential ruler. Each keeps Newtonian normalization. Do not select any of them by the late measurements. These are hypotheses about propagation and material motion in the specified exterior. A successful fit does not derive this phase law from a microscopic update.

## One observation calculation

Use the original eight osculating parameters at epoch 2000 and six frame and velocity coefficients. Integrate both ways, positive z receding. For S2's direct weak ray integrate the first term of h/f along a straight line to a distant observer. The excess path, up to a constant absorbed in epoch, is $-\ell\log[(r-z)/(1000\,{\rm AU})]$ with $\ell=q(1+B(0))$. Include z and this excess in four iterations for the emission time. The transverse direction follows by differentiating the path with respect to observer position, multiplying the original angles by $1+\ell/(r-z)$. The arrival-time derivative gives
$1+z_{\rm spec}=[1+(v_z+\ell(v_z-\dot r)/(r-z))/c]/W$.
Use the published velocity convention $cz_{\rm spec}$ and the same offsets as before. This weak ray drops finite-distance corrections, secondary images and higher order bending. It is not suitable for radio rays that turn near the compact source. In the omitted-clock control set W to one only in the spectral mapping. The straight control uses the previous Rømer-only signal and additive leading clock shift. Both keep exponential dynamics and independently refit the early orbit.

## Frozen decisions

Fit only the pre-2018 40 position pairs and 96 spectra from [Do et al.](https://authors.library.caltech.edu/records/sgk8r-c8d85). Retain the 19 spectra and five position pairs for scoring. Keep the separately flagged sixth position, sky correlations and all eight maser frames under the earlier protocol. Both primary laws get 2,048 nonlinear resamples each on the primary, 768 on the correlated data, and 256 per sensitivity. Each mutation gets 1,024 primary resamples. Same indexed normals per matching dimension and block, separate early fits per branch. No draw is an additional physical measurement.

Preserve each signed error, prediction minus measured, orbit and angular scale. Estimate the covariance on the first half and the Monte Carlo tail on the second half with plus-one correction. Require all fits resolved, identical data, pairwise nominal ranges at most 0.1 mas and 0.1 km/s, and primary joint upper tail at least 0.05. Also report both margins and every adverse calibration. No substitution into the older simulator cases. Each trajectory gives $\theta_g=GM/(Dc^2)$. The critical diameter is $2\theta_g\min[(h/f)/u]$ in the spherical dark-interior model. It must not be equated to an emitted brightness diameter. Preserve both [EHT inference intervals](../../../compact_binary/strong_fall/README.md) and their different priors.
