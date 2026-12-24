# Additional slow-pulse prediction from the central time coordinate

This is a deduction after the older 128 and 512 pulse records and the first coefficient checks, before the intervening and slower duration runs. The author's original alternatives are retained in [the frozen record](moment_forecast.md).

For a smooth, sufficiently slow prescribed mass, choose a local symmetric reparametrization with \(U'(p)=m(p,0)\), \(V'(q)=m(q,0)\) and equal primitives. The transformed log mass of a general even background is
\[
 \tilde\sigma=\sigma(t,x)-[\sigma(t+x,0)+\sigma(t-x,0)]/2.
\]
At the centre the first derivatives vanish, the mass is one, \(dT/dt=m(t,0)\), and \(\partial_X^2\tilde\sigma=(\sigma_{xx}-\sigma_{tt})/m^2\). The leading static response there, transformed back to rates in the lab and normalized by unit-mass frequencies, predicts
\[
 y_B-y_A\simeq\Delta K(\sigma_{xx}-\sigma_{tt})/m.
\]
This step assumes a sufficiently localized gradient expansion with negligible free excitation. It is exact for the zero-residual transformed solution. Effective fractional ratios relative to a common evolving rate have another division by m.

For a spatially uniform pulse with quiet ends and **the old pulse sign A minus B**, the leading accumulated difference is
\[
 F_{\rm der}\simeq\Delta K\int\frac{\ddot\sigma}{m}\,dt
 =\Delta K\int\frac{\dot\sigma^2}{m}\,dt .
\]
Thus for \(m=1+B f(t/T)\) the sign-even part at slow rates should approach **positive**
\[
 F_{\rm even}\simeq +\Delta K\,B^2\,J_f/T,\qquad
 J_f=\int_0^1(f')^2 du.
\]
For \(f=\sin^2(\pi u)\cos(4\pi u)\), \(J_f=13\pi^2/4\). For \(f=\sin^2(\pi u)\), \(J_f=\pi^2/2\). In the bare homogeneous branch there is no static quadratic term in the normalized difference at fixed charge. Test the magnitude without fitting at both pulse areas. Keep turn-off and post-drive values separate. A nonzero after-drive slope or free excitation can spoil this approximation even if the response during slow forcing follows it. The dressed branch has a separate static contribution.
