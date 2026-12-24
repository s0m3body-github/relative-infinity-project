# Arbitrary precision in the clock response

[Predictions](scale_forecast.md) · [Earlier bordered solve](moment_response.md)

Use the infinite-line bare profile and an independent initial-value solver for the four real amplitudes of the centred forced linear problem. At nonzero frequency the two odd components vanish at each end of the half interval. Charge conservation follows from the continuity equation in the infinite-line limit. Solve for both even components at the centre by shooting two homogeneous solutions and one particular solution. Compare against the exact null drive, the independent static transform and the archived finite spectral grid. Restrict frequencies to the gap.

With \(z=\exp(-x\sin a)\), \(D=1+2z^2\cos a+z^4\), the real and imaginary components have numerators \(2\sin a\cos(a/2)z(1+z^2)\) and \(2\sin a\sin(a/2)z(1-z^2)\) over D. On each step use \(w=1-z/z_{\rm left}\). Multiplying by \(D^2\) gives a first-order polynomial system, with derivative prefactor \(\sin a(1-w)D^2\). Expand in w and evaluate at 1/2. Keep the assigned precision, order and number of halvings separate. This refines truncation and arithmetic together, with extra one-factor checks. Differences between runs are empirical estimates.

Use the supplied decimals for the two path coefficients, distinguish the rounded and implicitly matched angles and retain B minus A. Estimate the local root from three samples around the curved forecast using quadratic interpolation of slope as a function of response. Refine the coefficients by extrapolating these roots in squared k. This secondary estimate has no role in the supplied path tests.

For the matched central event take \(\sigma_t=A(\cos kt-1)\) and \(\sigma_x=A(1-\cos kx)\). Both have m = 1 and R = 2Ak² there. Use forced, even, linear solutions without arbitrary free modes. The difference of the two B-minus-A contrasts is the sum of the signed temporal and ordinary spatial cosine responses. Its leading quartic coefficient is the sum of the two fourth coefficients. This test does not infer a finite-amplitude extension.
