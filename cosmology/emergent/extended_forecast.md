# Extended clock predictions before the new comparisons

24 December 2026 · Starting revision 313cdf0cf65c59e3d3b61c8dbbf178354a13b30c

The author submitted the following tests while the original joint replay and the independent bare pulse cross-check were in progress. This record precedes new calculations in response to that message. The [form factor](moment_response.md), the [two fourth-order coefficients](moment_response_results.json) and the [slow pulse formula](derivative_forecast.md) already exist in the project. The reported spatial peaks through 32×, the earlier direct moment check, and some original-pair pulse and replay data were already known. Keep those as cross-checks. Use fixed charge, fixed centre, no scalar feedback unless specified, and B minus A for susceptibility. The historical pulse sign is A minus B.

## Spatial cancellation

For the bare solitary wave, with \(z=k/(2\sin a)\), the author obtains independently
\[
 {\cal S}_a=2\pi k\cosh(az)/\sinh(\pi z),\qquad
 \chi_a(0,k)=\partial_a{\cal S}_a/(4\cos a)
\]
at unit mass with k fixed. The original angles are 0.60 and 0.85. Freeze the supplied nonzero crossing \(k=0.570295894584\), wavelength 11.0174128323 and common fractional susceptibility 1.232110537. The proposed signed response values are

| k | B minus A |
|---:|---:|
| 0.01 | −0.000047320 |
| 0.10 | −0.004508816 |
| 0.20 | −0.015491891 |
| 0.30 | −0.026419429 |
| 0.50 | −0.018221917 |
| 0.570295895 | zero to quoted precision |
| 0.60 | +0.010320352 |
| 0.75 | +0.083716626 |
| 1.00 | +0.253348382 |
| 2.00 | +0.590209881 |

Reconstruct signed equilibrium histories from the original field with the full linear susceptibility about the instantaneous central mass and the local gradient law, without fitted coefficients. Test whether spectral contributions of opposite signs explain the reversal. The author extrapolates **+0.15908 ppm at 64×** from the rounded equilibrium peaks at 16× and 32×. Retain the peak, its cycle and common windows including slow cycles 38 and 136 and original cycle 14.

## A second direction for the matched pair

Use 0.60 and the supplied decimal 1.29877495384. Keep the rounded angle and ratio separate from a refined mathematical zero. The author's signed static fourth coefficients are −3.3576523081 and −0.5972335275, difference +2.7604187805. The previous temporal coefficient is **+39.02501904** with the same ordering. Near the origin the proposed quartic term is
\[
 (\nu^2-k^2)(39.02501904\,\nu^2-2.7604187805\,k^2).
\]
Test **\(\nu/k=0.2659597554\)** before changing digits. If both lower orders cancel, halving k and frequency should suppress the discrepancy by a factor approaching **64**. Keep the exact coordinate direction, static and detuned controls, finite precision and the residual quadratic term.

## Closed pulses, preparation and feedback

For a smooth, slow, homogeneous pulse, \(m=e^\sigma\), the proposed accumulated time difference B minus A is \(-\Delta K\int e^{-\sigma}\dot\sigma^2dt\). For \(\sigma=A f(t/T)\) its leading magnitude is \(|\Delta K|A^2\int_0^1(f')^2du/T\). Halving amplitude should divide by four, doubling duration should divide by two, and shapes matched in integrated squared derivative should agree to leading order. Repeat for the equal-K pair. The leading term should disappear, possibly leaving \(A^2/T^3\) and a factor eight at doubled duration. Preserve oscillations and separate endpoints from recovery averages. The existing additive pulse uses \(m=1+Bf\). The log pulse adds the second-order mass term \(B^2f^2/2\).

Test a smooth incoming coordinate wave on ordinary initial matter with exponentially small tails in the disturbed region. Compare exact transformed profiles, ordinary launches, a gradual drive and autonomous prehistory where possible. Retain the previous abrupt-launch failure. Check the effective metric \(ds^2=m^2(dt^2-dx^2)\), curvature sign and the scale separation required for a local clock limit.

At \(c_s^2=1/2\) retain the gapped dispersion. Separate bare response, change due to the stationary self-field, and outgoing backreaction. Reduce the gap as well as wavenumber and frequency, stating which static strength is held fixed. Vary composition, coupling and wavelength. A finite-wavelength discrepancy alone cannot settle the joint limit. Independently positioned objects require a specified support or travelling preparation.
