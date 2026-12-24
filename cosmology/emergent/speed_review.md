# Pressure correction, moving measurements and clock curvature

This diagnostic follows the [frozen forecast](speed_forecast.md) and [first five speeds](scalar_speed.md). It retains all previous records. It tests smaller signed boosts, closer spatial steps, independent frozen clock profiles in the original spatial field and composition curvature.

## Motion

At the predicted speed, repeat the signed momentum calculation with 0.0025 and 0.00125. Combine with the three original step sizes, using two successive order-six estimates and extrapolating in even powers. Test all ten charges and the two co-moving pairs at length 384 and 768. Repeat for three loads. Compare with the predicted pressure residual and with the original velocity estimates. Keep truncation and sampled precision visible. For the primary gradient at length 384 retain both signs, both slopes and both centroids including and excluding incident energy. Add 192 and 384 cells per unit. Test mesh and slope sensitivities and the two successive second-order intercepts. Subtract the matched contribution of the freely propagating incident field once.

## Curvature on an energy contour

Use physical charges, not the shape parameters, as coordinates. Let F be the stationary residual, y its solution, \(J=F_y,\ H=F_b,\ z=y_b\). Write \(q=Q_1,\ r=Q_2,\ r'=-\omega_1/\omega_2\). The right side \(U(a,b)\) inserts \(a/4,b/4\) into the two charge constraints with zeros elsewhere. Then
\[
 Jy'=U(1,r'),\quad
 r''=-(\omega'_1+\omega'_2r')/\omega_2,\quad
 Jy''=U(0,r'')-J'y',\quad Jz'=-H'-J'z.
\]
At fixed charges the Jacobian is quadratic in y and H is linear. Evaluate the directional derivatives by extracting the exact odd part at \(y\pm y'\). Differentiate \(C=z_{\omega_2}/\omega_2-z_{\omega_1}/\omega_1\) and separately evaluate \(D''=S''\) from the integrated bilinear source at fixed energy. Compare \(D''=-\omega'_1 C-\omega_1 C'\) and direct matched-energy differences with successively halved charge steps.

Use length 384. For first angles 0.40 through 0.80, trace sign-changing clock roots in load at ordered unequal second angles, up to 1.05. Seek simultaneous zeros by bracketing changes of the curvature sign along a continuous positive root branch. Retain the grid, missing roots, solver failures and the nearest approach. A finite scan can miss folds, isolated roots or roots near equal charges.

## Why might a slow replay retain a discrepancy?

Independently freeze the actual full spatial field of the original run each quarter unit on the original ring. Solve for the two constrained periodic rest profiles with that imposed coefficient and no additional self-field. Compare the same calculation with the spatially uniform central value. Integrate their frequencies and predict the two signed clock statistics at all seven stretches. This comparison tests spatial equilibrium distortion independently of temporal response. The frozen states can differ from the actual initial or evolving profiles. These are diagnostics of the prescribed history, separate from a derivation of expansion.
