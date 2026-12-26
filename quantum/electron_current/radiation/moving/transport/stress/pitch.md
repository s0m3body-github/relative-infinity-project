# Can one coefficient explain both interval misses?

**Relative Infinity™ · 26 December 2026 · Final refinement forecast for this comparison**

The [interval test](challenge.md) missed its pitch-change limit of $5\times10^{-5}$. The 24 to 48 site changes were 0.00006000552 for the minimal coupling and 0.00006058931 at $\xi=1/2$. Both 48-site readings were low by about 0.000020. The previous box failure remains recorded. A new comparison to 256 periods passed. The closed continuum calculation gave 0.1735351623 and −10.5532624862 for the interval. This forecast precedes any 64-site interval or corrected interval calculations.

## A preparation effect and a source effect

Keep $Q=2.59951690178$, $R=128$ periods, the same field signs, three magnitudes, phase, filter and hop. Let $f=0.99,1.01$ label the two preparations. In the continuum let $\Pi(S_f)=\Pi(S_0)/f$, $N_f=\Pi'(S_f)$, $E_f^2=S_f+Q^2/4$, $Y_f=E_fG_f$ and $Z=\Delta Y/\Delta E$ with the difference taken in order 1.01 minus 0.99. Retain the single flat coefficient $C$ from the first study.

The zone excess is $C h^2+o(h^2)$ at fixed positive gap. With the original fractional change of the bare coupling, predict a shift $h^2 d_f$ of the moving squared pole and a shift $h^2 b_f$ of the signed splitting per unit field, where

$$
d_f=C(1/f-1)/N_f,\qquad
b_f=d_f\partial_{S_f} Y_f-C/(E_f N_f).
$$

The first term moves the prepared state. The second comes from the source insertion. The curvature insertion contains only constituent responses at this order. Hence predict

$$
Z_h-Z=h^2\frac{\Delta b-Z\Delta[d/(2E)]}{\Delta E}+o(h^2).
$$

Compare four predeclared versions. The **original** retains both terms. **Preparation alone** changes the bare input to $1/\lambda_{f,h}=(1/\lambda_h-C h^2)/f+C h^2$, suppressing $d$. **Source alone** adds $C h^2(1-e^{-2\sigma})$ to the inverse kernel, suppressing the explicit second term in $b$. **Both** apply the same coefficient in both places. The altered preparation changes the material control at finite pitch. Score each separately. Do not silently substitute it for the original.

## Decisions

* Reuse the archived unmodified 48-site data. Test the original at 64 sites and all three alternatives at 48 and 64 sites. Preserve every level and refinement. Require the previous bounds on the 48 to 64 change and the 64-site error ($5\times10^{-5}$), the interval field extrapolation ($10^{-6}$), parity exchange ($10^{-9}$) and positive, isolated branches. Keep both original 24 to 48 failures.
* Evaluate the coefficient from the edge formula independently of all finite-field readings. Require the residual after subtracting the predicted shift to be below $5\times10^{-7}$ at 64 sites in each version. Require the absolute error with both changes below that same tolerance and smaller than with neither, in both metric laws. Retain the signs of both single changes even if the cancellation fails.
* These are finite-grid comparisons in a static model. The absence of a fitted clock coefficient does not derive $\xi$ or select a unique gravitational coupling. Stop this refinement series after scoring the declared variants.
