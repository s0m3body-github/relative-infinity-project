# Can the same radar report opposite directions?

[Prior observation](../signs.md) · [Contributed solver and flux accounting](review/launch_check.cpp) · [Replays](check.json) · [Independent solver](refine.json) · [Decision controls](guard.json)

Yes. A radar station tracks where an intensity passes a chosen value. A charge centre can shift when charge crosses its boundary. Even the sign of a reading depends on which motion the instrument measures.

## Why the charge centre reversed

Take the earlier window from $D+112$ to $D+160$ and an inclusive, stationary aperture $[a,b]$. Let $Q$ be its charge, $M$ its first moment and $C=M/Q$. Assume nonzero endpoint charges. For $\partial_t q+\partial_x j=S$, integration by parts gives

$$
\begin{aligned}
Q_1(C_1-C_0)&=\Delta M-C_0\Delta Q\\
&=\int_{t_0}^{t_1}\left\{\int_a^b j\,dx-[(x-C_0)j]_a^b
+\int_a^b(x-C_0)S\,dx\right\}dt.
\end{aligned}
$$

The reference position stays at the **initial** charge centre. Divide each term by $48Q_1$. This convention lets us compare integrated contributions with the previously stored endpoints, even if the enclosed charge changes. The physical continuum equation has $S=0$.

For the [two-layer rule](../signs.md#a-test-for-the-next-run), use $S_i=(1-1/w_i)\delta_x j_i$. Give the first and last times half weight to match the recorded centred charge. Each interior link contributes its length times its current. A crossing link uses the lever arm of its adjacent interior site. In the split solver a drift preserves site charge. At each kick sum all links of lengths $h$ and $2h$ with currents $-c_s\operatorname{Im}(\psi_i^*\psi_{i+s})/h$, $c_1=4/3$, $c_2=-1/12$, weighted by the signed kick duration. There is no on-site source for that method.

Here are the two-layer results at pitch 1/64 and radius 8. Contributions and drift use velocity units of $10^{-6}$. The shifted aperture stays at the grid site nearest the first radar endpoint throughout the window. Both readings use the same material flight.

| $D$ | Aperture centre | Interior | Boundary | Grid correction | Drift |
|---:|---:|---:|---:|---:|---:|
| 241.625 | 0 | −82.669 | +270.795 | −0.024 | +188.102 |
| 241.750 | 0 | +12.700 | +263.850 | −0.034 | +276.516 |
| 241.625 | −2.765625 | −213.071 | +28.393 | +0.020 | −184.658 |
| 241.750 | −2.750000 | −118.528 | +24.695 | +0.010 | −93.823 |

In the first row exchange across the boundary reverses the sign. In the second it reinforces a positive current. Moving the aperture changes **both** contributions. The 18 earlier measured drifts were recovered within $6.21\times10^{-14}$. Over the 528 original aperture records and the 308 additional ones the largest balance errors were below $1.54\times10^{-15}$ in drift and $2.62\times10^{-14}$ in charge. These bounds check the discrete accounting. The mesh error in the dynamics is larger.

## A later window on the same flights

Use $[D+176,D+208]$, the positive quarter turn, equal incident energies of 0.1 and coupling 3. The four tagged edge tracks per intensity give one mean slope. Each centre uses a separate linear fit and a trapezoidal aperture at $-2.75\pm12$. The energy includes the interaction and the radiation. The centres and momentum require field inspection. These are velocities times a million on the contributed split calculation at pitch 1/32.

| Estimator | 241.625 | 241.750 |
|---|---:|---:|
| Radar at 0.100 | +18.549 | +113.823 |
| Radar at 0.075 | +6.377 | +100.567 |
| Radar at 0.050 | −17.187 | +76.817 |
| Charge centre | −161.272 | −62.450 |
| Energy centre | −154.566 | −55.607 |

For 241.750 the middle reading is +100.56747 in the supplied raw file and the replay. This rounds to +100.6 in the note. The accompanying message gave +100.64. The momentum around the clock was between −107.215 and −87.989 in millionths at all 1,025 output times, with mean −93.349. Its sign also stayed negative at radii 8 and 16.

At 241.750, shrinking that **same fixed aperture** to radius 8 gives charge-centre drift +20.229 and energy-centre drift +26.445 while even the largest sampled matter momentum is −53.765. Increasing the radius to 16 gives drifts −110.791 and −104.708. These are changes to the integration range on a single stored history. The aperture test and the change of radar threshold are two distinct effects.

For 241.625 the Runge–Kutta calculation at pitch 1/48 gives +18.941, +6.592 and −17.349. The two-layer result at 1/128 gives +12.203, **−0.471** and −24.197. At 1/64 even the highest contour had negative drift in the two-layer calculation. Only the high versus low sign separation survives all three finest calculations. The late window was selected after exploring the flights.

[Ciurla, Dorey, Romańczukiewicz and Shnir](https://arxiv.org/abs/2405.06591) study internal modes, relaxation and radiation pressure in Q-balls. Those mechanisms motivate a spectral analysis. These measurements do not separate an internal mode from asymmetric deformation, outgoing material or continuing forcing by the second field.

## Can an observer decline to give one speed?

Use only [returned crossings](../radar.md). Unwrap each phase track in time, fit it and the position, and compare the two ends at the fitted midpoint time. Combine the two stations' front-minus-rear phase differences by their circular mean. Reject a missing fit or a two-vector sum of length below 1.9. For the slow profiles, use the principal value for $\Delta\theta$ and test the [travelling solution](flash.md) with $u=1$,

$$
\mathcal R_\theta=\Delta\theta+\frac{\Omega Wv}{1-v^2}.
$$

[The decision rule](assess.py) requires positive width and rate, $|v|<1$, $|\mathcal R_\theta|\le 2\times10^{-5}$ rad on every contour and all three slopes of the same sign with magnitude above $10^{-5}$. Otherwise it abstains. The cutoffs were selected with the two earlier flights known. A computer outside the model makes this inference from records available after propagation. A self-contained material decoder remains to be built.

For 241.625 the high contour residual was $5.03464\times10^{-4}$ rad at 1/32. The maximum over all three contours of the imposed slow moving controls at this pitch was $3.897\times10^{-6}$ rad. The rule abstains on **both** earlier flights and on the [withheld duration](README.md), even where every slope points right. At speed 0.331 the same narrow phase tolerance rejects a clean moving profile at 1/32. It cannot be used unchanged over the whole branch.

We then [challenged the decision](receiver-plan.md) using manufactured fields at speeds $\pm0.0002$, two pitches and four grid origins. Each row has 16 moving cases. Rest controls abstain. A second check limits the maximum positional departure from each of the twelve fitted straight lines to 0.002.

| Input | Direction accepted | Also passes straight tracks |
|---|---:|---:|
| Clean profile | 16 | 16 |
| Shared phase rotation | 16 | 16 |
| Front readout biased by 0.0005 rad | 0 | 0 |
| Extra full turn at the front | 16 | 16 |
| 1% breathing | 16 | 0 |
| Position oscillation of amplitude 0.01 | 16 | 0 |

The phase screen alone retained the correct mean direction during both oscillations. Treating its acceptance as evidence of rigid motion would have missed **all 32 deformations**. The second check caught these two imposed shapes. A biased channel still rejects a valid motion and a lost cycle remains invisible. No finite collection of these screens certifies rigidity or identifies an object through every future interaction.
