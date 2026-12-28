# Can the clock move against the total momentum of its matter?

[Balanced beams](phase.md) · [First scan](split.json) · [Refinement](bracket.json) · [Timing and charge](timing.json)

A momentum measurement of all the matter can predict the **wrong direction** for the clock an observer tracks. The spatially concentrated part and the diffuse part of the same field can carry momenta of opposite signs. The radiation carries a third contribution.

## Define the object before asking where it goes

Use the positive quarter turn, total energy 0.2, $a=0.4$, $g=3$ and $u=1$. Both incident fluxes are prepared symmetrically. After the pulse, fit the two edges by [radar](radar.md) over $[D+80,D+112]$. Report the slope $v$ and extrapolate the fitted line from the window midpoint to its endpoint. Compute the instantaneous matter momentum inside radii 8, 12 and 16 of that point. Only the radar velocity comes from received records. The other readings use unrestricted field access in the nominated frame.

For each cut the balance is

$$
P_{\rm total}=P_{\rm core}+P_{\rm outside}+P_{\rm beam},\qquad
P_{\rm matter}=P_{\rm core}+P_{\rm outside}.
$$

The interaction potential has no derivative coupling, so the momentum has no separate interaction term. [Count it in the energy](interaction.md). Require $v<0$, all three $P_{\rm core}<0$ and $P_{\rm matter}>|P_{\rm total}(t)-P_{\rm total}(0)|$. The last condition checks global drift. It does not bound the error in distributing momentum among the regions or the error of the velocity estimator.

## A failed forecast and a narrower test

The [first design](split-plan.md) asked for the same half-unit sample on the two finer grids. The [first implementation](split.py) compared windows **48 time units** apart. Its code took $48n$ steps with $h=1/n$. The plan said **48 ticks**. We preserve the first scan and check the literal delay separately below.

| Pitch | Pulse lengths passing twice, from 240 through 248 |
|---|---|
| 1/8 | 243.5 and 244 |
| 1/16 | 242 |
| 1/32 | 241.5 |
| 1/64 | None among 241, 242 and 243 |

The two middle rows have no common sample. At 241.5 the total matter momentum is still negative on 1/16. At 242 the radar centre still moves left on 1/32 and 1/64, but all three cut momenta point right at the first endpoint. The velocity is a slope over a time interval. The momentum samples a particular instant and can include part of an outgoing disturbance. Inferring either sign from the other would have missed this control.

The [adaptive forecast](bracket-plan.md) selected 241.625 and added 241.75 and 241.875. On **each of 1/16, 1/32 and 1/64**, the first two durations pass both windows. The third fails at pitch 1/64. Its first radius-8 momentum is $+2.7953\times 10^{-5}$, while the other two are negative. These are isolated samples. Neither a continuous interval nor a continuum limit has been certified.

## Where the momentum went

At $D=241.625$ the first window gives the following signed readings in model units. The table uses radius 12.

| Pitch | Radar velocity | Core | Outside | All matter | Beam | Total drift |
|---|---:|---:|---:|---:|---:|---:|
| 1/16 | −0.00082503 | −0.00057022 | +0.00060230 | +0.00003208 | −0.00001944 | +0.00001265 |
| 1/32 | −0.00050218 | −0.00027147 | +0.00059856 | +0.00032709 | −0.00032406 | +0.00000303 |
| 1/64 | −0.00042025 | −0.00019656 | +0.00059822 | +0.00040166 | −0.00040091 | +0.00000075 |

At pitch 1/64, 48 time units later, the velocity is −0.00035849, the core momentum −0.00023719 and the exterior contribution +0.00063885. Their momentum sum remains +0.00040166. The interaction energy has fallen below $3\times 10^{-14}$. Material outside the cut can still exchange momentum with the inside. The substantial change across grids in the first table limits precision even when the signs agree.

## Check the time convention and a different definition of position

The [timing study](timing-plan.md) repeated the flights, adding the literal 48-tick shift and reversing the phase in the refinement. The largest absolute difference in the original velocities, momenta and momentum errors checked was $1.26\times 10^{-13}$ rounded up. No checked sign decision changed. The half-unit prediction still fails with the shorter delay. At 241.625 and 241.75 both phase orientations satisfy the corresponding opposite-sign conditions on all three finer grids with either delay. The 48-tick windows overlap the original ones. At pitch 1/64 the shift is only 0.75 time units. The 48-unit windows are disjoint.

Independently of the radar, place a fixed aperture from $-R$ to $R$ in the initial chart. Let $q=\operatorname{Im}(\psi^*\psi_t)$, $Q_R=\int_{-R}^R q\,dx$ and $C_R=\int_{-R}^R xq\,dx/Q_R$. Measure the displacement of this charge centre divided by elapsed time. The [full record](timing.json) includes both delays. Here are velocities over 48 time units for the positive quarter turn.

| Length | Pitch | Radius 8 | Radius 12 | Radius 16 |
|---:|---|---:|---:|---:|
| 241.625 | 1/16 | −0.00018824 | −0.00052988 | −0.00066602 |
| 241.625 | 1/32 | +0.00011193 | −0.00021689 | −0.00035511 |
| 241.625 | 1/64 | +0.00018810 | −0.00013767 | −0.00027647 |
| 241.750 | 1/16 | −0.00010099 | −0.00043615 | −0.00057194 |
| 241.750 | 1/32 | +0.00020012 | −0.00012230 | −0.00026011 |
| 241.750 | 1/64 | +0.00027652 | −0.00004287 | −0.00018123 |

The radius-12 and radius-16 apertures agree in direction with the radar. The radius-8 aperture gives the opposite direction on both finer grids over this interval, even though its 48-tick reading points left. Reversing the phase reverses these signs. These fixed apertures and the moving momentum cuts in the previous table sample different regions and different quantities.

There is a useful exact continuum check on what such a measurement means. The [matter equation](interaction.md) gives $\partial_t q+\partial_x j=0$ with $j=-u^2\operatorname{Im}(\psi^*\psi_x)$ since the on-site multiplier is real. Differentiate the normalized first moment and integrate by parts at fixed endpoints. For $Q_R\ne0$,

$$
Q_R\dot C_R=\int_{-R}^R j\,dx-\left[(x-C_R)j\right]_{-R}^{R}.
$$

Thus **a local charge centre can move because charge crosses its boundary**. The second term has a lever arm. A small outgoing disturbance near an edge can matter to this reading. Separating the two terms in the actual discrete dynamics would test this explanation. The endpoint data alone leave their individual sizes open.

## A test for the next run

The implemented update suggests a way to distinguish flux from drift in the numerical method. At time step $m$ put

$$
d_i^{m+1/2}=\frac{\operatorname{Im}(\psi_i^{m*}\psi_i^{m+1})}{h},\quad
j_{i+1/2}^{m}=-\frac{u^2}{h}\operatorname{Im}(\psi_i^{m*}\psi_{i+1}^m),\quad
w_i^m=1+\frac{h^2}{2}(1-2\rho_i^m+3(\rho_i^m)^2+g|A_i^m|^2).
$$

Multiply the [matter step](push.py) by the conjugate of the current site and take the imaginary part. The central on-site term drops out. With $\delta_t d=(d^{m+1/2}-d^{m-1/2})/h$ and $\delta_x j=(j_{i+1/2}-j_{i-1/2})/h$ the result in exact arithmetic is

$$
w_i^m\delta_t d_i+\delta_x j_i=0,\qquad
\delta_t d_i+\delta_x j_i=(1-1/w_i^m)\delta_x j_i .
$$

The recorded density is the average of the two half-step densities. The right-hand side gives a separate, computable correction to the unweighted charge balance on a finite grid. A test can sum its zeroth and first moments along with the two boundary currents and the interior current, then compare with the stored endpoints. It must include the half weights in time for the endpoint averages. This identity supplies a prediction for those sums. The present archive contains no such time integral.
