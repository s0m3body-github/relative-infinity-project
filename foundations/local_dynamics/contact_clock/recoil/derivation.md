# Exchange between two moving pieces of matter

## Two moving ends

Use an empty radar chart calibrated with the same clocks and two-way light as the stationary preparation. A small clock has fraction $f=(2-u)/(2+u)=1-u+O(u^2)$ in a weak stationary load $u$. Two-ended light service gives speed $c f^2$. The coherent matter rule in a slowly varying field gives $E^2=m^2c^4 f^2+c^2 f^4 p^2$. With $\boldsymbol\beta=\mathbf v/c$ and $\gamma=(1-\beta^2)^{-1/2}$, its fixed-velocity action per unit coordinate time is

$$
L=-mc^2 f\sqrt{1-\beta^2/f^4}
  =-mc^2/\gamma+mc^2u(2\gamma-1/\gamma)+O(u^2).
$$

This expansion is at each fixed timelike velocity. The weak-load and wavelength conditions must hold for the chosen probe. Assign each endpoint a measure of its own ticks, $d\tau=dt/\gamma$ in the empty chart. Normalize the null propagation to give the static inverse-distance interaction $+Gm_am_b/r$ in the action. Both candidate clocks have the same linear coefficient in $u$. The moving probe then needs a multiplier $F(\gamma)=2\gamma^2-1$ per unit of its proper time. Empty radar kinematics, universal work, additive sources and the common propagation kernel are physical assumptions.

Write $U=\gamma(1,\boldsymbol\beta)$ with empty inner product of signature $+---$, so $U\cdot U=1$. Suppose the vertex depends only on the two endpoint velocities through their scalar product. In the rest chart of either source every possible relative speed already occurs in the calibration. Hence for $w=U_a\cdot U_b$ the pair weight is
$$
K_{ab}=F(w)=2w^2-1
=\frac{2(1-\boldsymbol\beta_a\cdot\boldsymbol\beta_b)^2}
{(1-\beta_a^2)(1-\beta_b^2)}-1.
$$
For collinear streams it is $(D^2+D^{-2})/2$, where $D$ and $D^{-1}$ are their reciprocal longitudinal Doppler factors. No common velocity of the apparatus enters this choice. A competing material law uses a physical unloaded reference $N$ and the weight $F(U_a\cdot N)F(U_b\cdot N)$. It gives the same answer for every probe when the source rests in $N$. With both bodies coasting together at $3c/5$ relative to $N$, the two weights are 1 and $289/64$. Allowing acceleration, contact orientation, spin or additional material state also enlarges the class of possible laws.

One conservative action in units $c=1$ adds
$$
S_{\rm pair}=G\sum_{a<b}m_am_b\int d\tau_a\,d\tau_b\,
       \delta\!\left((x_a-x_b)^2\right) K_{ab}.
$$
For two resting endpoints each null root has weight $1/(2r)$, which fixes the normalization. For uniform histories or stationary source distributions the advanced and retarded *aggregated* fields agree. A purely retarded evaluation suffices for the prepared first-order readings below. The conservative action itself uses both time directions. Additional field degrees of freedom and their boundary data enter a causal radiation problem. The project previously obtained the same relative kernel from a field equation and a stress assumption. Friedman and Uryū obtain it in first post-Minkowskian gravity. The reduction here starts from Hajduch’s material clock and restricts which inputs a two-body vertex may read. [Conservative pair action in linear gravity](https://arxiv.org/abs/gr-qc/0510002)

## Momentum across a matching internal boundary

The coasting preparation admits a local check on the impulse. At first weak order the scalar rest-position potential on the common-motion branch has energy density $H|\nabla\phi|^2/(8\pi G)$ and its coupling to mass density is $H\rho\phi$. With the matching exterior work included, eliminating the stationary potential yields the pair work $-H Gm_Am_B/L$. The force transmitted across a vacuum cut can be computed without solving the motion again. Write $\phi_A,\phi_B$ for the individual negative Newtonian potentials. The part of the static force stress depending on both is
$$
 \sigma_{ij}=\frac{H}{4\pi G}
 \left[\delta_{ij}\nabla\phi_A\cdot\nabla\phi_B
 -\partial_i\phi_A\partial_j\phi_B-\partial_i\phi_B\partial_j\phi_A\right].
$$
Its divergence is $-H(\rho_A\partial_i\phi_B+\rho_B\partial_i\phi_A)$. Thus the traction $\sigma\mathbf n$ integrated with outward normal on a region gives the force on its enclosed matter. The two sides of the same cut have opposite normals. At this order the prepared field is stationary during the return. The field’s *changing* stored momentum enters at higher order in this release.

Put the cut at radius $r$ about A with $R_A<r<L-R_B$. On this sphere the trace term and the term along the radial gradient of A cancel, leaving $-H m_A\nabla\phi_B/(4\pi r^2)$. Substitute $s=$ distance from a point on the cut to B. The component toward B per angular ring in units of $HGm_Am_B$ is
$$
 \frac{1}{4rL^2}\left(1+\frac{L^2-r^2}{s^2}\right)ds,\qquad
 L-r\le s\le L+r .
$$
Each band has a rational endpoint difference with primitive $s-(L^2-r^2)/s$. The full difference is $4r$, giving the force $HGm_Am_B/L^2$ for every admitted cut radius and every partition into bands. In the example the relative rule gives force $G/32$ into A and the opposite on the other side. Integrating during the empty return time 16 yields the impulse $G/2$ independently of the light-path sum. Different band subdivisions on either side give the same total. This derivation uses the static scalar reduction for two coasting or initially quiet sources. Extending the balance to a changing field requires the time derivative of its momentum density as well as a traction law. [Returned clock and both impulse records](results/work.json)
