# Can improving an optical clock also improve a virtual photon calculation?

**Relative Infinity™ · 25 December 2026 · Before the common-stencil tests**

The [first flight study](flight-protocol.md) resolved an orientation spread for moving H and He⁺. It also exposed how two electric vertices that agree at rest predict opposite changes to the width on a boost. The new comparison transfers one change of spatial differencing into two problems, leaving normalization fixed. These two sectors use different kinematics and physical inputs. Sharing one derivative is a limited test of consolidation.

Use $s=\sin(hk/2)$ per axis and
$$K=2s(1+c s^2)/h,\qquad C=\partial_k K=\cos(hk/2)(1+3c s^2),\qquad D=KC.$$
Freeze $c=0$ (old), $1/6$ (cancel the cubic dispersion error), $1/3$ (reverse it). These are dimensionless prescribed choices. Only the derivative, its associated interpolation and the matching dispersion change. $K$ is monotone throughout the zone. No new emission branch is expected in the flight domain.

## Real photon

Repeat the moving comoving-coupling integral with conserved translation label $k$, using the transverse link average with $C_i^2$ in place of $\cos^2(hk_i/2)$. Keep the two species, axes, speeds 0, 0.338 and 0.6, the original one-cell and Bohr spacings, and new 1/2 and 1/4 Bohr refinements. Expect the fractional rate change at order $h^2$ to multiply by $1-6c$ and the leading orientation spread at 0.6 to fall as $h^4$ for $c=1/6$. Test half-spacing ratios near four or sixteen only above roundoff. Keep two angular rules and the earlier solver as checks. Require agreement with earlier $c=0$ values where available to $2\times10^{-10}$. Recheck the 15 beam decisions. Do not select the stencil by fitting a width.

## Virtual photon and response to momentum transport

Use [Brodsky, Hwang, Ma and Schmidt, section 3](https://arxiv.org/abs/hep-th/0003082) as an established one-loop light-front QED reference. Electron mass is one, photon mass zero, $x$ is electron longitudinal fraction and $a=1-x$. Take the helicity-flip overlap at zero transfer in units $\alpha/\pi$. In the continuum its weights for electromagnetic, fermion-stress and photon-stress insertions are $x,x^2,-x^2$ after transverse integration. Require $1/2,+1/3,-1/3$. The stress cancellation constrains the response to a weak external gravitational probe. It does not supply gravitational field dynamics.

For a proposed transverse discretization use the same $K$ in the two-body denominator and $D$ in the spin-flip numerator. The transverse multiplier for each weight is
$$
W_h(a)=\frac{a^2}{\pi}\int_{[-\pi/h,\pi/h]^2}
\frac{D'_1}{(K_1^2+K_2^2+a^2)^2}\,d^2 k.
$$
Compare directly with integration by parts replacing $D'_1$ by $4D_1^2/(K_1^2+K_2^2+a^2)$. The surface term vanishes. Challenge the forward cancellation also by finite transfers through both charged and neutral lines separately at interior fractions. Dropping the photon line is an adverse control. This is a proposed regularization of a matrix element. Gauge completion, mass renormalization and a derivation of the vertex from project dynamics remain open.

**Forecast.** In units of the reduced electron Compton length, write $f(h)=\int_0^1 x W_h(1-x)\,dx$. Predict
$$
f(h)=\tfrac12-\frac{1-6c}{48}h^2\ln(1/h)+O(h^2).
$$
A smooth low-energy improvement need not remove errors from the full photon spectrum. Test dyadic $h=1,\ldots,1/512$ and both independent quadratures. Require final agreement below $2\times10^{-10}$, both stress contributions resolved separately and the derivative of $(f-1/2)/h^2$ against $\ln(1/h)$ between the finest two grids within 0.001 of the stated coefficient. Preserve any coarse disagreements. At fixed fractions $x=1/4,1/2,3/4$ require the separate line insertions to approach the same forward integrals to $10^{-6}$ by transverse transfer $10^{-4}$. The one-loop target and independently calibrated charge are inputs to a benchmark. No precision agreement with the measured anomaly or independent emergence of QED is claimed.
