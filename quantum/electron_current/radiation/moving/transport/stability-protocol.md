# Can the charge correction survive a stability test?

**Relative Infinity™ · 25 December 2026 · Follow-up after [the first forecast](../transport-protocol.md)**

We have seen the first reduction. Its scaled energy and charge predictions passed. In particular $A=0.00192714436$ and $T=0.000189554115$ are positive. That sign exposes a problem. The original calculation solved for the positive bound branch. An exact law needs to account for every mode.

## A counterexample at negative squared energy

Write $s=E^2$. At rest the two-term proposal has inverse response

$$
H(s)=\Pi_h(s,0)-\Pi_h(M^2,0)-h^4T(s-M^2).
$$

It vanishes at $M^2$. If $H(0)<0$, it must cross zero again at **negative** $s$ because the last term grows without limit. Strict convexity below threshold forces the second residue to have the wrong sign. A growing solution would be fatal for an exact time evolution. The low-energy expansion can still serve as a comparison.

## An alternative with only spatial changes

We have not evaluated the following coefficients or run this replacement. Keep $L=L_6$, $v=L'$, $u=\sin^2(t/2)$ and $\kappa$ from the first forecast. Put a short spatial filter $g(t)=1-\alpha u^3$ on the **neutral** field at each of the two vertices. The loop weight becomes $g(hk)^2 f^2$. Choose the root in $(0,1)$ of

$$
T_g=T+\frac{1}{16\pi}\int_0^\pi \frac{g^2-1}{L^5}\,dt=0.
$$

At fixed spectator momentum predict

$$
A_g=A+\frac{1}{16\pi}\int_0^\pi(g^2-1)\frac{1+7v^2-3LL''}{L^5}\,dt>0.
$$

Use a nearest-neighbour hopping term in the **coupling itself**,
$\lambda_P=\lambda-\lambda^2 h^4 A_g\kappa(P)^2$. Fix $\lambda$ at rest for the filtered bubble, then hold all coefficients fixed. When varying $\lambda$ include both powers. Couple the same charged field to the hopping term and both charged propagators. The pair contribution to the spatial divergence is $1/\lambda_{P'}-1/\lambda_P$. The filter acts only on the neutral spectator. No temporal correction remains.

The proposed stability argument uses $0<g\le1$ decreasing on the half zone. At zero energy the bubble is an integral of circular convolutions of two even decreasing functions, hence maximal at rest. The attractive strength is at most its rest value. Together these should exclude every $s\le0$ at every translation momentum, including beyond the region used for the forecast.

## Tests fixed before calculation

* At $h=1/4,\ldots,1/64$ for the original light charged example, locate the unwanted root of the temporal proposal. Record the sign of the residue and test $|s_{-}|h^4 T/\Pi_h(M^2,0)\to 1$ within 0.1% at the finest pitch. For the new law check the hypotheses of the stability argument, positive coupling to the edge of the zone, and the zero-energy bound at 65 evenly spaced momenta on the half zone for both mass assignments and the equal pair at both bindings in the first grid. Allow $10^{-10}$ absolute quadrature error in the convolution inequality.
* Retain the first light charged case at $P=1$, its mass interchange at $P=0.35$ and the equal pair with $B=0.005,P=1$. Repeat both decimal panel rules at the five original precision pitches. With only the filter, replace $A$ by $A_g$ in all four predicted coefficients. Adding the hop should cancel them. For the scaled charge error at $Q=0.5$ predict zero with both changes. Keep the first absolute scales and tolerances (1% of the original energy or coupling scale, 2% of the original spatial-only charge scale, tenth of each for quadrature). Do not require exchange symmetry at finite pitch. This physical change singles out the neutral field.
* Check the same 60 moving states with all three re-solved perturbations within $10^{-7}$. In the two frames at the original four transfers require charge normalization within $10^{-10}$, contracted current residual below $10^{-9}$ and agreement with the continuum within $10^{-7}$ at $1/64$. Retain the omitted hopping current. All tests are in the scalar two-body sector. The earlier instability remains a failure of the temporal completion regardless of this outcome.
