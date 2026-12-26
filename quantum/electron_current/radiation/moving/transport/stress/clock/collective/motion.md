# Can a successful rest interaction account for motion and light?

[Study](README.md) · [Material model](scales.md) · [Directional calculation](direction.py) · [Evidence](directions.json)

The common mode passed the static rest test at large separation. A single scalar cannot supply all the corresponding moving interactions. The following comparison specifies the missing information. It uses three-dimensional free particles in a distant laboratory frame and the long-wavelength, weak-field limit. It does not repair the measured dispersion error of the instantaneous pair kernel.

## The optical test only sees one coefficient

Let $X$ be the common log displacement. The stationary model gives $M(X)=e^X M_0$. Independently choose how motion varies. At fixed canonical spatial momentum, use

$$
 E^2=M(X)^2+e^{2sX}\mathbf p^2,\qquad
 \left.\frac{\partial E}{\partial X}\right|_{0}
 = E+(s-1)\frac{\mathbf p^2}{E}.
$$

The velocity at zero displacement is $\mathbf p/E$. The three choices $s=0,1,2$ give the rest mass scaling with unchanged coordinate speed, a common Hamiltonian multiplier, and a coordinate ruler reciprocal to the rest clock rate. For the last identification write $ds^2=f^2dt^2-h^2d\mathbf x^2$, $f=e^X$, $h=e^{-X}$. Then the coordinate speed is $f/h=e^{2X}$.

For comparison only, extend this formula to a stationary spherical source, normalize the weak potential with slow matter, set $X=-GM/r$ and assume geometric optics with the same speed. The linear spatial curvature parameter is $\gamma=s-1$. These extra premises are essential.

| Measurement | Published $\gamma$ | $s=0$ residual | $s=1$ residual | $s=2$ residual | GR residual |
|---|---:|---:|---:|---:|---:|
| [Cassini Doppler at solar conjunction](https://www.nature.com/articles/nature01997) | $1.000021\pm0.000023$ | −2.000021 | −1.000021 | −0.000021 | −0.000021 |
| [VLBA differential bending](https://arxiv.org/abs/0904.3992) | $0.9998\pm0.0003$ | −1.9998 | −0.9998 | +0.0002 | +0.0002 |

These are predictions minus the published fits. The [archived inputs](../../../../../../../../gravity/budget_exchange/observations.csv) and [oppositely signed earlier results](../../../../../../../../gravity/budget_exchange/results/comparisons.csv) are fixed. The $s=2$ option is within two quoted errors in each. The same coefficient was known from the earlier project comparison. No raw tracking data were refit. This is a consistency check with reused measurements.

## A difference that no attractive scalar can supply

Use the positive sign for an attractive interaction coefficient. For a light ray $\partial_X E=sE$. Two equal-energy rays at the same transfer therefore give $s^2E^2$ for every relative direction in this scalar model. In particular $s=2$ gives 4 for both parallel and opposing unit-energy rays.

In the weak massless spin-two reference the contraction of conserved symmetric sources is proportional to $T:S-\tfrac12\operatorname{tr}T\operatorname{tr}S$ in four dimensions. See [Hinterbichler, Eq. 2.54](https://arxiv.org/pdf/1105.3735#page=23) and the [light-beam discussion by Faraoni and Dumse](https://arxiv.org/abs/gr-qc/9811052). Here we can obtain the relative coefficients without choosing a frame for the material. Assume a parity-even Lorentz invariant bilinear with no transfer vectors or extra background tensor. The two independent contractions are $A T:S+B\operatorname{tr}T\operatorname{tr}S$. Two stationary masses fix $A+B=1$. A stationary mass against a traceless beam fixes $A=2$ **if** the static optical choice is $s=2$. Thus $B=-1$. This step imports the optical requirement.

For free four-momenta $p,q$ take $T^{\mu\nu}=p^\mu p^\nu/p^0$ and similarly for $S$. Use signature $(+---)$ and $E=p^0$, $F=q^0$. The coefficient is

$$
 K(p,q)=\frac{2(p\cdot q)^2-p^2q^2}{EF}.
$$

The numerator $EFK$ is invariant under a common boost. The energy-normalized $K$ itself need not be invariant. For unit-energy light the result is $2(1-\cos\theta)^2$, hence 0, 2 and 8 for parallel, perpendicular and opposing rays. These are coefficients of the exchange numerator with a common normalization. A field profile, support and propagator are still needed to calculate an actual beam deflection.

There is a stronger exclusion. At fixed spacelike transfer, any sum of independent positive static scalar responses with identical source and receiver vertices has the form $K_{ab}=\sum_i g_{ia}g_{ib}$ after absorbing the positive spectral weights. It is a Gram matrix. A zero diagonal entry forces the corresponding row to vanish by Cauchy–Schwarz. The two opposite rays demand zero diagonal and nonzero off-diagonal entries. No number of such attractive scalar channels can meet the test. This obstruction also applies if the scalar charges depend on beam direction. It does not exclude fields with constraints, current exchange or a different interaction law.

## What six directions can carry

For each of six unoriented unit axes $n$, form $x=n\cdot\mathbf p$, $a=x^2/E$ and the corresponding $y,b$ for the other body. Keep a convention for the positive end of each axis when recording the current. Use the cyclic permutations of $(0,\pm1,\varphi)/\sqrt{1+\varphi^2}$ with $\varphi=(1+\sqrt5)/2$. For the even products in the calculation their equally weighted averages satisfy

$$
 \langle n_i n_j\rangle=\delta_{ij}/3,\qquad
 \langle n_i n_j n_k n_l\rangle
 =(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/15 .
$$

Indeed odd powers of a single coordinate cancel in these even products. The diagonal fourth moments are $(1+\varphi^4)/[3(1+\varphi^2)^2]=1/5$ and the mixed moments are $\varphi^2/[3(1+\varphi^2)^2]=1/15$. Writing $U=3\langle a\rangle$ and $V=3\langle b\rangle$ gives the finite rule

$$
 K=EF+UF+EV-2UV-12\langle xy\rangle+15\langle ab\rangle.
$$

It works by linearity for sums of free streams. Six projections are sufficient to determine a general symmetric spatial stress. They are also necessary if recovering such a stress from one scalar linear projection per axis. The dyads have Gram matrix with unit diagonal and off-diagonal $1/5$, hence rank six. A cubic triad has rank three.

The [tests](directions.json) used eight momenta including null rays, twelve orientations and four boosts. They compared 1,728 unordered pairs including equal pairs. The largest disagreement with the continuous contraction was $2.14\times10^{-14}$ or less. The largest common-boost numerator error was below $2.20\times10^{-13}$. Using only the cubic triad gave a maximum absolute discrepancy of 16.82 and omitting the current gave 41.37. These are floating-point checks of algebraic identities with those specified inputs.

**A warning for an observer made only of light probes.** Four energy units at rest and three units split equally among six opposing Cartesian rays have identical null contractions $T_{\mu\nu}\ell^\mu\ell^\nu=4$ in every direction for $\ell^0=1$. Their responses to a unit mass at rest are 4 and 6. The trace distinguishes them. The six-axis rule uses separate energy, current and spatial stress information. A set of null readings alone cannot stand in for all of that state.

## What remains to construct

The negative current contribution cannot simply be assigned to an unconstrained propagating field with negative energy. A candidate needs a constraint law that survives evolution and transfers momentum to the field or support. The static scalar charge already supplies the rest attraction. Adding the full tensor coefficient on top would double count it. A useful next test would replace the long-range part with one constrained dynamics, preserve the material derivatives, check causal propagation and positive radiative energy, then replay the clock and opposing beams together.
