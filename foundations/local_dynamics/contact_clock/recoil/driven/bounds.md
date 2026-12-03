# What the finite clock calculation certifies

## Emission bins and an exact alternative

For this gate every emission in $[1/8,3/8]$ has the same ordering of its null intersections. The two-leg time, local clock and receiving-end displacement reduce to $4\log(36/49)+p(t)$ with a cubic $p$. In ascending powers of $t$ its coefficients are
$$
 53632029/68359375,\quad 86689882/68359375,\quad
 -10508089/9765625,\quad 2322432/9765625 .
$$
The first three raw emission-time moments are $1/4,45/704,47/2816$, with total one. A rational finite sum integrates $fp$ exactly on any partition by polynomial quadrature. The remaining positive-argument logarithm uses the project's rational range reduction and geometric tail for the atanh series. The resulting minimal interval is [−0.19641916028041, −0.19641916028039], rounded outward. This interval bounds the dimensionless leading coefficient. A new light path, event ordering, or drive observable may need other source information. [Original logarithm enclosure](../../../../../foundations/finite_math/relative_infinity_toolkit_v02.py) · [Clock implementation and witness](echo.py)

Alternatively divide the physical emission interval into $N$ cells and put each bin's exact positive energy at its measured temporal centroid. The linear Taylor error vanishes. In the fractional coordinate $s=(t-d)/w$, the variance in a bin is at most $1/(4N^2)$. The total error is at most $\max|p_{ss}|/(8N^2)$. The maximum occurs at an endpoint because $p_{ss}$ is affine. At 128 cells the difference from the exact profile is at most $9.412\times10^{-7}$. Any two grids with at least this resolution can differ by at most twice that. Inserting a face into a vacuum travel segment preserves retarded time and its common flux. This is a fixed-duration certificate for the specified retarded exchange. The angular calculation and its complete-gate phase are exact polynomial integrals.

The total, mean and second moment alone can lose a physical difference even in this gate. At times $(5,7,9,11)/32$, compare the positive weights $(1,0,3,0)/4$ with $(0,3,0,1)/4$. Their first three moments counting order zero coincide. The third raw moment differs by $-3/8192$ and the readings differ by $-1701/19531250$. Convolving all four packets with the same narrow, centred smooth profile retains both differences inside the gate. This is a statement about retaining raw moments, not a lower bound against all encodings of one real-valued reading.

## Finite recoil of the absorbing masses

Write $\epsilon=E/(mc^2)$. Label each incoming photon by the central emission time $\lambda$. With $J=F(\lambda)$ and $H=\int_{-\infty}^\lambda F(s)\,ds$ the exact one-dimensional absorber moves as
$$
 X=a+\epsilon H,\quad t_{\rm hit}=\lambda+X,\quad
 v/c=\epsilon J/(1+\epsilon J),\quad p=EJ/c,\quad
 m_{\rm inv}^2/m^2=1+2\epsilon J .
$$
These relations follow from energy and momentum conservation at each absorption and $dX/d\lambda=v/(c-v)$ in light units. The function $t_{\rm hit}(\lambda)$ increases strictly. At a fixed lab time the exact stored light momentum is the emitted momentum less the accumulated body momentum at this retarded label.

At a transverse field point $(t,y)$ the relevant label solves $\lambda+X+R=t$, $R^2=X^2+y^2$, with $R_0^2=a^2+y^2$. Set $D=R+(v/c)X$. Per side, in units of $E$, the exact retarded end-body contributions to $P,S$ are
$$
 P_b={J\over D}
 -{H(X+a)/(R+R_0)+JX/(1+\epsilon J)\over R_0D},
 \qquad
 S_b={\epsilon J^2\over (1+\epsilon J)D}.
$$
The first expression subtracts the old static mass analytically, including the moving-source retarded Jacobian. The photon contributes $I=\int_\lambda^{t-y}f(s)/(t-s)\,ds$ to each potential. Thus each run can use the unsimplified retarded dynamics at a specified positive $\epsilon$. The numerics use three independent integrals and a numerical derivative. For $\epsilon=10^{-4}$ they give a clock coefficient of −0.19641362. [Numerical audit](independent.py)

For a rigorous positive-$\epsilon$ interval, bound derivatives with respect to $\epsilon$ over the whole optical region $0\le t\le2$, $1\le y\le2$, $0\le\epsilon\le10^{-3}$. Here $H,J\le1$, $X<1/3$, $R\ge1$, $|f|\le10$, $|f'|\le630$. Let $B_0=1+X/R$, $D_0=1+B_0\epsilon J$. Implicit differentiation gives $|\lambda_y|=y/(RD_0)\le1$ and $|\lambda_\epsilon|=B_0H/D_0\le2$. Total $y$ derivatives satisfy $|X_y|\le\epsilon$, $|R_y|\le1+\epsilon$, $|(B_0)_y|\le1/2$ and $|(D_0)_y|\le21\epsilon$. Differentiating $-B_0H/D_0$ then gives $|\lambda_{\epsilon y}|<3$. Consequently $J$ and $H$ have magnitude/derivative bounds, ordered as value, $y$, $\epsilon$, mixed, of $(1,10,20,1290)$ and $(1,1,2,23)$.

The code propagates these four entries by the product and chain rules through the two end-body expressions, with positive lower bounds for every denominator. The photon derivative is $I_\epsilon=-f(\lambda)\lambda_\epsilon/(t-\lambda)$. Its absolute value is at most 20 and its mixed derivative at most 1310. The central stored-energy term is independent of $\epsilon$. The three integrals for the clock difference then give a bound
$$
 2\epsilon\,[\sup|P_\epsilon|+\sup|U_\epsilon|+\sup|U_{\epsilon y}|].
$$
At $\epsilon=10^{-9}$ the code bounds this by **0.000018185**. The drive-triggered tidal moment is set by central emission and adds the same independent amount at that order. Both intervals in the main study include the logarithm and finite recoil errors. Gravity is linearized throughout. A nonzero-$G$ nonlinear metric remainder, finite emitter size, mechanical compliance, and the clock's readout noise require separate inputs. [Rational derivative arithmetic](recoil_bound.py) · [Numerical enclosures](results/driven.json)

## Momentum on a finite internal cut

Energy and momentum in the drive light are locally defined. To assign a momentum density to the gravitational near field, specify a convention. Use the harmonic-coordinate quadratic action with the canonical stress
$$
 t_g^{\mu\nu}={1\over32\pi G}
 \left[\partial^\mu h_{\alpha\beta}\partial^\nu\bar h^{\alpha\beta}
 -\tfrac12\eta^{\mu\nu}\partial_\sigma h_{\alpha\beta}\partial^\sigma\bar h^{\alpha\beta}\right].
$$
It is conserved in vacuum and matches with opposite normals across a common face. On the transverse midplane, $\bar h^{00}=4G(P_0+EP)$, $\bar h^{xx}=4GE S$ in light units; $P_0=2m/y+2m/R_y$ for the quiet source. The mixed time-current component and its $t,y$ derivatives vanish there by symmetry. Its $x$ derivative follows from the divergence constraint. Subtract the quiet stress. To first order in the emitted energy, in units $GE m/(4\pi)$ with $c=L=1$, the two measurable-in-the-simulator field quantities are
$$
 \Delta t_g^{0y}=-(P'_0/m)\,\dot U,\qquad
 \Delta t_g^{yy}=(P'_0/m)\,U_y .
$$
This part is the cross term of static and varying gravity. The radiative flux of the changing source has a different order and an invariant leading far-field integral.

At $y=7/18$, $R_y=35/72$, during $41/48\le t\le7/8$, the past cone has seen emission and has yet to see absorption. It contains the entire launch profile. Hence $U=-2/y+4\langle1/(t-\tau)\rangle$, $U_y=2/y^2$ and $\dot U=-4\langle1/(t-\tau)^2\rangle$. At the final cut time, expand about $\langle\tau\rangle=1/4$. The largest fractional displacement is $1/5$. Bounding the differentiated geometric-series tail after degree 24 gives a normalized density of **−207.02187926**. The traction is exactly $-11337408/42875$ throughout this interval, transmitting $-236196/42875$ per unit area to the positive-$y$ side over this time. The adjacent cell sees the equal opposing boundary entry. Meanwhile the clock at $y=1$ has yet to receive even the emission front at $t=9/8$. The near-field density and traction depend on the stated coordinate and action convention. The proper return time is the invariant output. [Cut calculation](echo.py) · [Earlier static traction result](../derivation.md#momentum-across-a-matching-internal-boundary)
