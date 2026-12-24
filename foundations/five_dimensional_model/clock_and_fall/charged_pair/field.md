# Can one work law support both fields?

[Results](README.md) · [Inference](inference.md) · [Exact graph and numerical link](field.py) · [Solar test](solar.py)

## Assumptions

Use geometrized mass $m=GM/c^2$, charge $q=\sqrt{G/(4\pi\epsilon_0)}\,Q/c^2$ and work $GE/c^4$. At rest a clock counts $d\tau=N\,dt$ per unit of the asymptotically empty reference time. A ruler assigns local length $H|d\mathbf X|$. Adopt the [reciprocal ruler](../README.md), $N=e^{-x}, H=e^x$, and neutral motion and optics of

$$ds^2=-N^2c^2dt^2+H^2d\mathbf X^2.$$

These choices are independent physical inputs. Coordinates are isotropic. Neither a Euclidean embedding nor an external force pulling on a sheet is needed. The calculation specifies a stationary configuration. No initial pulse, magnetic field or incoming radiation is assumed. The finite rule describes a region and its links at equilibrium.

A link oriented from $i$ to $j$ has conductance $C>0$, resistance $L=1/C$ and fixed electric flux $D$. Use the resistance coordinate $\ell$ along the link, from 0 to $L$. It has dimensions of inverse length. In a spherical exterior the resistance is the difference of reciprocal isotropic radii. The flux leaving a node sums to $q_i$. Ground one or more exterior nodes at $x=0$ and zero voltage. They accept the return flux. Interior rest work is $m_i N_i$. Rest masses exclude the field energy counted on the links.

At fixed displacement flux the local electric field scales as inverse proper area. Squaring, integrating over proper volume and multiplying by the clock rate gives the electric weight $N/H=N^2$ at constant local impedance. An independent multiplier $\zeta$ is allowed by the [charged binding calculation](../../../../gravity/material_universality/charged_binding/derivation.md). Fix $\zeta=1$ first. Normalize the unit flux cost to the Coulomb limit. Extend the [subdivisible logarithmic work](../../../../gravity/compact_binary/strong_fall/moving_shell/derivation.md#exact-subdivision-and-a-spherical-ray) to

$$
 W=\sum_i m_i N_i+
 \sum_{i\to j}\min_{x(0)=x_i,\ x(L)=x_j}
 \frac12\int_0^L (x'^2+D^2N^2)\,d\ell .
$$

Positive static storage and the choice to vary **both** terms are hypotheses. This is a reduced energy at fixed charges. Vary fluxes consistent with the node constraints and vary the interior rates. In particular $x''=-D^2 e^{-2x}$ inside an otherwise empty link. Ignoring the electric contribution to that variation would leave a different equation.

## Exact minimum for balanced matter

Let $q_i=m_i\ge0$. Since $N'=-Nx'$,

$$
 \frac12(x'^2+D^2 N^2)=\frac12(x'+D N)^2+D N',
 \qquad
 \sum_{i\to j} D(N_j-N_i)=\sum_i q_i(1-N_i).
$$

Thus $W\ge\sum_i m_i$. Equality requires $H'=-D$ on every link. It is attained by solving

$$D_{ij}=C_{ij}(H_i-H_j),\qquad \sum_j C_{ij}(H_i-H_j)=m_i,\qquad H_\mathrm{boundary}=1.$$

Each component must reach the boundary. The grounded Laplacian is positive definite because its quadratic form sums positive edge weights times squared differences, with zero deviations at the boundary. A negative minimum of $H-1$ would propagate to a grounded node by the node equation. Hence the solution is unique and $H\ge1$. There is no unmeasured circulation to tune. Empty subdivisions use linear interpolation in resistance and preserve both energies. The voltage drop is $\int D N^2d\ell=N_j-N_i$. Thus $V_i=1-N_i$, and a balanced test body has constant work $m N+q V=m$. A neutral body still responds to the gradient of $N$.

Two checks use rational arithmetic. A triangle with conductances 2, 1 to ground and 1 across, and both masses 1, has rulers $8/5,9/5$, signed fluxes $6/5,4/5,-1/5$ and total work 2. Splitting the cross link inserts $17/10$. For a balanced unit shell at radius 2 or 1, the exterior at radius 2 has $H=3/2$ in either case. The cavity flux is zero in both. The central clocks run at $2/3$ and $1/2$ respectively.

For an isotropic continuum with the usual spherical normalization the same equation is $\Delta H=-4\pi\rho_\mathrm{coord}$, where $\rho_\mathrm{coord}=H^3\rho_\mathrm{proper}$ for dust. The point exterior is $H=1+\sum m_i/r_i$. Compare [charged dust, equations 4–5](https://arxiv.org/pdf/gr-qc/0512054#page=2) and the [two-centre exterior](https://arxiv.org/pdf/1906.01991#page=4). The harmonic quantity is $H$. Its gradient flux falls as inverse area around one centre while $\ln H$ is nonlinear. The continuum comparison assumes an appropriate spatial discretization. An arbitrary graph need not approximate flat three-dimensional space. This calculation establishes neither horizon formation nor stability under motion.

## Evaluating the link away from balance

The fixed-endpoint functional is strictly convex in $x$ with its derivative term. The Euler equation gives a constant $\kappa=x'^2-D^2e^{-2x}$ and $H''=\kappa H$. Let $S(\ell)$ solve that same linear equation with initial value zero and slope one and write $C_*(\ell)=S'(\ell)$. For positive $\kappa$ these are $\sinh(\sqrt{\kappa}\ell)/\sqrt{\kappa}$ and $\cosh(\sqrt{\kappa}\ell)$. For negative $\kappa$ use sine and cosine with $\sqrt{-\kappa}$. At zero use $\ell,1$.

$$
 D^2 S(L)^2+2H_iH_j C_*(L)=H_i^2+H_j^2,\quad
 W_{ij}=\kappa L/2+D^2 S(L)/(H_i H_j),\quad
 V_i-V_j=D S(L)/(H_i H_j).
$$

The first equation follows from $H'^2-\kappa H^2=D^2$. The derivative of $S/H$ equals $H_i/H^2$, giving the other two. On $-\pi^2<\kappa L^2\le\ln^2(H_i/H_j)$ both $C_*(L)$ and $S(L)$ increase in $\kappa$ and the residual brackets zero. The solution stays positive by the two-endpoint interpolation with $S$. Bisection takes 80 steps in binary floating point for moderate inputs. Tests include both signs, a split link and the exact neutral work $C(\Delta x)^2/2$. Only the balanced rational computation carries an exact arithmetic guarantee.

## How much of this choice is forced?

Write the two weights as $A(x)$ on $x'^2$ and $B(x)=\zeta N^2$ on $D^2$. Demanding the same pointwise square completion against $D N'$ gives $AB=N^2$. It leaves a function free. As a sensitivity study choose

$$ A=e^{(k-1)x},\qquad B=e^{-(1+k)x},\qquad \zeta=e^{(1-k)x}. $$

The minimum now has $x'=-D e^{-kx}$. The linear graph variable becomes $U=(H^k-1)/k$ with $U=x$ at $k=0$. Thus $H=(1+kU)^{1/k}$, continuously extended to $e^U$. Only $k=1$ retains the original neutral logarithmic work. A separate imposed exponential geometry also requires $B=N$ for zero force because $N'=ND$ and a unit test charge needs the potential drop $D B$. With unchanged $B=N^2$ it supplies only the fraction $N$ of the required electric support. The imposed geometry need not solve a variational field equation.

The distinction between the two signs of charge is important. Flipping all charges and all fluxes leaves the work unchanged. The balanced solution given here does not extend by superposition to mixed signs, ordinary neutral matter, or to an accelerated binary.

For the **neutral** exterior in the variational family, $\int_0^x\sqrt{A(v)}\,dv$ is harmonic. Calibrate its monopole independently to $u_\odot=GM_\odot/(rc^2)$ at large radius. For $k=0$ this gives $2(1-e^{-x/2})=u_\odot$. Taking the solar potential alone, universal unscreened $\zeta$, fixed elementary charge and fixed logarithmic clock sensitivity $K=-6.95$ yields

$$
 \delta_\mathrm{imposed}=\exp[K(u_\odot-u_1)]-1,\qquad
 \delta_\mathrm{variational}=\left(\frac{1-u_\odot/2}{1-u_1/2}\right)^{139/10}-1
$$

relative to one astronomical unit. In either case the common lapse cancels. No solar mass is fitted to the clock ratio. For the first cubic approximation $|K\Delta u|<2\times10^{-9}$, so the absolute remainder is below $2(2\times10^{-9})^4/24$. For the second, raising the endpoints of a rational bracket to power ten certifies absolute error at most $10^{-36}$. The table rounds the templates to $10^{-12}$ of one part in $10^{18}$ before rational normal equations. These arithmetic checks do not include calibration, screening or uncertainty in applying the atomic sensitivity to a new theory. See the [signed fits and scope](README.md).
