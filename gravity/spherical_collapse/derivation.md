# From a falling shell to an arrival on a distant clock

## What the smooth Hajduch equation selects

Use an orthonormal frame carried by the dust, with signature $(-+++)$ and units $G=c=1$. The Mercury calculation gives the leading local balances $L(\mathcal R)$ on 15 unrestricted edge directions. It also gives the uniform edge correction matrix $J$, the ten metric directions $D$ and cell volume $V$. On both tilts the exact projection is $-2D^\mathsf{T}L/V=\operatorname{pack}(G^{ab})$. The five-dimensional complement to the metric directions matters also with a source. [Curvature assembly and normal-coordinate assumptions](../orbits/mercury/field.md)

Fill each tangent simplex with uniform, pressureless matter following the unit direction $u=(1,0,0,0)$. For barycentric coordinate slopes $b_a=u\cdot\partial\lambda_a$, one has $\sum_a b_a=0$ and $\delta g(u,u)=-\sum_{a<b}b_a b_b\,\delta q_{ab}$. This follows by expressing the simplex metric in squared edge lengths. Integration over the parallel comoving worldlines gives the usual proper-length matter variation. Normalize $8\pi\rho=6$ in the chosen curvature units. Each of the 24 simplices then contributes $3(V/24)b_a b_b$ to its signed source entry $S_{ab}$ in the equation $L+Jd=S$. All internal edge contributions are accumulated before projection.

Isotropy leaves the temporal planes $\mathcal R_{0i0i}=P$ and spatial planes $\mathcal R_{ijij}=Q$. The projected equations are $3Q=8\pi\rho,\ 2P-Q=0$. On each tilt the exact-rational source gives $P=1,\ Q=2$ for the chosen normalization. Direct geodesic sampling leaves a nonzero raw residual. Solving on five edge directions cancels all 15 residuals on both tilts. Linearity at this curvature order allows arbitrary finite local density. All calculations here concern regular patches on either side of the material boundary. [Dust variation and solve](field.py) · [Both rational solutions](results/field.json)

For homogeneous dust of scale $a$, $P=-\ddot a/a$, $Q=(\dot a^2+k)/a^2$, and conservation gives $\rho a^3=\rho_0$. Use $R_s=2GM/c^2$ as length and $R_s/c$ as time from here on. An initially resting shell labelled $q$ has $R(q,T)=q a(T)$, enclosed gravitational mass fraction $\mu=(q/q_s)^3$, and initial surface label $q_s=10$. The equations give

$$
\ddot R=-\frac{\mu}{2R^2},\qquad \dot R^2=\mu(1/R-1/q),\qquad
B(q)^2=1-\mu/q.
$$

$B$ is the local change of areal radius per unit comoving radial ruler length. The mass label includes binding energy, and the spherical gravitational mass uses $4\pi\rho R^2\,dR$. In vacuum $\mu=1$. The smooth spherical vacuum has $A(R)=1-1/R$. At the surface the interior and exterior give the same $R,\dot R$ and $B_s=\sqrt{A+\dot R^2}$. The angular extrinsic curvature on either side is $B_s/R$, and both proper-time components vanish because the surface falls freely. Thus the continuum matching introduces no stress layer. Falling coordinates give a regular radial clock law at $A=0$. This uses the isolated future collapse continuation. Consistency at leading curvature order and this continuum match leave the nonlinear four-cell gluing and stability problem open. [Oppenheimer and Snyder](https://journals.aps.org/pr/abstract/10.1103/PhysRev.56.455) · [Finite-rest-radius collapse](https://doi.org/10.3389/fspas.2016.00029) · [Misner and Sharp](https://doi.org/10.1103/PhysRev.136.B571)

## Local work, matter and light

For a budget construction, begin with ordered shells, local clocks synchronized at release, $R=q,\ U=0$, and conserved shell mass increments. Each interface holds the enclosed sum, obtained by adding adjacent increments in the initial data. Vacuum relays at $q>q_s$ start at rest with the same enclosed mass. No matter is added subsequently. The clock time $T$ is that of these falling relays, and the order of the shells remains single-valued through the emissions.

Put $x=\mu/R,\ x_0=\mu/q$. For any differentiable increasing response $F$ in this family, choose a local work law, a clock normalization and a rule for carrying a radial ruler along the fall,

$$
 U_2^2-U_1^2=F(x_2)-F(x_1),\quad
 \dot R=U,\quad \dot U=-\frac{\mu F'(x)}{2R^2},\quad
 B^2=1-F(x_0),\quad \dot B=0 .
$$

The force equation at rest selects immediate inward fall. The work telescopes exactly under subdivision. A single radial carrier law serves clocks, test masses and light. Let $v=(dR/dT-U)/B$ be motion relative to a falling relay. In local light-speed units the clock uses $dC/dT=\sqrt{1-v^2}$ and light can use either limiting direction $v=\pm1$. Equivalently a packet of rest mass $m_0$ and momentum conjugate to $R$ has Hamiltonian $H=Up+\sqrt{m_0^2+B^2p^2}$. Massive comoving matter with $p=0$ stays on the falling relay. The fastest outward and inward fronts have $\dot R_\pm=U\pm B$. The physical postulates are the radial work, the transport of $B$, the local quadratic clock law and its application to every signal. This constructs a radial causal geometry from shell data while assuming a local Lorentz clock relation. The complete general Hajduch calculation already takes Lorentzian four-cells as input.

The sign of outward area growth is the sign of $B+U$ at $R>0$. Its product with $B-U>0$ is $B^2-U^2=1-F(x)$. The inward front has negative area growth throughout the collapse. For $F=x$ the marginal surface follows at $R=\mu$, which restores $R=2Gm/c^2$. The response and the clock rule give the scale without a separate instruction to stop forwarding at that radius. For the project’s earlier relay counterexample take precisely the same $F=x$ through $x=1/2$, followed by $F=1-1/(4x)$. Value and first derivative match. Both directions still use the same local light speed, but now $1-F>0$ at every finite positive radius. [Original relay responses](../../foundations/process_budget/horizons.md) · [Spherical marginal-surface criterion](https://doi.org/10.1103/PhysRevD.53.1938)

There are two ways to locate the physical price of saturation. First, if the initially uniform ball must remain homogeneous, the fractional shell acceleration at a common scale is $\ddot a=-F'(q^2/(q_s^3a))/(2q_s^3a^2)$. Equality on every shell, down to arbitrarily small $q$, forces $F'(x)=F'(0)=1$ over the sampled compactness range. Hence $F=x$ there. Homogeneity at release alone permits the alternative. At a hypothetical common scale $a=1/10$ its outer shell has only one quarter of the inner $q=5$ shell’s fractional acceleration. Actual shells remain ordered before first central focusing. At any common $a$, $\dot a^2=q_s^{-3}\int_1^{1/a}F'(x_0 y)\,dy$ decreases with initial $q$ for the saturating law. Outer shells take at least as long to reach any given fractional radius. Vacuum shells are ordered because the inward acceleration at smaller $R$ has equal or greater magnitude.

Second, the geometric mass inferred from the fronts in the vacuum exterior is proportional to $R F(1/R)$. Its radial derivative is $F-xF'$. This is zero on the smooth Hajduch vacuum branch and equals **$1/2$** for the saturating law at $x=1$. Although the source mass labels are conserved, that exterior would require additional stress in the smooth field equations. This is a counterexample for the budget hypothesis, and an explicit failure against the sourced-interior/vacuum-exterior field calculation. [Executable work and mass checks](../../simulator/test_spherical_collapse.py)

## Two time stamps for every emitted flash

In the vacuum region write $A=1-F(1/R)=B^2-U^2$. The local clock law gives the radial interval $-dT^2+(dR-UdT)^2/B^2$. Wherever $A>0$, it admits the static time differential $dt=dT/B+U\,dR/(AB)$. For example in shell labels its two coefficients are $B/A$ and $U R_q/(AB)$. Their cross derivatives agree by $\dot B=0,\ 2UU_q=2BB_q-A'R_q,\ \dot U=-A'/2$. Thus the exterior is stationary as a consequence of this work and ruler prescription. A signal moving outward has constant $t-\int dR/A$. Along the surface, successive emissions change that constant by $dT/(B+U)$. At fixed detector radius $D$, its proper clock advances by $K=\sqrt{A(D)}$ times the change in that constant. The same derivation also gives the weak stationary clock rate $\sqrt{1-F(x)}=1-x/2+O(x^2)$, as used for Gravity Probe A together with the local kinetic and radio terms.

Set $E=\sqrt{1-1/10}$, $z=-U/E$, $K=\sqrt{1-1/100}$. $z$ is a convenient coordinate for the surface’s computed work. If $W=(1/10+E^2z^2)^{-2}$, the two clock increments are

$$
 dT=2E W\,dz,\qquad dC_D=\frac{2K W}{1-z}\,dz .
$$

For the linear response $R=1/(1/10+E^2z^2)$. For saturated work beyond $z=2/3$, one instead obtains $R=4E^2(1-z^2)$, $W=4$. The receiver clock is zeroed on first reception and scaled to ticks after integration. The linear branch reaches $z=1$ at positive radius, and every future causal path from its surface at or inside $R=1$ is confined if the isolated exterior persists. In falling coordinates $U+B\le0$ there and $R=1$ is an invariant outgoing characteristic. Faster local signals or a later opening would require additional future conditions. The saturated branch has $z<1$ for all regular emissions. [Finite work cells](collapse.py)

An independent GR calculation puts $q_s=10,\ y=\tan(\eta/2),\ k=\sqrt{q_s-1}=3$ in the dust cycloid. It gives $R=q_s/(1+y^2)$ and $T=q_s\sqrt{q_s}[\arctan y+y/(1+y^2)]$. Integrate Schwarzschild coordinate time with $dt/dT=E/A$, subtract the outgoing tortoise distance $R+\log(R-1)$ and use the same first-arrival zero. For $y<k$,

$$
 \frac{C_D}{K}=k(q_s+2)\arctan y+\frac{k q_s y}{1+y^2}
 +q_s-R+\log\!\left[\frac{k^2(1+y^2)}{(k-y)^2}\right].
$$

The reference inverts its own emitter clock for each flash. A separate analytic check for saturated work starts at $T_j=T(y=2)$. With $T_* = T_j+8E/3$, the subsequent receiver increment is $8K\log[(T_*-T_j)/(T_*-T)]$. The logarithm follows from constant proper acceleration in this part of the alternative. [Independent inversion and timing controls](reference.py)

## An identical matter history with a different escape record

Keep the linear-work masses, $R(q,T)$, $U$, and all comoving clock rates. Change the ruler supplied to the same massive and massless carrier Hamiltonian to

$$
 B_*^2=B^2+x-F_{\rm sat}(x).
$$

Initially $B_*=B$ everywhere. Above $x=1/2$, $B_*\ge B$, and $B_*^2-U^2=1-F_{\rm sat}(x)>0$. The alternative changes proper radial distances once that regime is reached. Even a region populated by identical comoving dust trajectories can therefore route light differently under the budget assumptions. This alternative also fails the geometric vacuum mass test above.

The central flash makes the distinction precise. On the homogeneous branch let $\sin\chi=q/q_s^{3/2}$, so $\chi_s=\arctan(1/3)$ at the surface. The interior radial law gives $d\chi/d\eta=+1$ for outgoing light and $T=q_s^{3/2}(\eta+\sin\eta)/2$. Crossing one cell in $\chi$ costs exactly its angular width in $\eta$. The widths add to $\chi_s$ on any shell partition. The marginal surface occurs at $\eta_H=\pi-2\chi_s$. Following this last ray backward to the center gives $\eta_c=\pi-3\chi_s$ and $T_c=47.410972474251\ldots$. Earlier radial rays reach the surface outside $R_s$ and propagate to arbitrarily distant radii. Later rays either reach the trapped surface or end at dust focusing. With the radial front the fastest local channel and the prescribed future, this identifies the central endpoint of the model’s event horizon. [Interior ray and event clocks](results/events.csv)

At emission time $T=47.5$, all the dust and its exterior are still on the shared response. The surface first reaches $x=1/2$ at $47.6602272083\ldots$. The smooth ray reaches the surface at $T=49.0261615198\ldots,\ R=0.9606403241\ldots$, before focusing at $49.6729413290\ldots$. The deformed-ruler ray obeys $dq/dT=B_*/R_q\ge B/R_q$ at every material event. Comparison of the scalar characteristic equations puts that ray at the surface no later, hence at radius above $4/5$. In vacuum, starting from any emission radius $R_e>0$, its outward speed while $R\ge R_e$ satisfies

$$
 U+B_*=\frac{1-F_{\rm sat}(1/R)}{B_*+|U|}
 \;\ge\; \frac{1-F_{\rm sat}(1/R_e)}{2(1+1/R_e)}>0 .
$$

Here $|U|\le\sqrt{1/R}$ and $B_*\le\sqrt{1+1/R}$. For $R_e\ge4/5$ the bound is $2/45$. The remaining travel to the detector takes at most 2,232 units of falling-relay time. This proof assumes the vacuum tracer congruence continues outside the flash with no later ejecta or incoming disturbance. In that region the linear dust trajectories are ordered and are supplied by progressively more distant initial tracers. The constructed alternative thus delivers this particular flash to the receiver in finite time even with identical past records everywhere at emission. [Exact bound and the opposite outcomes](../../simulator/test_spherical_collapse.py)

## What selects the ruler if vacuum is stationary?

There is a stronger conditional result. Keep the two local clock and light branches related by the quadratic speed budget. Suppose the exterior has a common time translation and that freely falling test matter follows the same proper-clock action. On any interval admitting stationary clocks write the resulting radial interval in diagonal areal coordinates as $-A(R)dt^2+H(R)dR^2$. Initially stationary clocks at two weak-field release radii $q_1,q_2$ calibrate $A_i=1-1/q_i$ against the same distant clock. A free tracer released from $q_i$ conserves $A\,dt/dT=\sqrt{A_i}$. At a common radius the squared proper radial speeds therefore satisfy

$$
 U_i^2=\frac{A_i-A(R)}{A(R)H(R)},\qquad
 A H=\frac{A_2-A_1}{U_2^2-U_1^2},\qquad A=A_1-(A H)U_1^2 .
$$

If both work histories give $U_i^2=1/R-1/q_i$, the two equations force **$AH=1,\ A=1-1/R$** throughout the connected static interval sampled by the tracers. In falling coordinates the reciprocal radial metric is $B^2-U^2=1/H=A$, so $B^2=1-1/q_i$ follows. At $R=3/2$ two releases at 10 and 20 give $A=1/3$, while the deformed ruler gives $B_*^2-U^2=3/8$. Continuing the static reconstruction to $R=4/5$ would require a negative squared stationary clock rate. A positive stationary-clock branch extending to the center is incompatible with these two work histories. Existence of the continued falling solution and its global escape boundary use the separate arguments above.

Thus the identical-matter counterexample gives up stationarity of the effective exterior in its strong region. The saturating-work model can keep stationarity because its matter trajectories change. This two-release argument fixes the exterior ruler from physical assumptions independently of fitting a light curve. A derivation of vacuum stationarity and universal free-fall work from the finite budget variables would give those assumptions a physical origin. [Exact two-release test](../../simulator/test_spherical_collapse.py)

## Precision of the finite record

The cell clock quadratures use integers and fractions. Split at the join and at the marginal phase. On a phase panel $[a,b]$, write $d=1/10+E^2a^2$. The normalized derivatives of $1/(1/10+E^2z^2)$ up to order four have absolute bounds $c_0=1/d,\ c_j=(2E^2 b\,c_{j-1}+E^2c_{j-2})/d$, where $c_{-1}=0$. Convolving this sequence with itself bounds the derivatives of $W$. For the receiver multiply by the corresponding coefficients $(1-b)^{-j-1}$ of the pole factor. These are uniform bounds over the panel. If $C_4$ bounds the fourth derivative divided by $4!$, one Simpson panel has error at most $C_4(b-a)^5/120$. The rational lower and upper sums round outwards at every step. The final partial receiver panel always ends strictly before its pole.

Monotone source-time brackets locate a flash. Bisection either reaches its stated phase tolerance or uses the positive lower bound on $dT/dz$ to convert the remaining time uncertainty into a phase bracket. On any compact pre-marginal emission interval the derivatives are bounded and $dT/dz$ has a positive minimum. With $n$ cells per unit phase, the summed panel error is $O(n^{-4})$, the rounding grid is $1/(10^{12}n^5)$, and the inversion tolerance is $1/(10^5 n^4)$. These give finite termination for a prescribed positive tolerance on a fixed escaping flash by repeated doubling. The pole prevents a uniform receiver error bound over emissions arbitrarily close to the crossing. The independent GR checks use rational square-root, arctangent and logarithm enclosures. The quoted widths apply to the **reduced radial clock record**. A four-dimensional field discretization error or an observational error requires its own bound. [Quadrature and clock inversion](collapse.py) · [Refinement of every pulse](results/refinement.csv)
