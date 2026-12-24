# From two local clocks to a timing orbit

[Results](README.md) · [Code](radial.py) · [Observer and spin](timing.py) · [Prior moving pair](../../../foundations/local_dynamics/contact_clock/recoil/derivation.md) · [Hajduch proposal](../../../foundations/five_dimensional_model/five_dimensional_process_model.md)

## Objective state and scope

Prepare a bound, slowly moving pair. Use the empty radar convention at infinity, $GM=c=1$, and the system centre of energy at rest. Each supported [stellar shell](../motion/rotation.md) carries rest material, pressure where specified and angular momentum. The [angular exchange](../transfer/exchange.md) transports changes between neighbours. Use its stationary moment of inertia for the first spin correction. At separations large compared with both stars the assumptions here replace each body by its total mass and spin. Internal binding must travel with the body. Ignore tidal and spin-squared terms. Let $a=m_A/M$, $b=1-a$, $\eta=ab$. Divide energy above rest, action and angular momentum by the reduced mass, with the appropriate factors of $GM$ for length and time. Denote the reduced energy and angular momentum by $E,j$.

Each endpoint samples the other along null paths. Use only the even, conservative part of that kernel here. Incoming radiation and the dissipative response require a separate rule. A time-symmetric action by itself cannot implement the requested causal initial-value evolution. The observer counts pulses of A in barycentric time. The radar projection, emission clock and changing spin direction enter different parts of that record.

## What the linear exchange and the static clock fix

The scalar product of the two empty-chart four-velocities fixes the [assumed moving weight](../../../foundations/local_dynamics/contact_clock/recoil/derivation.md) to $K=2(U_A\cdot U_B)^2-1$. Including both clock measures in coordinate time gives $1+3(v_A^2+v_B^2)/2-4\,\mathbf v_A\cdot\mathbf v_B$ through quadratic order. The spatial Green function of the even light kernel is $\cos(\omega r)/r$. Its second term gives $-\tfrac12\int r\,\partial_t\rho_A\,\partial_t\rho_B$ in the interaction, with both spatial integrals understood. Integrate the two moving point densities by parts. The mixed Hessian of separation adds

$$
\frac{\mathbf v_A\cdot\mathbf v_B-(\mathbf n\cdot\mathbf v_A)(\mathbf n\cdot\mathbf v_B)}{2r}.
$$

The static clock has $f=1-u+u^2/2+\cdots$ for $u=1/r$ in either exterior. Assume the quadratic interaction is a symmetric cubic polynomial in the two masses with no additional mass-ratio function. The probe limit then fixes $-G^2m_A m_B M/(2r^2)$ in ordinary mass units with $c=1$. This polynomial assumption and the absence of independent internal structure terms matter. The clock alone constrains only the probe limit.

Using Newtonian centre velocities in the correction gives $L=v^2/2+u+L_1$, with

$$
L_1=A v^4+Buv^2+Cuv_r^2-Q u^2,\qquad
(A,B,C,Q)=((1-3\eta)/8,(3+\eta)/2,\eta/2,1/2).
$$

This recovers the first post-Newtonian conservative relative Lagrangian. For context see [Friedman and Uryū on relativistic interactions](https://arxiv.org/abs/gr-qc/0510002) and the [standard eccentric dynamics](https://arxiv.org/abs/gr-qc/0407049). At fixed canonical momenta $H_1=-L_1(\mathbf p)$. On a Kepler orbit $p^2=2(E+u)$, $p_r^2=p^2-j^2u^2$ and $j^2\langle u^3\rangle=\langle u^2\rangle=(-2E)^{3/2}/j$. Hence the $j$-dependent secular Hamiltonian is $-(4A+2B+C-Q)\langle u^2\rangle$. Its derivative at fixed Kepler action divided by the mean motion gives the excess angle per revolution in units of $2\pi$,

$$
 k=(4A+2B+C-Q)/j^2=3/j^2 .
$$

Omitting the delay term gives $3+\eta/2$ in the numerator. Omitting the quadratic clock gives 3.5. Removing the velocity cross term in the endpoint weight gives $3-8\eta$. The [axis comparison](README.md) tests these changes one at a time. Other completions might compensate a missing term.

## One family of higher-order continuations

Use $g=-\eta p_r/2$ as the first-order canonical generator, so $R=r-\eta/2$ and $H_1$ acquires $\{g,H_0\}$. In this isotropic momentum gauge let $u=1/R$. Then

$$
H_1=-A p^4-(3/2+\eta)u p^2+(1+\eta)u^2/2,\qquad
p_R^2=P_0+F_1u+(F_2-j^2)u^2+F_3u^3+\cdots .
$$

Solving this Hamiltonian order by order gives $P_0=2E+(1-3\eta)E^2$, $F_1=2+(8-2\eta)E$, $F_2(0)=6$ to the required orders. Set $h=1+\eta E$, $w=1+E+\eta E^2/2$. Empty relativistic two-body kinematics gives $P_0=(w^2-1)/h^2$. Use $F_1=2(2w^2-1)/h$ in the continuation. Only its first two coefficients enter the result. Compare the [effective energy map](https://arxiv.org/abs/gr-qc/9811091) and [radial action approach](https://arxiv.org/abs/1911.09130).

A new assumption is to scale the local momentum by $h$ and evaluate the static spatial ruler $H$ and clock $f$ at $z=hu$ for the effective relative energy $w$,

$$
h^2 p^2=H(z)^2\{w^2/f(z)^2-1\}.
$$

The alternating exterior uses $H=(1+z/2)^2$, $f=(1-z/2)/(1+z/2)$. The exponential uses $H=\exp z$, $f=\exp(-z)$. Two controls change the nonlinear coefficients only. Retain the polynomial through the terms used in the advance.

| Branch | $F_2$ | $F_3(0)$ |
|---|---|---|
| `alternate` | $(15w^2-3)/2$ | $17/2$ |
| `exponential` | $8w^2-2$ | $28/3$ |
| `dressed` | $(15w^2-3)/(2h)$ | $17/2$ |
| `reference` | $(15w^2-3)/(2h)$ | $17/2-5\eta$ |

The last row reproduces the GR second-order invariant advance. The `first` control omits the second-order advance and keeps spin. The higher coefficients are hypotheses or reference choices. A local nonlinear exchange between moving sources still has to select them. The stationary stellar profiles and angular/optical laws are held as common inputs across branches. In particular a change of orbital continuation does not construct an exponential stellar interior.

## Map the orbit to the clock used by the observer

Write $y=-2E$, $x=n^{2/3}$, with $n$ the radial mean motion in mass units. In this section $x$ is the squared speed parameter, distinct from the projected time called `x` in the timing code. At first order $R=A_R(1-e_*\cos U)$ with $A_R=F_1/(-2P_0)=y^{-1}[1-(7+\eta)y/4]$. Differentiating the radial action in energy gives $dt/dU=(P'_0R+F'_1)/(2\sqrt{-P_0})$ to the orders needed. Its mean and cosine coefficient imply

$$
n=y^{3/2}[1-(15-\eta)y/8],\quad
e_t/e_*=1-(4-\eta)x,\quad
x(A_R+\eta/2)=1-(3-\eta/3)x .
$$

The last expression returns to $r=R+\eta/2$ for the physical projected orbit. Use centre weights $m_i(1+v_i^2/2-Gm_j/(2r))$ in ordinary mass units. A's position along the separation is multiplied by $b+\eta(a-b)(v^2-1/r)/2$. The cosine coefficient relative to the mean gives $e_{r,A}=e_*[1-a^2x/2]$. At this order the true-angle eccentricity is $e_*$. The periodic clock term follows by integrating $d\tau_A/dt=1-v_A^2/2-b/r$ and removing the mean. It gives $e_{T,0}=e_t[1+b(1+b)x]$. The [Damour–Deruelle timing convention, Eqs. 21–37 and Appendix A](https://www.ihes.fr/~damour/Conferences/DamourDeruelleAIHP86.pdf#page=11) absorbs the radial difference, $e_T=e_{T,0}+e_*-e_{r,A}$. Thus the clock amplitude in physical seconds and deformation are

$$
\gamma=\frac{e_T x b(1+b)}{n_{\rm physical}},\qquad
\delta_\theta=e_*/e_T-1=d\,x,\quad d=4-\eta-b(1+b)-a^2/2
=\tfrac72 a^2+6\eta+2b^2 .
$$

For $D=1-e_T^2$ the turning points give $j^2=D/x+S+O(x)$ with $S=6-(15-\eta)D/3-2d e_T^2$. At fixed $E$ the first variation in $F_3$ follows from integrating $u^3/(2p_R)$ between the two outer turning points, using $u=1/R$. This yields

$$
I_r=\frac{F_1}{2\sqrt{-P_0}}-\sqrt{j^2-F_2}+
\frac{F_3F_1}{4(j^2-F_2)^{3/2}}+\cdots,\quad
k=-\partial_j I_r-1
=\frac{3x}{D}+x^2\left[\frac{13.5+1.5F_3(0)-3S}{D^2}
-\frac{F_2'(0)}{4D}\right]+\cdots .
$$

For the reference this gives $3/j^2+\tfrac32(5-2\eta)E/j^2+\tfrac{15}{4}(7-2\eta)/j^4$ through this order. The [test](test_radial.py) also compares to the independent timing expression. Direct 48-digit quadrature integrates the truncated polynomial at four binding scales $10^{-4}$ through $10^{-7}$, with 16 to 256 midpoint nodes and a turning-point substitution. Over 396 settings the largest difference between the extrapolated and analytic coefficients is $6.09\times10^{-12}$ or less. This checks the calculation conditional on the mass shell and observer map. It places no bound on omitted physics.
