# Can material under load hide its own gravity?

[Protocol](protocol.md) · [Starting work](../derivation.md) · [Material clock](../../../../foundations/local_dynamics/contact_clock/derivation.md) · [Assumptions register](../../../../repo/publication/diligence/assumptions.md)

The question is whether one physical mechanism can set a clock, the size of matter, and the speed at which signals travel between events. A second question tests that same proposal inside a gravitating body. Can an external observer tell how the body supports its weight by watching it fall?

## One extra relation and its cost

Let $t$ label the common history. Normalize its units with a distant resting clock. In isotropic coordinates take $G=c=1$ and the vacuum load $u=q/r$ with active mass length $q$. Keep the earlier linear link work and isolated outer boundary. For $n$ equal physical stages let $x=u/(2n)$, $0\le u<2$. Moving $b=Nx$ units of supply to demand gives clock fraction

$$
f=\left(\frac{1-x}{1+x}\right)^n .
$$

Suppose a support's tension is proportional to the number of ordered pairs consisting of one supply opportunity and one unit of required work. The normalized pair count is $(N-b)(N+b)/N^2=1-x^2$. This uses the symmetry of the two roles. Symmetry alone allows many even functions. The alternatives are constant tension, one pair factor for the entire support, and a product of one factor per stage. Thus $T=(1-x^2)^k$ with $k=0,1,n$. The new physical postulate is that each counted pair contributes the same reversible work per coordinate length. The microscopic reason is open. We knew the desired exterior before trying the product.

In a uniform region trap a fixed wave occupation between two ends. Take the coordinate signal speed $s$ relative to its unloaded value. In units set by the unloaded length and wave energy the reversible energy of this ruler is

$$
E(L)=s/L+TL,\qquad E(L)-2\sqrt{sT}=\frac{T}{L}(L-\sqrt{s/T})^2 .
$$

Assume the relaxed object has the same energy fraction as the counted clock, $\min E/2=f$, and that the trapped signal is the one used for propagation outside. These are independent postulates. The uniquely selected speed, equilibrium coordinate length and conversion to physical length are then

$$
s=f^2/T,\qquad L_*=f/T,\qquad h=1/L_*=T/f .
$$

A resting observer clocks one local unit in $1/f$ coordinate time units and measures $h$ local lengths per coordinate length. The measured speed is $hs/f=1$. This recovers the local light calibration as a consequence of the energy matching. It does not derive a propagating front from microscopic dynamics. In particular, independent service at both endpoints would impose $s=f^2$ and force $T=1$ in this example. The variable tension alternatives require a different microscopic transport rule.

With one transfer and one pair, $h=(1+u/2)^2$. This reproduces the Schwarzschild static exterior with the counted clock. **The pair assumption still carries functional information.** For any desired ruler $h$ one could define $T=fh$. A predictive explanation must specify the material before measuring its length and keep it through other tests. The standing wave and our model of stellar matter are different materials assumed to share the same $f,h$.

## How to measure that history

For the orbital comparison assume isotropic long-wavelength matter with dispersion $E^2=m^2 f^2+s^2|\mathbf p|^2$. Its Legendre transform gives $-m\sqrt{f^2-h^2 v^2}$. The zero-mass rays have index $h/f$. This imports the continuum form of the kinetic relation and geometric optics. The earlier [two-direction wave model](../../../../foundations/local_dynamics/contact_clock/derivation.md#what-a-moving-clock-predicts) motivates the form in one dimension. The [orbital equations, camera, spectrograph and critical ray](../../../../repo/publication/clock_case/math.md) follow with

$$
A=-\partial_u\log f=\frac{1}{1-x^2},\qquad
B=\partial_u\log h=A\left(1-\frac{ku}{2n^2}\right).
$$

The limiting alternatives have $f=e^{-u},h=e^u,A=B=1$. Every rule has $\beta=\gamma=1$ at the tested weak order. The critical impact in units of $q$ is the minimum of $h/(uf)$, with $u(A+B)=1$. Directly differentiating $h/f=(1+x)^{2n+k}/(1-x)^{2n-k}$ gives the positive increasing sum $(2n+k)x/(1+x)+(2n-k)x/(1-x)$. This crosses one before $u=1$. We also minimize the expression directly in decimal arithmetic.

## When total work is the inertia

Retain the [earlier static work and motion assumptions](../derivation.md#a-finite-settled-body). A matched terminal includes the exterior field energy, and the background load is zero. Sum the positive layer charges $dq_i$ to get $q$. In a volume layer set $V_i=h_i^3(r_i^3-r_{i-1}^3)$, absorbing the common volume factor, and $P_i=-dE_i/dV_i$. Write $e_i=f_i E_i$ and $p_i=3f_iP_iV_i$. For a separately supported surface replace the volume by $\ell_i=h_i r_i$ and take $p_i=-f_i\ell_i\,dE_i/d\ell_i$. The two materials respond to different strains. In either case varying each load and then scaling all radii in the stationary work gives

$$
dq_i=A_i e_i+B_i p_i,\qquad
F=\sum_i p_i=\frac12\sum_i u_i\,dq_i,\qquad W=F+\sum_i e_i .
$$

Here $F$ is the field energy. The last equality for $F$ follows from the quadratic link work by summation by parts. The envelope derivative against an imposed ambient load gives passive charge $q$. Identifying the whole slowly translating inertia with $W$ gives acceleration proportional to $q/W$. The [earlier closed-body boost argument](../moving_shell/derivation.md) motivates this assumption. A static derivation cannot establish it for a rotating star.

Eliminating $e_i$ gives an exact check on both star solvers,

$$
\frac Wq-1=\frac{2kJ-M}{4n^2},\qquad
J=\frac1q\sum_i u_i p_i,\qquad M=\frac1q\sum_i u_i^2\,dq_i .
$$

For $k=0$ this gives the previous excess in free fall. For $k=1$ it cancels on **every single shell** because $2J=M$. The step from one shell to many is decisive.

## A restriction for every smooth clock and ruler in this action

Allow any positive smooth $f,h$ normalized to one with $A(0)=B(0)=1$ and $A>0$. Put $H=1/A-1$ and $D=1-B/A$. The previous elimination gives $W-q=\sum(H_i\,dq_i+D_i p_i)$. Universal equality on single shells requires $H(u)=-uD(u)/2$. For two distinct concentric surfaces of charges $m,n'$ at $a<b$, the inner load is $u_1=m/a+n'/b$ and the outer load $u_2=(m+n')/b$. A radius variation gives $p_1=m^2/(2a)$ and $p_2=((m+n')^2-m^2)/(2b)$. Hence

$$
W-q=-\frac{mn'}{2b}\,[D(u_1)-D(u_2)] .
$$

If all such stationary preparations in a connected weak interval are allowed, $D$ must be constant there. For any small $u_1>u_2>0$ choose $a/b<u_2/u_1$ and solve for positive charges. The required surface energy can be realized locally by a positive constant plus an inverse-length term at sufficiently small loads. Then $D(0)=0$ forces $H=D=0$ and integration gives **$f=e^{-u}$ and $h=e^u$** on that interval. Both suffice for arbitrary numbers of layers. This extends the [fixed reciprocal ruler result](../derivation.md#which-rate-removes-the-interior-dependence) to a freely chosen ruler within the specified static action. Stronger loads require the same reachability argument. No experiment here imposes exact universality for all prepared surfaces.

That conditional uniqueness matters. If one also extends the exponential law through the critical orbit, its spherical shadow exceeds Schwarzschild by $2e/(3\sqrt3)-1$. The [published shadow test](../../../../repo/publication/clock_case/README.md) already shows why the choice of stellar calibration matters. The weak-interval argument alone cannot extend the law to the photon orbit.

## Same active profile, opposite signs

Take unit outer radius, $Q(r)=q r^d$ with $2<d\le3$, and $u=q(d-r^{d-1})/(d-1)$. For separate surfaces the stress measure is $dp=Q\,dQ/r$. In a volume the pressure conjugate to coordinate volume is $\pi(r)=\int_r^1 Q\,dQ/(3s^4)$ and $dp=3\pi\,d(r^3)$. Here $dp$ denotes contributions to the sum of stresses. These expressions follow from varying each radius at fixed loads. For a finite cut use the difference of the two squared enclosed charges divided by two in place of $Q\,dQ$. These two material laws remain different as the cells shrink.

For uniform active density, $d=3$, integration gives $M=51q^2/35$. The surface and volume values of $J$ are respectively $24q^2/35$ and $27q^2/35$. Thus with $n=k=1$,

| Material | $W/q-1$ | Sign of $q/W-1$ |
| --- | ---: | --- |
| Single shell | $0$ | zero |
| Distributed surfaces | $-3q^2/140$ | faster fall |
| Distributed volume | $+3q^2/140$ | slower fall |

For an arbitrary outer radius replace $q$ here by $q/R$. These are model counterexamples with reconstructed supports. No part of this table measures a star's internal pressure.

## A direct calculation without assigning the profile

For proper rest density $\rho$, pressure $P=K\rho^\Gamma$ and energy density $\epsilon=\rho+P/(\Gamma-1)$, a radial variation gives $(fh^3P)'=-QQ'/(4\pi r^4)$ with primes now denoting radius derivatives. Substituting the load equation yields

$$
Q'=4\pi r^2 fh^3(A\epsilon+3BP),\quad u'=-Q/r^2,\quad
P'=A(\epsilon+P)u',\quad f(u)\frac{\epsilon+P}{\rho}=f(u_s).
$$

The surface has $P=0,u_s=Q_s/r_s$. Start at zero enclosed charge and prescribed central log enthalpy $a$. Normalize lengths by $L^2=a/(4\pi\rho_c)$ and charge by $aL$. Shoot for the surface load. One integration follows radius. The other follows the decrease in log enthalpy using squared radius and charge divided by radius. Compare both direct work integrals, including the exterior $Q_s^2/(2r_s)$, to the moment identity. Both use the same material equations and numerical library. The second coordinate checks numerical consistency internally.

For a common dwarf response with positive stress and $0\le u\le U_*$, the identity gives $-U_*^2/(4n^2)\le W_I/q_I-1\le k U_*^2/(4n^2)$. Compare the resulting interval of $(W_I/q_I)/(W_P/q_P)-1$ with the [observed absolute limits](../limits.csv). A signed estimate for a negligibly bound dwarf is recorded separately. Keep the two Nançay fits on the same arrival series. None of these conditional calculations identifies a unique material for PSR J0337+1715.
