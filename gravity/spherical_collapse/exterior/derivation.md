# A spherical vacuum law from falling clocks and radial light

## What survives projection of the general field

Use units $G=c=1$ in the field equations. A shell has area $4\pi R^2$. In the two radial directions use a synchronized, freely falling clock frame $n=\partial_T$ and a unit outward ruler $e=L^{-1}\partial_q$, with $R_q>0$. Define $U=n(R)$, $B=e(R)$, $A=B^2-U^2$, and the radial Hessian $H_{ab}=\nabla_a\nabla_b R$. The angular curvature is $D=(1-A)/R^2$. The remaining independent radial curvature is $J=\mathcal R_{0101}$. These definitions allow an initially time-dependent exterior.

The general Hajduch edge stencil gives a curvature operator on 15 edges and a ten-component metric projection. Insert $\mathcal R_{a i b i}=-H_{ab}/R$ for each angular direction $i=2,3$ and $\mathcal R_{2323}=D$. On each of the two principal tilts the projected orthonormal covariant equations are

$$
\begin{aligned}
G_{00}&=-2H_{11}/R+D, & G_{01}&=-2H_{01}/R,\\
G_{11}&=-2H_{00}/R-D, & G_{22}=G_{33}&=J-H_{00}/R+H_{11}/R .
\end{aligned}
$$

The other mixed components vanish by symmetry. For pressureless comoving dust only $G_{00}=8\pi\rho$ is sourced. The two independent curvature columns $(J,H_{00}/R,H_{01}/R,H_{11}/R,D)=(3,0,0,-3,0)$ and $(-2,-1,0,1,2)$ span this solution space, with $8\pi\rho=6,0$ respectively. Linear combinations allow independent local density and enclosed mass. The first column uses the same proper-length matter variation on 24 simplices as the parent dust study. The raw edge residual has rank two on each tilt. Five edge corrections cancel all 15 residuals for both columns exactly. This is a local first-curvature-order statement. The two tilts, regular tangent cells, and the matter variation are explicit hypotheses. [Spherical assembly](field.py) · [Rational corrections](results/field.json) · [General edge operator](../../orbits/mercury/field.md)

In the falling frame $H_{00}=\dot U$, $H_{01}=\dot B$, and $H_{11}=B_q/L-(\dot L/L)U$. Define $\mu=R(1+U^2-B^2)$, equal to twice the geometric mass in these units. The zero flux and radial pressure equations give

$$
\dot B=0,\qquad \dot U=-\frac{\mu}{2R^2},\qquad \dot\mu=0.
$$

Differentiating $\mu$ radially and using $U_q=\partial_T(LB)$ gives $\mu_q=8\pi\rho R^2R_q$. Thus **both** derivatives of $\mu$ vanish in empty space. A moving pressureless surface can have interior density up to its edge. Matching $R,U,B$ there matches its induced metric and angular extrinsic curvature, and its normal acceleration on both sides is zero. This uses a surface without a stress layer and zero cosmological constant. A cosmological constant or matter flux changes the question. [Misner and Sharp](https://doi.org/10.1103/PhysRev.136.B571) · [Hayward](https://doi.org/10.1103/PhysRevD.53.1938)

In the remaining calculations use $R_s$ and $R_s/c$ as length and time. Then $\mu=m/M$ with $\mu=1$ in the common exterior. On any ordered comoving shell the work steps $U_2^2-U_1^2=\mu(1/R_2-1/R_1)$ add exactly across subdivisions. The force at rest selects immediate inward fall. The initial data give $B^2=1-\mu/q$.

## From two local light readings to a time symmetry

Let $\nu$ be a photon's frequency against a falling local oscillator and $k_\pm=\nu(n\pm e)$ its future radial null tangent. The same light and proper-clock law transports this normalization affinely, as in geometric optics. This is a physical assumption about how one oscillator compares its phase with the next. At any event in the untrapped exterior define

$$
Q_\pm=\nu(B\pm U)=\pm k_\pm(R).
$$

These are positive on the annulus. A local radial boost gives $U'=\gamma(U+vB)$, $B'=\gamma(B+vU)$ and $\nu'=\gamma(1\mp v)\nu$. The products are invariant and add for packets on the same branch. An invariant quantity can still change along a ray. For example, any function of $A$ times $Q_\pm$ has the same boost invariance.

For the smooth field the two null projections give $G_{\pm\pm}=-2(H_{00}\pm 2H_{01}+H_{11})/R=0$ at unit local frequency. Affine transport then gives $dQ_\pm/d\lambda=\pm H(k_\pm,k_\pm)=0$. Conversely, if both branches preserve these quantities, $H_{01}=0$ and $H_{00}+H_{11}=0$. This forces $H_{ab}=s\,g_{ab}$ on the two-dimensional radial geometry. When no mass information is available, a check of one optical direction alone permits $H_{00}=1,H_{01}=-1/2,H_{11}=0$ and a nonzero Hessian on the other direction. [Exact local boost, transfer and one-direction tests](../../../simulator/test_spherical_exterior.py)

Let $K=B n-Ue$ be the oriented dual of $\nabla R$. It is tangent to fixed areal radii, with $-K^2=A$. The radial area form is parallel. Contracting it with $H_{ab}=s g_{ab}$ makes $\nabla_aK_b$ antisymmetric. Hence $K$ generates a time symmetry in the radial geometry and preserves the angular spheres. Also $dA=2s\,dR$, so $A$ is a function of $R$ where $dR\ne0$. At this stage the radial function $A(R)$ is still free. Geometric mass conservation sets $A=1-\mu/R$. In an untrapped, simply connected annulus with the usual isolated outer normalization the static line element follows as $-A\,dt^2+dR^2/A+R^2d\Omega^2$. This identifies the familiar Kodama vector with the time-translation generator under the vacuum conditions. [Abreu and Visser](https://arxiv.org/abs/1004.1456) · [Deser and Franklin](https://arxiv.org/abs/gr-qc/0408067)

There is a shorter operational criterion when constant mass is already established in space and time. Now $dA=(\mu/R^2)dR$. In the frame of a fixed-radius clock choose $e=\nabla R/\sqrt A$ and $n=K/\sqrt A$. Since $n(A)=0$, the identity $dA=2H(\nabla R,\cdot)$ gives $H_{ne}=0$ in this frame. The two unit-frequency null Hessians are equal there. Conservation in either radial light direction implies conservation in both and the preceding proof applies. This argument requires $A>0$. No step uses data from a central singularity or locates a global event horizon.

In a finite chain of empty relays the frequency update is $\nu_j/\nu_i=(B_i\pm U_i)/(B_j\pm U_j)$. Under this law intermediate factors cancel exactly. At a static mirror $Q_\pm=\nu_{\rm mirror}\sqrt A$, so an elastic reflection preserves the charge across reversal and the round-trip frequency gain is unity. The absolute propagation time also depends on the radial function $A$. [Exact finite link calculation](optics.py)

## Three light intersections determine the fourth

Label the outgoing and ingoing radial light families by $u,v$ and write their radial interval as $-\Omega^2\,du\,dv$. A relabelling of either family is allowed. Then $A=-4R_uR_v/\Omega^2$, and the outward null Hessian is zero precisely when $\partial_v(R_v/\Omega^2)=0$. Use the measured constant mass and define $\Phi_\mu$ by $\Phi_\mu'(R)=1/(1-\mu/R)$. Since $R_u/A=-\Omega^2/(4R_v)$, this single optical equation gives $\partial_v\partial_u\Phi_\mu(R)=0$. No time-translation coordinate was used.

For the past corner $P$, its inward and outward neighbours $I,O$, and their next intersection $F$, integration gives an exact relation on a finite cell

$$
R_F-R_I-R_O+R_P+
\mu\log\!\frac{(R_F-\mu)(R_P-\mu)}{(R_I-\mu)(R_O-\mu)}=0 .
$$

The left side increases strictly with $R_F$ for $R_F>\mu$. The unique root lies between $R_I$ and $R_O$ on ordered untrapped rays. For zero mass it is $R_I+R_O-R_P$. Adjacent cells share identical edges with opposite signs in the alternating sum of $\Phi_\mu$. Subdivision cancels every interior contribution exactly. In particular $p_{ij}=p_{i0}+p_{0j}-p_{00}$, with $p=\Phi_\mu(R)$, on any such grid. In a regular smooth patch the converse follows as well. Write $p=f(u)+g(v)$, then mass conservation gives $\Omega^2=-4Af'g'$. In the coordinates $p$ and $t=g-f$ the radial interval is $A(-dt^2+dp^2)$. This recovers the time symmetry directly from the light-intersection law and mass.

The code solves for the radius at **each** new vertex, using monotone log bounds and an interval inverse step. Inputs on the two initial rays are spaced linearly in areal radius, allowing unequal optical spacings. One cell and 64 smaller cells independently give $R_F=1.54706035000283\ldots$ for $(R_P,R_I,R_O)=(1.55,1.50,1.60)$, $\mu=1$. The integrated law is exact for this spherical reduction. Equivalence to an unsimplified finite four-dimensional Hajduch mesh at a fixed spacing is an open question. [Finite update](diamonds.py) · [Refinements](results/diamonds.csv)

## Time-dependent clouds and the receiving clock

At release set $R=q,U=0$. For $y=q/q_s\le1$ let $\mu=y^3[1+d(1-y^2)]$ and outside set $\mu=1$. The two choices are $(q_s,d)=(5/2,0),(49/20,1/32)$. Surface radius and density profile both differ. The comparison tests whether the exterior distinguishes these two histories. It does not isolate a shape coefficient at fixed surface radius. Each shell receives the initial mass increment from its two boundaries. Its enclosed mass is the sum of those increments through that shell. These masses include gravitational binding in the smooth model.

Write $x=\mu/R,\ x_0=\mu/q$. In the three falling-relay calculations $U=-\sqrt{F(x)-F(x_0)}$, and $dR/dT=U$ for the freely falling matter. Both work laws have $F(x)=x$ through $x=1/2$. Smooth work keeps this law at larger $x$. Saturating work continues it with $F(x)=1-1/(4x)$ and carries $B^2=1-x_0$ with the shell. Its metric norm satisfies $A=1-F(x)$ and its vacuum is stationary. Its geometric mass is $RF(\mu/R)$. At the station its derivative in radius is $F-xF'=1/5$, where the vacuum mass equation requires zero.

The changing ruler uses smooth work everywhere and $B_*^2=1-x_0+x-F_{\rm sat}(x)$. It gives the same $A=1-F_{\rm sat}(x)$ as saturating work, with a different ruler at the same falling event. At the marker event the squared difference between the two unit-frequency null Hessians, $(4\dot B_*)^2$, is $1125/37888$. That difference vanishes under either transported original ruler. This accounts for a drifting echo even with $A$ a prescribed function of areal radius. All three native exterior updates depend only on the common enclosed mass, the vacuum relay’s initial label and its elapsed time. The equal paired durations therefore hold exactly for the two sources. [Original work and ruler laws](../derivation.md#an-identical-matter-history-with-a-different-escape-record) · [Local diagnostic](radar.py)

The shell ordering is valid over the recorded interval. At any common fractional radius $s=R/q$ in the matter,

$$
\dot s^2=\frac{\mu}{q^3}\int_1^{1/s}F'((\mu/q)y)\,dy .
$$

The initial mean density $\mu/q^3$ decreases or is constant outward. Initial compactness $\mu/q$ increases outward inside either cloud, and $F'$ is nonincreasing. The outer fractional radius therefore stays at least as large as the inner one. In vacuum the magnitude of the inward acceleration is nonincreasing with radius and all tracers start at rest. The earliest possible focus occurs at the central limit of the concentrated cloud for linear work, $T=\pi\sqrt{(49/20)^3/(1+1/32)}/2=5.9318071450\ldots$. Saturation weakens inward acceleration. The last native return is at $T<5.6810$. [Shell snapshots](results/shells.csv) · [Event bounds](results/events.csv)

The fastest local light paths obey $dR/dT=U\pm B$. A static station at $b=8/5$ counts $d\tau_b/dT=\sqrt{B_b^2-U_b^2}/B_b$. The trigger is the passage of a comoving vacuum tracer $q=13/5$ after both surfaces have cleared $a=3/2$. The solver advances falling time and the shell labels crossed by the light and by the station. With $u_f=|U|$, $d=\pm1$ and path distance $s$ increasing on each leg, $R'=d,\ T'=1/(B-du_f),\ q'=(d+u_f T')/R_q$ and $q_b'=u_{f,b}T'/R_{q,b}$. For smooth work $R_q=(R+3T u_f/2)/q$. In the saturated region differentiate the joined fall time at fixed $R$. With $u_j=\sqrt{1/2-\mu/q}$, $T_j=T-8\mu(u_f-u_j)$, the result is $R_q=(u_f/q)(3T_j/2+2\mu/u_j)+4(\mu/q)^2(1-u_f/u_j)$. The return ray and station must rejoin at the same $q_b$. [Shell fall times](clouds.py) · [Coupled clock and light evolution](radar.py)

## A causal signal with exactly conserved mass

The previous examples allow a common drift or a common offset. To test information from the source, give empty space one additional local memory. In either cloud a material–vacuum boundary at its first inward crossing of $R_*=7/5$ emits one outward signal. It can identify this event by the surface compactness $\mu/R=5/7$. Before that event the dust and exterior follow the smooth law, with identical initial exterior records. A static local relay in the response band starts an age variable at signal passage. In a retarded coordinate $u$ equal to the usual outgoing time before the change, put $y=[u-u_*]_+$ and

$$
\begin{aligned}
ds^2 &=-A w^2du^2-2w\,du\,dR+R^2d\Omega^2,\qquad A=1-1/R,\\
w^{-1}&=1+\epsilon h(R)\frac{y^2}{1+y^2},\qquad \epsilon=1/16,\\
h(R)&=\left[\frac{4(R-R_*)(b-R)}{(b-R_*)^2}\right]^2
\quad (R_*\le R\le b),
\end{aligned}
$$

with $h=0$ elsewhere. Once signalled, a local fixed-radius relay can implement $dy/d\tau=1/(w\sqrt A)$ using its clock, measured radius and stored age. The signal travels along the outgoing light characteristic. The same mass scale sets the units in each run. The trigger, band and strength were chosen to expose the effect within the five-flash protocol. There is no independent measurement or energy-source derivation for this extra response. Within the matter and at the station $w=1$ throughout. On every sphere $g^{RR}=A$, so its geometric mass is exactly conserved before and after the signal.

The smooth vacuum equation excludes this additional response. With $u$ fixed, $G_{RR}=2(\partial_R w)/(Rw)$. Along an outgoing affine ray $w\,k^R$ is constant, while the optical charge $k^R$ changes across the band. Also, along the incoming family $R_u=-Aw/2$, so the mixed derivative of $\Phi_1$ is $-\partial_v w/2$. The four-event identity detects the failure: start incoming rays at $a,b$ on the outgoing surface $y=1$ and follow them to $y=1.1$. The measured three radii in that control predict $R_F=1.5820068420\ldots$ from the vacuum rule. Direct rays give $1.5814578512\ldots$. Setting the added strength to zero makes the two calculations agree. [Signed four-event differences](results/diamonds.csv)

The two clouds emit their signal at different retarded times. To fix the common origin, all exterior material and test tracers start at rest on the common initial Schwarzschild-time slice. For a test particle released at $q$ and reaching $R>1$ before its signal, write $z=\sqrt{q/R-1}$, $k=\sqrt{q-1}$. Integrating its proper-time and coordinate-time equations gives, up to a common constant,

$$
u(q,R)=\log[(k+z)/(k-z)]+k[(q+2)\arctan z+Rz]-R-\log(R-1).
$$

The origin subtraction is $u(13/5,b)$. At the station $w=1$, so $\tau_b=\sqrt{A_b}\,(u-u_{\rm marker})$. The outgoing signal reaches the station at tick 2,436.340710 for the uniform cloud and 1,820.253083 for the concentrated cloud. Both occur after all five emissions. A returning ray travels at constant $u$ from the mirror and can reach the station after the signal even when emitted earlier. [Both event records](results/events.csv) · [Signal and incoming-ray solver](retarded.py)

## The same moving boundary with different dust density

Take two clouds with $q_s=49/20$, mass one, and $d=0$ or $1/32$. The full initial exterior now begins at the same sphere. The surface fall time depends only on $q_s$ and $\mu(q_s)=1$, so the trajectories, source emission events, and arrival times of the disturbance all coincide. The fixed-amplitude signal therefore gives identical echoes. On the smooth vacuum all five echoes agree with GR. The inner mass profiles still differ. The initial enclosed fractions at half the surface radius are $1/8$ and $131/1024$ respectively.

At emission the material can also measure the local density on its side of the boundary. Define $\eta=\rho_s/[3M/(4\pi R_*^3)]$. The denominator is built from the geometric mass and areal radius. From the linear-work fall time $T=(q^3/\mu)^{1/2}f(R/q)$ and $T_R=-1/|U|$, differentiation at fixed falling time gives $R_q=R/q+(3/q-\mu'/\mu)T|U|/2$. At the inner surface limit $\mu'/\mu=(3-2d)/q_s$, hence

$$
\eta=\frac{R_*\mu'_-}{3\mu R_{q,-}}
=\frac{R_*(3-2d)}{3(R_*+dT_*|U_*|)} .
$$

A finite outer material layer of fractional initial thickness $10^{-4}$ independently checks this derivative. Uniform dust gives $\eta=1$ and the concentrated cloud gives $0.926153604640\ldots$. The smaller surface density accompanies a larger central density.

Let the outgoing signal carry the single value $\eta$ and replace $\epsilon$ by $\epsilon\eta$ in precisely the same band and age law. Each relay receives it causally and every sphere still has the same geometric mass. The two incoming rays start together across the two runs. Scalar comparison makes their delay strictly increasing with received strength whenever an inward path spends positive length in the active band. For emissions 0 and 300 the profile difference is exactly zero. For 600, 900 and 1,200 the concentrated-minus-uniform durations are approximately $-0.001102$, $-0.024428$ and $-0.102093$ ticks. The last lies in $[-0.102095194,-0.102091551]$ on the finest grid. The separate strong-field coupling to surface density is deliberately introduced. The smooth field forbids the exterior optical response that would carry this information to the station. [Density and finite-layer test](../../../simulator/test_spherical_exterior.py) · [Paired records, GR reference and refinements](results/matched_surface.csv)

## Finite steps and independent checks

The clock and characteristic solvers use integer interval arithmetic on a 96-bit dyadic grid. Each division and root rounds outward. For one step of length $\delta$, validate a tube $Y$ satisfying $X+[0,\delta]f(Y)\subseteq Y$. The tested branches are smooth inside their integration domains with bounded derivatives and denominators away from zero. Taylor coefficients through degree three are enclosed at the initial state, and the coefficient of degree four is bounded throughout $Y$. Taylor's theorem then encloses the end state. The code caps tube enlargement at 12 tries per step. Failure stops a calculation. The surface signal is split at its first interception by the incoming ray, with 44 bisections or an earlier inverse-slope bound. Dust snapshot inversion uses 36 bisections. The independent analytic references use finite rational bounds for the logarithm, arctangent and square root. [Interval implementation](interval.py) · [Refinement of all records](records.py)

For a stationary annulus the return is $2(4000)\sqrt{A_b}\int_a^b dR/A$. Using $A=1-1/R$ gives $1383.0875150667\ldots$ ticks, and using $A=R/4$ gives $1306.1678311273\ldots$. These references use no falling tracer trajectory. All 20 corresponding two-cloud durations on every tested mesh enclose or overlap their analytic references. For the changing ruler the first-to-last drift lies in $[-0.161583425,-0.161580749]$ ticks at 48 cells. For the surface signal the last concentrated-minus-uniform duration lies in $[1.369013060,1.369014954]$ ticks.

An independent bound checks the signal delay without the Taylor solver. Use $x=\int_R^b 2\,dR/A$, and let $z=[u_e+x-u_*]_+$ be the undisturbed age on the incoming ray. Its actual positive age obeys $z\le y\le(1+\epsilon)z$ by the scalar propagation equation. The extra retarded travel is $\epsilon\int h\,y^2/(1+y^2)\,dx$. Across this annulus $h$, $2/A$ and $z$ are nondecreasing along the inward path. Monotone rectangle sums give two-sided bounds and show a strictly positive delay for the concentrated cloud at emission 600, where the uniform cloud's delay is exactly zero. The same bounds independently separate the two final delays. The CSV records each bound in proper ticks. All reported enclosures apply to specified ideal clock and light laws. The optical comparator for actual measurements is documented alongside the [one-clock results](README.md#what-observations-constrain).
