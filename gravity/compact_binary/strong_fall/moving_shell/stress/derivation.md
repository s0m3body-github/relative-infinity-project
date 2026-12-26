# What a local exchange must transmit

Work at leading order in a weak field for the binary. The finite spherical clock below has its own explicit strong-field assumptions. Use proper length and proper time in units with $c=1$ unless shown. A clock, a mirror, or a cell face carries each local measurement.

## The force across one actual face

Mark four material vertices of a tetrahedron with the logarithmic clock load $z=-\log f$. Let $D$ have as columns its three edge vectors from one vertex. For the affine interpolant the physical gradient is $g=D^{-T}(z_i-z_0)$ and the volume is $V=|\det D|/6$. Extend the settled radial gradient work isotropically to $W=Vg^2/(8\pi G)$. Under an infinitesimal affine change of shape $I+A$, the vertex marks stay with the material. The volume changes by $V\operatorname{tr}A$ and the gradient by $-A^Tg$. Therefore

$$\delta W=-V t:A,\qquad 4\pi G t=gg^T-\tfrac12(g\cdot g)I.$$

Two tetrahedra with common marked face have the same tangential gradient. Write $g_R=g_L+d n$, with $n$ their common oriented unit normal. The integrated weak Poisson equation gives $d=-4\pi G\sigma$ for a surface mass density $\sigma$. Direct subtraction gives

$$(t_R-t_L)n=-\sigma\,(g_R+g_L)/2.$$

The right side is the negative of the material acceleration force per area, including its component along the shared face. Adjacent cells use the same physical area with opposite orientations. The face terms cancel in the total momentum sum. Subdivision of a tetrahedron carrying an affine field also preserves its work exactly. The executable example shears a slanted tetrahedron and splits it into two unequal-shaped pieces. The calculation specifies the binding stress needed along with moving matter in the weak radiation source. Stability of a time evolution on arbitrary distorted cells is a further dynamical requirement. [Affine work and oriented traction](exchange.py) · [Earlier conserved binary source](../../../README.md)

## From coasting matter to the two escaping components

The previous coasting rule assigns the proper-time pair weight $2(U\cdot V)^2-1$ to two unit material four-velocities. Assume local source addition, reciprocity and bilinearity in the total conserved stress. Use signature $+---$ and $U^2=1$. The resulting contraction is

$$K(T,S)=2T^{\mu\nu}S_{\mu\nu}-(\operatorname{tr}_\eta T)(\operatorname{tr}_\eta S).$$

Here is a finite uniqueness check. Use the rest dyad, both signs of velocity $1/3$ along each axis and one velocity with component $1/3$ along each of the three distinct axis pairs. Differences of opposite dyads give $0i$. Their sums together with the rest dyad give $ii$. Each of the last three velocities supplies an $ij$. All ten unit dyads have rational components after forming $UU^T$, and elimination gives rank ten. A bilinear rule agreeing on these 100 pairs is fixed for any two symmetric sources. This extends a physical **hypothesis** about coasting throughout that class. A stationary attraction measurement alone fixes only the overall scale. [Original pair weight](../../../../../foundations/local_dynamics/contact_clock/recoil/pair.py) · [Exact reconstruction](exchange.py)

One cannot implement the general exchange as the Gram matrix of independent positive scalar springs with the same coupling at either end. Already the rest dyad and a dyad at speed $3/5$ have self-weights 1 and cross-weight $17/8$. The determinant is $-225/64$. The whole bilinear form has six positive and four negative directions off the light cone. This is an obstruction to that factorization. The energy of freely escaping radiation follows by restricting to conserved sources on the light cone.

For a ray along $+z$, conservation gives $T^{0\nu}=T^{3\nu}$. Substitution cancels every component with a time or longitudinal index and gives

$$K=(T^{xx}-T^{yy})(S^{xx}-S^{yy})+4T^{xy}S^{xy}.$$

Two independent shears suffice for this ray. Both are necessary for arbitrary orientations because the restricted form has rank two. A spherically expanding source has zero transverse shear. It can change the motion of the material wall while sending zero monopole power into these two channels.

To carry the coasting strength over to radiation, assume one regular Lorentz-invariant massless pole, quiet incoming conditions, the same source and receiver coupling and analytic local corrections near zero momentum. On conserved sources, terms with an exposed wave vector contracted into a source vanish. Lorentz-scalar analytic coefficients have the same value at $k^2=0$ on approach from the static side and on the outgoing cone. A coefficient proportional to $k^2$ cancels the pole. The static $1/r$ strength therefore fixes the residue. Extra poles, additional matter charges, a preferred clock, or an independent nonanalytic frequency response would change that inference. These assumptions have physical content beyond a finite number of neighbours. [Weak-field local reconstruction in the project](../../../README.md) · [Related spin-two consistency result](https://doi.org/10.1103/PhysRevD.102.025023)

## Absolute power from the same reciprocal coupling

Use the usual weak strain convention in which the source coupling is $h_{\mu\nu}T^{\mu\nu}/2$. At rest the Newtonian potential fixes the retarded trace-reversed field normalization $4G/c^4$. With that normalization the shear action has quadratic coefficient $c^4/(64\pi G)$ multiplying $c^{-2}\dot h_{ij}\dot h_{ij}-\partial_a h_{ij}\partial_a h_{ij}$. Variation against the source recovers the same coefficient in the field equation. An outgoing solution therefore carries $c^3 R^2\dot h^{TT}:\dot h^{TT}/(32\pi G)$ per unit solid angle. There is no remaining independent radiation multiplier in this action.

For a compact, slow source include the binding stress above. Integrating local energy and momentum conservation twice gives $\int T^{ij} d^3x=\ddot Q_{ij}/2$ for the mass second moment $Q_{ij}$ at leading order. Surface terms vanish outside the complete source at this order. With $P=I-nn^T$, $\Lambda J=PJP-P\operatorname{tr}(PJ)/2$. The far strain is $2G\Lambda\ddot Q/(Rc^4)$. On integrating its flux,

$$P_{\rm out}=\frac{G}{2c^5}\left\langle \operatorname{tr}(PJPJ)-\tfrac12[\operatorname{tr}(PJ)]^2\right\rangle
=\frac{G}{5c^5}\left[J:J-(\operatorname{tr}J)^2/3\right],\qquad J=\dddot Q.$$

The expression before averaging has angular degree at most four. The existing fourteen rational projectors integrate it exactly. For example $\mathrm{diag}(1,-1,0)$ gives $2/5$ and the unit matrix gives zero. Five real components of the traceless moment suffice for the total power of any source. Any linear compression preserving this quadratic power for all such moments needs rank at least five. A detector along one ray only needs the two projected amplitudes. Both statements concern the specified observable and the leading multipole. [Finite angular quadrature](exchange.py) · [Six-axis alternative](../kick/observations.md#how-many-directions-does-the-radiation-calculation-need)

For an eccentric Kepler orbit use true anomaly $\theta$, $C=\cos\theta$, semilatus rectum $p$, and $r=p/(1+eC)$. The radial and tangential speeds in units $\sqrt{GM/p}$ are $e\sin\theta$ and $1+eC$. Differentiation of $\mu r_i r_j$ three times gives $-(G M\mu/r^2)[2v_r nn+4v_t(nt+tn)]$, where $n,t$ are radial and tangential unit vectors. Use $dt/d\theta=r^2/\sqrt{GMp}$. Relative to a circular orbit at the same period the mean loss is

$$F(e)=\frac{\langle(1+eC)^4+e^2(1+eC)^2(1-C^2)/12\rangle_\theta}
{(1-e^2)^{7/2}}.$$

The only nonzero cosine moments needed are $1,1/2,3/8$. They yield the familiar numerator $1+73e^2/24+37e^4/96$. Combining the loss with orbital binding and Kepler's law gives the forecasts in the measurement record. This recovers the standard weak quadrupole by an independent computation. It gives the same answer for a definite reason and has no adjustable advantage on the binary tests. [Period and eclipse calculations](records.py) · [Original quadrupole calculation](https://doi.org/10.1103/PhysRev.131.435)

## What fixes the radial inertia of the shell?

Let $\ell$ be circumference divided by $2\pi$ and let $x=GM/R$ in the exponential isotropic exterior. Then $f=e^{-x}$, $\ell=Re^x$, $GM/\ell=xe^{-x}$, and the outward derivative of $\ell$ per static proper radial length is $b=1-x$. Use the branch $0<b\le1$. In the flat interior $b_-=1$. The exterior $b_+=1-x$ can be read from nearby circumferences and radial rulers. The isolated mass normalization is a model input. The local relation determines $M$ at finite radius.

At rest the same settled work is $W=e^{-x}[m+\ell x^2/(2G)]$. Variation in $x$ at fixed $m,\ell$ requires $u=Gm/\ell=x-x^2/2$. Suppose a moving junction depended only on the jump $F(n_-)-F(n_+)$ in one function of the normal derivative $n=\sqrt{b^2+v^2}$, where $v=d\ell/d\tau_s$. Its value at rest fixes $F(b)=b^2/2+\text{constant}$ throughout the static interval. For a differentiable extension at $b=1$ the $v^2$ terms then cancel identically. A shell of moving matter already has inertia in the empty limit. This elementary compression discards too much.

Use a directly specified test-body response. Adding an infinitesimal comoving layer at fixed $\ell,v$ adds its test-particle Killing energy in the old exterior. The local boost relative to static matter is $\Gamma=\sqrt{b^2+v^2}/b$. Assume no separate interfacial store when adjacent layers coincide. Then $dM=e^{-x}\Gamma\,dm$. At the same radius $dM=(\ell/G)e^{-x}(1-x)\,dx$. Exact addition over the layer gives

$$\boxed{\frac{Gm}{\ell}=\int_{b_+}^{b_-}\frac{b^2}{\sqrt{b^2+v^2}}\,db.}$$

The endpoints give all of the work for any partition at this common velocity. At rest it recovers the settled action. As $G\to0$ it gives $M=m\sqrt{1+v^2}$ for a hollow shell. For comparison, performing the same test-layer construction in a Schwarzschild exterior, with lapse $b$ and $GM/\ell=(1-b^2)/2$, gives $Gm/\ell=\sqrt{b_-^2+v^2}-\sqrt{b_+^2+v^2}$. The distinct static geometries really do make different moving-shell laws. [Exact finite layer primitive](junction.py) · [Classical thin-shell junction](https://doi.org/10.1007/BF02710419)

Finite composition is an additional physical assumption. A term $\eta v^2(b_--b_+)^2$ would vanish on every resting and infinitesimal-layer calibration. At a midpoint split the term differs from its single-layer value by $\eta v^2(b_--b_+)^2/2$. A surface with slip, internal radial oscillations or independent interface energy would require additional material data.

Holding $m,\ell$ fixed and expanding the integral gives $u=x-x^2/2+v^2\log(1-x)/2+O(v^4)$. Thus the coefficient of $v^2/2$ in $M$ is $m_{\rm rad}=(\ell/G)e^{-x}[-\log(1-x)]$. On the specified shell it is **1.01444533 times its local material rest mass**. This describes radial expansion and contraction. Translating the whole settled shell probes a different inertia.

## One pressure pulse and one returning clock

Keep the previous load $J=1331/360$, tension $T=79/1000$, $G=c=1$, and $m(\ell)=J/\ell+T\ell$. At equilibrium $J/\ell_*^2=x/(2G)$ and $x=(1-\sqrt{1-8T})/2$. Keep the original internal transfer $J\mapsto J(1+\epsilon D)$ and $T\mapsto T-\epsilon J D/\ell_*^2$. The sum of the energies supplied at equilibrium vanishes to first order. Assume a flat regular interior, an isolated exterior with its monopole fixed during this first variation, an ideal reflecting wall and zero incoming radiation. Imposing spherical stationarity at this finite load is an independent strong-field assumption.

Eliminating $x$ by the static relation gives $W_\ell=e^{-x}[m_\ell+x^2/(2G)]$. At the equilibrium its second derivative is $e^{-x}x(1-2x)/(G\ell_*(1-x))$. The drive changes the radial force by $+\epsilon e^{-x}xD/G$. Use the radial kinetic energy just derived and local conservative virtual work. In central time measured in $\ell_*/c$, the fractional proper displacement per unit drive $y$ satisfies

$$y''+\nu y=\beta D,\qquad \beta=\frac{x}{-\log(1-x)},\qquad \nu=\beta\frac{1-2x}{1-x}.$$

Initially $y=y'=0$. Local shell time and central Minkowski time agree to first order in radial velocity. Emit at 0. Reflection satisfies $t_{\rm hit}=\ell(t_{\rm hit})/c$ in the flat interior. The central return time is $2t_{\rm hit}$. Relative to the same empty echo, the perturbation per unit drive is $e_* y$, where $e_*=\sqrt{1-x}$. No external clock is read during the flight.

The pulse width is $w=1/16$, and $D(s)=30(s/w)^2(1-s/w)^2$ over $0\le s\le w$. Evaluate at $l=1/8$ or $1/16$ after onset using the kernel $\beta\sin(\sqrt\nu(l-s))/\sqrt\nu$. The moments $\int s^j D(s)ds=60w^{j+1}/[(j+3)(j+4)(j+5)]$ are exact. Since $0<\nu l^2<1$, the first omitted alternating term bounds the complete tail. The dyadic outward enclosures for the two derivatives are each narrower than $1.5\times10^{-25}$. Unmeasured material properties and finite drive amplitude have a different uncertainty. [Clock code](junction.py) · [Stored outward bounds](results/study.json)

## A finite obstruction to joining the two calculations

The [fixed-split extension](../../../../orbits/radial/derivation.md#three-exterior-stations) proves the exponential reading below is the lower endpoint for every reciprocal transfer at the same central load and spacing. For harmonic rulers the equal steps have to be set by integrating the lapse against proper distance. Equal isotropic steps give a false positive even for Schwarzschild.

In isotropic radial coordinate the exponential metric has $g_{tt}=-e^{-2x}$ and $g_{RR}=e^{2x}$. A radial null ray therefore has constant $|dR/d\lambda|$ in affine parameter. Mark three static shells at equal increments of lapse-weighted proper radial length on either side of $R_0$. Operationally, multiply local radial ruler elements by their clock rate relative to a common stationary clock. Any common normalization gives the same equal-spacing condition. Measure the circumference at each station. With $R/R_0=1-h,1,1+h$, $\ell=Re^{GM/R}$ is strictly convex for $M>0$ because $d^2\ell/dR^2=e^x x^2/R$. The finite reading is

$$\frac{\ell_+-2\ell_0+\ell_-}{\ell_0}=(1+h)e^{x/(1+h)-x}+(1-h)e^{x/(1-h)-x}-2.$$

At $x=1/5$, $h=1/16$ this is **+0.00015694685**. Spherical Schwarzschild vacuum gives exactly zero for the same affine protocol, at any mass, since its areal radius is affine on radial null rays. A shear-free radial cone in any metric satisfying null Ricci convergence has a nonpositive reading. The single positive finite result rules out imposing that condition on the exponential exterior.

The same obstruction appears in the Einstein radial mass constraint. The geometric mass $m_g=\ell(1-b^2)/(2G)$ obeys $G\,dm_g/d\ell=-x^2/2$ in the proposed exterior. An Einstein source there would need negative energy density $-x^2/(8\pi G\ell^2)$ and the same radial pressure. This effective source is a property of the specified metric. The exponential metric's failure of null convergence was derived previously. The three-station reading ties that result to this project's shell clock and its attempt to use the same positive, directional exchange at nonlinear order. A stable nonlinear local action producing both sectors is open. [Published curvature of the exponential metric](https://arxiv.org/abs/1805.03781) · [Finite curvature certificate](junction.py)
