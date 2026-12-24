# From reversible shell work to one exterior geometry

## What is being measured

Use a spherical shell with areal radius $R$ measured by circumference, proper rest energy $q=GE_{\rm proper}/c^4$ and proper areal speed $u=dR/d(c\tau)$. Set $s=\sqrt{1+u^2}$. The flat special-relativistic shell energy is $sq$. In curved geometry $s$ parameterizes proper areal speed. The boost measured by a local static observer is $\sqrt{1+B u^2}$. Extending the kinetic term $sq$ to a gravitating shell is the physical assumption in item 2. Everything called a mass below is a geometric length, $GM/c^2$. The exterior label $m$ is normalized by weak attraction. Relative energy and clock readings can be made on finite spheres. The discussion concerns cold, spinless, concentric shells, an ordinary positive-work branch, static vacuum gaps and areal angular geometry.

1. An exterior gap carries one mass label. To add a thin shell at $R,u$, one can replace the interior by an equivalent comoving shell with that exterior label. There is no independent pressure, tidal multipole or wave in this state description. This is a physical restriction.
2. At fixed $R$, changing the collective radial speed changes the free kinetic term alone. The unknown function $V$ describes the work released on assembly, $m=sq-V(q)$. The empty calibration is $V(0)=0$. This assumption has an observable rival below.
3. The energy delivered by a small proper load at fixed $R,u$ and the energy of a clock or matter probe in the same exterior share the same stationary normalization. For a metric $-A\,d(ct)^2+B\,dR^2+R^2d\Omega^2$, local Lorentz kinematics gives conserved specific energy $e=A\,dt/d\tau$ and $e^2=A+C u^2$, $C=AB$. Both $A,C>0$ are initially unknown functions of $m,R$. The operational requirement is that preparations at identical $m,R$ give a single straight line in squared work versus squared speed. This assumes a common local metric response. The finite-table version makes a further, testable premise about *which* geometry a finite packet samples.
4. Newtonian assembly of a weak, thin shell fixes $V(q)\sim q^2/(2R)$. The factor follows from assembling layers in the weak potential of the already assembled mass. Equivalently, one independently calibrated nonzero coefficient fixes the scale on a finite table. Deriving its radius dependence on all radii uses the weak calibration at each radius. The protocol does not assign a physical cell size.

The chosen time coordinate puts the energies on a common scale. A physical receiver at $R_b$ measures squared rate ratios $A(m,R)/A(m,R_b)$ in the same gap. The source mass can be inferred from local radial fall and a circumferential radius in the test-body limit obtained below. Neither protocol requires an observer stationed at infinity.

## Two packet sizes on a finite table

Take $q_j=jh$, $j=0,\ldots,N$, $N\ge6$. At each load record $v_j=V(q_j)$. Center a packet of half-width $d=h$ or $2h$ on a positive interior load $q$. Its marginal binding work is the finite secant $g=(V(q+d)-V(q-d))/(2d)$. The measured total work per unit load is $e=s-g$. **Midpoint reciprocity** here means that $e^2$ follows the one metric at the *central* preparation for different speeds, including these finite packets. The hypothesis can be tested by changing packet width. Smooth infinitesimal reciprocity alone would allow finite-width corrections.

At a fixed exterior mass $m$, each of three preparations has $s_i=(m+v_i)/q_i$. Require attainable distinct speeds, $e_i>0$ and positive metric coefficients. Set $x_i=s_i^2-1$ and $y_i=e_i^2-s_i^2=g_i^2-2s_i g_i$. Their collinearity determinant

$$
P(m)=(x_1-x_0)(y_2-y_0)-(x_2-x_0)(y_1-y_0)
$$

has degree at most three in $m$. Four distinct finite mass readings with zero determinant force every coefficient to vanish. The proof uses those four values and finite polynomial algebra throughout.

1. Define $X_i=1/q_i^2$ and $Y_i=g_i/q_i$. The cubic coefficient is $-2[(X_1-X_0)(Y_2-Y_0)-(X_2-X_0)(Y_1-Y_0)]$. Thus at either packet size, two distinct anchor loads determine every remaining gain, $g(q)=k_d q+\ell_d/q$.
2. Two adjacent narrow secants average exactly to the wide secant. Dividing by $q$ and writing $z=q^2$ gives $(k_{2h}-k_h)z(z-h^2)+\ell_{2h}(z-h^2)-\ell_h z=0$. There are at least three wide-packet centres. A quadratic vanishing at their three different $z$ is identically zero. Hence $k_{2h}=k_h=k$ and both $\ell$ vanish.
3. The remaining narrow recurrence is $v_{j+1}-v_{j-1}=2h k q_j$. It admits $v_j=kq_j^2/2+a+b(-1)^j$. Adjacent secants alone miss the alternating offset. With $g_i=kq_i$, differences of $y_i$ are differences of $k^2q_i^2-2kv_i$. Vanishing of the quadratic coefficient of $P$ makes this quantity affine in $1/q_i^2$. Two same-parity loads have identical values and distinct $1/q_i^2$. It must therefore be constant on the interior. For $k\ne0$, $b=0$, and $v_0=0$ fixes $a=0$. This determines both endpoints as well. Distinct $k$ already give distinct work at $q=h$, so at least one independently calibrated coefficient is necessary.
4. Substitute $v_j=kq_j^2/2$. Every measured packet now has $e^2=1-2km+u^2$. Two speeds give $A=1-2km$, $C=1$ at each matched exterior mass. The positive static-clock branch requires $2km<1$. If $k=0$, a table with all even entries zero and all odd entries equal gives $g=0$ at both widths. Finite work alone cannot distinguish that exceptional table from zero binding.

For seven loads it suffices to check the triples $(1,2,3),(1,2,4),(1,2,5)$ at half-width $h$, and $(2,3,4)$ at half-width $2h$, in units of $h$. The executable example uses $h=1$, $R=16$, and exterior masses $5,11/2,6,13/2$. All sixteen determinants vanish for $v_j=j^2/32$. Adding $j^3/5000$ or $(j\bmod2)/1000$ fails. A separate exact control detects a vanishing lapse when a proposed sample reaches $m=R/2$. [Exact implementation](work.py) · [Evaluated determinants and inferred clocks](results/comparison.json)

**Measurement tolerance.** If the four determinant magnitudes at $m_j$ are bounded by $\epsilon_j$, Lagrange interpolation gives $|P(m)|\le\sum_j|L_j(m)|\epsilon_j$ anywhere that this fixed triple of loads is attainable. For a third gain inferred from the first two, the absolute error relative to their $kq+\ell/q$ interpolation is at most

$$
\frac{q_2}{2|1/q_1^2-1/q_0^2|}
\sum_j\frac{\epsilon_j}{|\prod_{a\ne j}(m_j-m_a)|}.
$$

This bound conditions on the measured loads, binding values and mass settings. Their measurement intervals would also enter the determinant in an apparatus. Closely spaced settings can make the bound weak. The exact seven-load theorem does not translate empirical near-collinearity into an unrestricted continuum law. A small perturbation which vanishes at every sampled load and packet endpoint leaves every recorded number unchanged.

**Storage at a stated precision.** On the selected nonzero branch, with $q\le Q$, $m\le M$ and $k$ independently bounded in $[0,K]$, rounding $k$ with error $\eta$ changes binding by at most $\eta Q^2/2$, work per unit load by $\eta Q$, and the squared stationary lapse by $2\eta M$. A uniform grid of width $\eta$ needs at most $1+\lceil K/\eta\rceil$ coefficient values using downward rounding. Resolution is chosen by the actual observables. The radial ruler $1/A$ needs a lower bound on $A$ for a uniform error guarantee. GR's spherical reduction admits the same encoding.

## The smooth extension with bounded speeds

Where $V$ is twice continuously differentiable, infinitesimal reciprocity gives $e=s-V'(q)>0$. At fixed $m$, $dq/ds=-q/e$, while $e^2=A(m)+C(m)(s^2-1)$ implies

$$
(C(m)-1)(m+V(q))=q[qV''(q)-V'(q)].
$$

For two nearby loads with distinct $V$ and overlapping accessible mass intervals, the right side is a constant for each load. Two distinct shared masses suffice to show that both constants vanish. This follows by cross multiplication and subtraction. An open bounded band of boosts and connected ordinary load range give local overlap. On intervals of constant $V$ the right side already vanishes. Continuity covers their endpoints. Therefore $qV''=V'$, $V=k_Rq^2/2$ with the empty calibration. Weak gravity fixes $k_R=1/R$. Infinitesimal reciprocity and the smoothness and overlap assumptions extend the result between observations. The finite-table proof stands separately.

## What matter, clocks and light do

With $k_R=1/R$, the rest solution is $q_R(m)=R[1-\sqrt{1-2m/R}]$. This is Brown–York's flat-subtracted energy on the static spherical slice. For moving matter, write $m_-$ for the interior mass and add a finite comoving shell of proper load $\mu$. Invert $m=sq-q^2/(2R)$ on its positive branch and subtract the two source masses to get

$$
m_+=m_-+\mu\sqrt{1+u^2-2m_-/R}-\frac{\mu^2}{2R}.
$$

This is exactly the ordinary-branch Israel dust-shell equation, obtained here by the work and common-geometry assumptions. It composes under any finite split of a comoving shell at the same $R,u$. A moving shell is an extended self-gravitating body, so its acceleration includes its own binding. With $m_\pm,\mu$ conserved and $e_0=(m_+-m_-)/\mu$,

$$
u^2=(e_0+\mu/2R)^2-1+2m_-/R,\qquad
\frac{du}{d(c\tau)}=-\frac{m_++m_-}{2R^2}-\frac{\mu^2}{4R^3}.
$$

The latter follows by continuation at a turning point on the dust trajectory. A radial test body gives $du/d(c\tau)=-m_-/R^2$. The clock and ruler follow from $A=1-2m/R$, $B=1/A$. With locally isotropic light propagation and areal angular geometry, the leading solar bending is $4m/b$ at impact parameter $b$. [Israel](https://doi.org/10.1007/BF02712210) · [Explicit shell mass](https://arxiv.org/abs/1909.06253) · [Brown and York](https://arxiv.org/abs/gr-qc/9209012) · [Finite eclipse optics](../../solar_deflection/README.md)

For a sequence of nested shells instantaneously at rest at measured radii, write $D_{\pm,i}=\sqrt{1-2m_{\pm,i}/R_i}$. Transfer the finite rest map outward, keeping the radii fixed. Differentiating gives $\partial m_{\rm out}/\partial\mu_i=D_{+,i}\prod_{j>i}(D_{+,j}/D_{-,j})$. The same product gives an interior clock redshift in the stationary, matched geometry with an exterior normalization. Interpreting a sustained static configuration requires the supports, stresses and work to be accounted for. The isolated dust motion above supplies a different protocol.

For a finite energy change $q_i\to q_f$ at one radius, the exterior gain is $(q_f-q_i)[1-(q_i+q_f)/(2R)]$. This relates two given proper energy states to their changed attraction. For an emitted shell crossing a finite sphere, the total proper energy between two stationary mass states is $2(m_{\rm old}-m_{\rm new})/(D_{\rm old}+D_{\rm new})$. Multiplying its small-change coefficient by the boundary clock rate gives the local luminosity law $dm/dt=D^2\,dq_R/d\tau_R$. A change enters an exterior record when the flux crosses the specified boundary. The formula requires the quasi-stationary or spherical outgoing-energy balance for observations in time. Nuclear reaction energies, the solar wind and matter exchange inside a nonstationary nonspherical source are separate physical inputs.

For an independent GR check, let a **finite-duration pulse** cross a sphere held at $R$ in the outgoing Vaidya solution. In retarded light-length coordinate $v$, $ds^2=-D^2dv^2-2\,dv\,dR+R^2d\Omega^2$ and $4\pi R^2 T_{vv}=-dm/dv$. The stationary detector measures flux $T_{vv}/D^2$ for proper length of time $D\,dv$. Its integrated proper energy is therefore $\int_{m_f}^{m_i}dm/D=q_R(m_i)-q_R(m_f)$. The two endpoint masses suffice for this total for every outgoing spherical pulse history in the stated domain. Its first arrival and peak time still require the retarded history. The solar plasma calculation uses a slow, massive wind and a long-time stationary flux approximation. [Vaidya's radiating sphere](https://doi.org/10.1007/BF03173260)

**A shell that keeps its heat.** Four units of cold proper mass start at rest at radius 32. The exterior mass is $15/4$. Contract to radius 16 and end at rest. In a closed assembly with zero net work through its outer boundary, the exterior mass stays $15/4$. Storing the released energy as comoving internal energy requires an additional local load $12-2\sqrt{34}=0.338096\ldots$. Let that heat escape and leave four cold units behind. The exterior mass becomes $7/2$. A receiver held at radius 64 detects 0.265490 units of proper energy as the pulse passes. Once it has passed, an identical free test body's initial acceleration at radius 64 changes outward by $1/16384$ in geometric units. The squared stationary clock ratio between radii 64 and 128 moves from $226/241$ to $114/121$. These are finite endpoint and settled-exterior predictions conditional on how the energy is stored and released. [Reproducible calculation](study.py)

## Which property of real matter is still needed?

Allow a spherical shell to do reversible tangential work as its own area changes. The extra material input is $w=-dq/d(R^2)=4\pi p$, where $p$ is the tangential surface pressure in geometric units. During a finite move at constant $w$ the proper load changes by $-w(R_f^2-R_i^2)$. This work composes exactly across intermediate radii. For a varying pressure the recorded area work, or an independently known material law, supplies the change in $q$.

Conserve the same exterior mass $m=sq-q^2/(2R)$ during motion with an empty interior. The proper areal acceleration becomes

$$
\frac{du}{d(c\tau)}=-\frac{sq}{2R^2}+\frac{2wRs}{q}\left(s-\frac{q}{R}\right).
$$

At $R=16$, $q=4$, $u=0$ the exterior mass is $7/2$ in either experiment. Cold dust ($w=0$) accelerates inward at $1/128$. A material with $w=1/768$ at that radius has zero initial acceleration and admits a static equilibrium. Both assign the same instantaneous light bending and stationary clock ratios to the exterior. Stability under a disturbance requires the material's pressure response as the radius changes. This example identifies an input needed to predict a material history even after gravity has been reduced to one mass. The GR shell first law and equilibrium pressure give the same numbers. [LeMaitre and Poisson, Eqs. 3.2–3.6](https://arxiv.org/abs/1909.06253)

## A rival with identical stationary measurements

Replace $V$ by $[1+\lambda(s^2-1)]q^2/(2R)$. At rest every value of $\lambda$ gives precisely the same binding and work. Squaring the moving work gives $A=1-2m/R$ and $AB=1-2\lambda m/R$. In particular $\lambda=1$ gives a unit radial ruler and halves the leading solar bending. The two independent positive functions are legitimate stationary metric coefficients in their common exterior domain.

In isotropic radius $\rho$, $R=\rho+(1-\lambda)m+O(m^2/\rho)$. Thus $\beta=\gamma=1-\lambda$ in this family. At fixed Newtonian mass, the leading bending fraction relative to GR is $1-\lambda/2$, while the central perihelion advance fraction is $1-\lambda/3$. The linked fractional anomalies therefore have ratio $2/3$ (perihelion to bending). The GR endpoint gives 1.75119″ at the solar limb and 42.98″ per century for Mercury. Solar oblateness and other bodies must be accounted for in an orbital measurement. The speed-dependent rival, material composition forces, and additional source multipoles are distinct hypotheses. [Solar geometry data](measurements.md) · [Published Mercury controls](../../orbits/mercury/README.md)
