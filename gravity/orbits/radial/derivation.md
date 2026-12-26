# Clock, ruler and ray beyond the leading coefficients

[Findings](README.md) · [Registered tests](protocol.md) · [Numerical methods and failures](runs.md) · [Original exterior](../../../repo/publication/clock_case/math.md)

Three questions have different answers. Does a clock pass the leading orbital test? Does its static exterior satisfy radial null convergence? Can the same physical law support and accelerate matter in it? The following derivation keeps the imposed metric and the additional material assumptions separate.

## Which coefficients come from the clock?

Use $c=1$, positive $q=GM/c^2$, isotropic $r$, $u=q/r$ and the published interval $0<u<2$. The exterior is static and spherical. The time coordinate is normalized by a distant stationary clock. The line element and transfer family are

$$
ds^2=-f^2dt^2+h^2(dr^2+r^2d\Omega^2),\qquad
f=\prod_i g(w_i u),\qquad g(x)=\frac{1-x/2}{1+x/2}.
$$

Weights are constant with radius, nonnegative and sum to one. The two rulers are $h=1/f$ and $h=(1+u/2)^2$. Include the limit $f=e^{-u}$. The control $f=(1-u/2)^2$ is outside the product family.

* With the receding-source convention $k(v)=\sqrt{(1+v)/(1-v)}$, the identity is $g(x)=k(x/2)^{-2}$. [Bondi’s Doppler construction](https://people.maths.ox.ac.uk/lmason/Sr/sr06.pdf#page=15) supplies a useful parametrization. The effective velocity is an analogy. A gravitational load need not be a velocity. Composing ratios gives $(x+y)/(1+xy/4)$, whereas the source model imposes $\sum_i x_i=u$ before multiplying rates. These operations have different physical content.
* The algebraic extension to negative load obeys $g(-x)g(x)=1$. Smoothness and positivity make $\log g$ odd. Normalization $(\log g)'(0)=-1$ and the additive load then give $\log f=-u+O(u^3)$ and $f^2=1-2u+2u^2+O(u^3)$. Both rulers give $h^2=1+2u+O(u^2)$. This establishes the static $\beta=\gamma=1$ comparison. Only the leading coefficients are tested here. A full PPN solution also needs the potentials of moving and extended matter, as in [Will, Box 2 and Table 2](https://arxiv.org/pdf/1403.7377#page=29). The two-check control has $\beta=3/4$.
* For $y\ge0$ below one, $\operatorname{artanh} y\ge y$. Consequently $g(u)\le f\le e^{-u}$, where the left inequality follows from superadditivity of $-\log g$. The reciprocal impact threshold is at least $2eq$. The one-stage reciprocal minimum is $(11+5\sqrt5)q/4$ at $u=2\sqrt5-4$. One stage with the harmonic ruler is Schwarzschild by construction and gives $3\sqrt3 q$. These are critical impact parameters. Relating them to image brightness requires additional inputs.

The original study already separates the two composition rules and assumes an absorbing interior for its capture test. Its Mercury comparison uses a reduced parameter estimate. The [archived orbital forecasts](https://github.com/s0m3body-github/relative-infinity-project/blob/0314d8f6b29afed8a20446376df95b2a7ed391c2/gravity/orbits/clock_case/README.md) were rescored without regenerating spacecraft tracking under each split.

## Three exterior stations

The [earlier shell calculation](https://github.com/s0m3body-github/relative-infinity-project/blob/0314d8f6b29afed8a20446376df95b2a7ed391c2/gravity/compact_binary/strong_fall/moving_shell/stress/derivation.md#a-finite-obstruction-to-joining-the-two-calculations) gives a finite protocol for the exponential reciprocal metric. We keep that measurement protocol. It assumes four spacetime dimensions, universal metric rulers, null geodesics and ideal test stations. It does not need a continuation through the critical light orbit.

### What the stations measure

Let $R=rh$ be areal radius, obtained from the circumference divided by $2\pi$. Define an outward distance $s$ by $ds=fh\,dr$. Operationally, weight proper radial length by the local stationary clock rate relative to a common reference. A constant change of the common normalization leaves equal spacing unchanged. Place stations at $s_0-d,s_0,s_0+d$ and form

$$
\mathcal D=\frac{R(s_0+d)-2R(s_0)+R(s_0-d)}{R(s_0)}.
$$

A radial light ray of conserved energy $E=f^2dt/d\lambda$ has $dr/d\lambda=\pm E/(fh)$. Thus $s$ is affine up to a constant scale and shift. The area coordinate $R$ generally is not affine. For a spherical radial beam, Raychaudhuri’s equation gives

$$
R_{\mu\nu}k^\mu k^\nu=-\frac{2E^2}{R}\frac{d^2R}{ds^2},
\qquad k^\mu=dx^\mu/d\lambda .
$$

See [Jacobson, equations 3–4](https://arxiv.org/pdf/0707.3222#page=2) for the radial argument. A positive $\mathcal D$ violates null convergence somewhere in this interval. In the following models the sign can be established pointwise.

### Reciprocal ruler

Write $A=-d\log f/du$ and $B=d\log h/du$. Primes below denote $u$ derivatives. For arbitrary $h$,

$$
\frac{dR}{ds}=\frac{1-uB}{f}.
$$

For $h=1/f$, $s=r+\text{constant}$ and $B=A$. Since

$$
A=\sum_i\frac{w_i}{1-w_i^2u^2/4}\ge1,\qquad A'\ge0 ,
$$

one obtains

$$
\frac{1}{R}\frac{d^2R}{ds^2}=\frac{u^2}{r^2}(A^2+A')>0.
$$

The result holds for the entire stated exterior, including arbitrarily weak positive loads. In the exponential limit $A=1$. The circumference test gives $\mathcal D>0$ for every nonzero spacing that stays inside the domain.

### Harmonic ruler

For $h=(1+u/2)^2$, $1-uB=g(u)$. Hence

$$
\frac{dR}{ds}=\frac{g(u)}{f(u)},\qquad
\frac{d}{du}\log\left(\frac{g(u)}{f(u)}\right)
=A-\frac{1}{1-u^2/4}\le0 .
$$

For $u>0$ the inequality is strict if two or more weights are positive. It is also strict in the exponential limit. The outward derivative $du/ds$ is negative. Therefore $d^2R/ds^2>0$ for every genuinely split harmonic model and $\mathcal D>0$. With one nonzero weight, $dR/ds=1$ and $\mathcal D=0$. The harmonic differences can be made arbitrarily small as the split approaches one stage. A perfect sign distinction need not be experimentally resolvable.

### A finite lower and upper bound for the reciprocal family

Fix central isotropic load $u_0=q/r_0$ and fractional spacing $z=d/r_0$ with $0<z<1$ and $u_0/(1-z)<2$. Suppress the subscript on $u_0$. For $F(u)=1/f(u)=\sum_{n\ge0}a_nu^n$, all $a_n$ are nonnegative. Substitution gives

$$
\mathcal D(F)=
\sum_{n\ge0}\frac{a_nu^n}{F(u)}\,d_n,\qquad
d_n=(1-z)^{1-n}+(1+z)^{1-n}-2.
$$

The sequence has $d_0=d_1=0$ and $d_{n+1}-d_n=z[(1-z)^{-n}-(1+z)^{-n}]>0$ for $n\ge1$. Multiplying $F$ by any nonzero series with nonnegative coefficients convolves the normalized index weights with a distribution on nonnegative integers. That operation cannot decrease this mean. The domain assumption guarantees convergence at all three stations.

Set $p_m=\sum_i w_i^m$. Since

$$
\log F=u+\sum_{j\ge1}\frac{p_{2j+1}u^{2j+1}}{(2j+1)2^{2j}},\qquad 0\le p_{2j+1}\le1,
$$

both $F/e^u$ and $(1/g)/F$ have nonnegative Taylor coefficients. It follows that

$$
\boxed{\mathcal D(e^u)\le\mathcal D(1/f)\le\mathcal D(1/g)} .
$$

The two endpoints can be written without a series,

$$
\mathcal D(e^u)=(1-z)e^{u/(1-z)-u}+(1+z)e^{u/(1+z)-u}-2,
\quad
\mathcal D(1/g)=\frac{u^2 z^2}{(1+u/2)[(1-u/2)^2-z^2]} .
$$

At the existing project setting $u_0=1/5$, $z=1/16$, the [certified exponential reading](https://github.com/s0m3body-github/relative-infinity-project/blob/0314d8f6b29afed8a20446376df95b2a7ed391c2/gravity/compact_binary/strong_fall/moving_shell/stress/junction.py) of approximately $+0.00015694685$ is therefore a lower bound to the displayed precision for the full reciprocal family. This numerical scale uses fixed model inputs. A physical comparison requires an independent mass and station calibration. The sign result requires no estimate of the mass once the two equal steps and spherical geometry are established.

### Measurement uncertainty across the whole reciprocal family

At the prescribed station triple $(u_0,z)=(1/5,1/16)$ the bounds are about $0.000156946849$ and exactly $10/56749$. The [rational calculation](stations.py) evaluates the two exponentials at $1/75$ and $-1/85$. For positive $x$ use terms through order 23 and bound the omitted tail by $(x^{24}/24!)/(1-x/25)$. Invert both bounds in reverse order for negative arguments.

Use units $r_0=1$. At each station let the error in $s$ be at most $e$ and the fractional circumference error be at most $e$, independently. For reciprocal rulers throughout the affected weak interval, $0<dR/ds<1$ by the formulas above, convexity and the asymptotic unit slope. Schwarzschild has unit slope. Each placement can therefore change $R$ by at most $e$. Nominal $R_0\ge1$. With $L$ the exponential lower bound, the worst reciprocal reading and largest reference reading obey

$
D_{\rm rec}\ge(2+L-2e)\frac{1-e}{(1+e)^2}-2,\qquad
D_{\rm Schw}\le(2+2e)\frac{1+e}{(1-e)^2}-2.
$

At $e=10^{-6}$ the first lower bound exceeds the second upper bound by more than $0.00014094$. An overlapping **bound** alone cannot establish ambiguity. At $10^{-4}$ hold the positions fixed, increase the central reading by a fraction $t$ and decrease both outer readings by $t$. Taking $t=D/(4+D)$ gives a zero observation for every reciprocal transfer in the interval. This explicitly realizes the overlap. For the one-stage harmonic control equal steps in $r$ give the false contrast $u_0^2z^2/[2(1-z^2)(1+u_0/2)^2]$.

### Interpretation

With the ordinary Einstein equations, a positive reading excludes vacuum and requires a negative radial null projection of the effective stress tensor somewhere. The geometric sign above is stronger, holding everywhere in each affected exterior. A cosmological constant contributes zero in this projection. A modified field theory may change the link between curvature and matter. It would have to explain this defocusing, the energy budget and stability.

One can also invert the test. Imposing zero radial Ricci focusing and asymptotic normalization fixes $dR/ds=1$, hence

$$
h(u)=\exp\!\left[\int_0^u \frac{1-f(t)}{t}\,dt\right].
$$

For the one-stage clock this yields the harmonic ruler. This is a necessary radial condition for Einstein vacuum. The remaining field equations are separate constraints. Choosing zero focusing solely to recover a desired exterior would introduce another postulate.

### A second necessary condition

With this reconstructed ruler $h_0$, the metric in areal radius has radial coefficient $1/f^2$. The [Misner–Sharp mass](https://arxiv.org/abs/gr-qc/9408002) in geometric units is $m=R(1-f^2)/2$. An asymptotically flat Einstein vacuum requires $m=q$. Differentiating $f^2=1-2q/R$ with $R=rh_0$ and $dR/dr=fh_0$ gives $df/dr=(1-f^2)/(2r)$. Integrating with the weak normalization fixes $(1-f)/(1+f)=q/(2r)$, hence $f=g(u)$ and $h_0=(1+u/2)^2$. No genuine fixed split has that clock. For the limiting clock the independently integrated $m/q$ is about 0.95891 at $u=1$, despite enforcing zero radial focusing. That calculation replaces the ruler for a diagnostic and cannot count as a derived physical law.

### Why material support matters even at weak load

Under the [stationary work model](../../compact_binary/strong_fall/support/derivation.md#a-restriction-for-every-smooth-clock-and-ruler-in-this-action), write $p_i$ for work conjugate to surface strain, $dq_i$ for active charge and $W$ for complete stationary work. Passive charge equals total $q$ by the ambient variation. Inertia equals $W$ by an additional hypothesis. The identity

$
 W-q=\sum_i(H_i\,dq_i+J_i p_i),\quad H=1/A-1,\quad J=1-B/A
$

follows by eliminating the layer energies. Universal equality on single surfaces forces $H=-uJ/2$. Add a second surface at $b>a$ with charges $m,n$ at $a,b$. The loads are $u_1=m/a+n/b$, $u_2=(m+n)/b$ and the works are $m^2/(2a)$ and $[(m+n)^2-m^2]/(2b)$. This leaves

$
 W-q=-\frac{mn}{2b}\left[J(u_1)-J(u_2)\right].
$

For the single-transfer harmonic model $J=u/2$. The registered example $m=n=0.04,a=1,b=2$ gives $W-q=-4\times10^{-6}$, even though its single surface cancels exactly. This is a test of the stated support action applied to that exterior. It says nothing adverse about the matter equations of general relativity.

If every such pair is realizable on a connected weak interval reaching zero, any $u_1>u_2>0$ there is attainable by choosing $a/b<u_2/u_1$ and solving for the charges. Exact equality forces constant $J$, hence $J=H=0$ by weak normalization. This fixes $A=B=1$. The resulting exponential reciprocal exterior has strictly positive station contrast **on the very same interval**. Exact universal fall in this action, metric propagation with these rulers and Einstein vacuum in that interval cannot hold together. No continuation to a critical orbit is needed. A finite experimental limit on differential acceleration is weaker than the premise of exact equality for every surface.

## What bending can distinguish

For a ray from and to infinity let $b$ be the conserved impact parameter, $x=q/b$ and $n=h/f$. The coordinate radius of closest approach is a different quantity. For an invariant comparison see [Keeton and Petters](https://arxiv.org/pdf/gr-qc/0511019). Put $y=u/n(u)$ on the outward weak branch. The turning point has $y=x$. The deflection is

$$
\alpha+\pi=2\int_0^1\frac{d\log u}{d\log y}\bigg|_{y=xt}\frac{dt}{\sqrt{1-t^2}} .
$$

Expanding $u=y n(u)$ about zero gives
$d\log u/d\log y=1+\sum_{j\ge1}y^j [u^j]n(u)^j$
by series inversion, where brackets select a coefficient. In particular with $p_3=\sum_i w_i^3$,

| Ruler | $[u^2]n$ | $[u^3]n$ | $[x^2]\alpha$ | $[x^3]\alpha$ |
| --- | ---: | ---: | ---: | ---: |
| Reciprocal | $2$ | $4/3+p_3/6$ | $4\pi$ | $48+2p_3/3$ |
| Harmonic | $7/4$ | $11/12+p_3/12$ | $15\pi/4$ | $(127+p_3)/3$ |

Both start with $4x$. The one-stage harmonic control gives the Schwarzschild coefficient $128/3$ at cubic order. To second order this observable distinguishes the rulers. The first dependence on the split enters through $p_3$ at third order. Distinct splits may have the same third moment.

The nominal second-order solar scale follows from $(\pi/4)(q_\odot/R_\odot)^2$ with the [IAU nominal conversions](https://arxiv.org/pdf/1510.07674#page=3), about $0.73$ microarcseconds. Predicting an instrument reading requires finite endpoints and angular calibration, solar spin and multipoles, and frequency-dependent propagation where relevant. A small formal difference does not establish feasibility. The static second-order coefficient is independent of the interior whenever the entire ray stays in the stated exterior.

For the finite receiver use the change in azimuth plus the difference between the outgoing and incoming ray angles to the outward radius, as in [Ishihara et al.](https://arxiv.org/abs/1604.08308). The source is at infinity. At the receiver $\psi=\arcsin[u_o/(x n(u_o))]$. With $y=x\sin\phi$, write $L=u(A+B)$. The missing azimuth from receiver to infinity is $\int_0^\psi(1-L)^{-1}d\phi$. The local angle adds $\psi$, so the correction to the asymptotic bending is

$
\alpha_o-\alpha_\infty=-\int_0^\psi\frac{L}{1-L}\,d\phi .
$

This convention fixes the isotropic receiver radius, the asymptotic impact parameter and the comparison direction. A real instrument needs independent calibrations for those quantities. Setting $b$ equal to the nominal solar radius does not guarantee that the periapsis clears the emitting surface.

## Minimum area, capture and the source

For the reciprocal family $R=r/f$ has a minimum at $uA=1$. The critical ray has $2uA=1$. Both are unique for fixed weights in the mathematical exterior. The minimum occurs at $2\sqrt2-2$ for one stage and 1 in the exponential limit. The material surface may cut off either feature. A minimum on a static slice does not settle whether a horizon forms in the complete spacetime.

Only the one-stage product tends to zero at the boundary $u=2$. With any genuine finite split the first formal zero would be at $2/\max_i w_i>2$. Extending the exponential law all the way to $r=0$ would likewise go outside the published domain.

For the reciprocal metric $|dt/dr|=f^{-2}$ along radial null rays but $|dr/d\lambda|=E$. The one-stage zero lies at a finite affine distance. The radial curvature projection above diverges there since $A=(1-u^2/4)^{-1}$. In the formally extended exponential case it is $-2E^2 q^2/r^4$, also singular despite the divergent coordinate time. Compare [Boonserm et al. on the throat](https://arxiv.org/abs/1805.03781) with the [parallelly propagated curvature analysis of Martínez and Nozawa, section 3.2](https://arxiv.org/pdf/2010.05183#page=21). Treating either endpoint as a regular black-hole horizon or an unobstructed passage needs further justification.

For example, in the reciprocal one-stage case let $q=E=1$ and integrate inwards from $r=1$ to $r=1/2+\epsilon$. The affine interval is $1/2-\epsilon$, whereas

$
\Delta t=\tfrac12-\epsilon+2\log[1/(2\epsilon)]+1/\epsilon-2.
$

The limiting null curvature, affine length and distant delay answer distinct questions. An event horizon concerns the causal past of future null infinity in a completed spacetime.

For an absorbing surface at $u_s$, rays from infinity encounter it up to impact parameter $q\min_{0<u\le u_s} h/(uf)$. The minimum lies on the surface for $u_s<u_{\rm crit}$. Deeper surfaces leave the threshold unchanged. The geometric capture threshold assumes an absorbing inner region inside the unstable orbit. Escaping radiation depends on emission, reflection, absorption, elapsed time and propagation. A surface can store energy. Its brightness needs a dynamical budget. [EHT Paper VI](https://arxiv.org/abs/2311.09484) studies thermal and reflective alternatives with explicit assumptions. The [project comparison](https://github.com/s0m3body-github/relative-infinity-project/blob/0314d8f6b29afed8a20446376df95b2a7ed391c2/gravity/orbits/clock_case/README.md) already distinguishes the VLTI and Keck reductions of the same image. They do not give two independent detections.

## What a dynamical model must supply

* State what matter and its surroundings exchange. Derive a common stationary exterior, surface balance and slowly translating inertia from the same equations. If an extra field carries the required negative radial projection under Einstein equations, test its energy, perturbations and boundary conditions. A sign alone cannot establish instability or stability.
* Specify multiple moving sources, initial data and the material response to tides and rotation. Derive the remaining post-Newtonian potentials, propagation and radiation. A check of two static coefficients cannot assign the eight other parameters of a ten-parameter PPN description. Compare the same completed model against [pulsar fall](../../compact_binary/strong_fall/README.md), [directional stress and radiation](../../compact_binary/strong_fall/moving_shell/stress/README.md) and clock data. One existing material completion predicts at least 24.86 ppm versus the [2018 limit of 2.60 ppm](https://arxiv.org/abs/1807.02059). Keep that failure attached to its own premises.
* For collapse, evolve the source surface, flux, trapped light and outgoing radiation. Specify which signals can reach an exterior observer, at what cost and by what deadline. Compare emitted and reflected light at that observer under the same mass and instrument calibration. Until these steps are supplied, the result concerns a prescribed exterior and a conditional capture cross section.

The present calculations add tests for a future completion. They supply no unique dynamics, collapse outcome or new experimental score.
