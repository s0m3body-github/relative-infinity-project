![](cover.png)

# From Hidden Phase to Unbounded Predictive Complexity in Reversible Wave Dynamics

*Martin Hajduch · Relative Infinity Project · 26 December 2026*

**Abstract.** Three disjoint packets hide a relative phase from every initial intensity window. At one percentage point of accuracy, four bits suffice forever on the chosen phase interval under unitary evolution. The massive Thirring equation turns that same phase into a difference in outgoing pulse speed.

Even a classical translating pulse converts a speed difference into a growing displacement. As more fixed windows become accessible, predicting their histories costs at least $\log_2 T-O(1)$ bits by deadline $T$. On suitable subintervals the cost is $\log_2 T+O(1)$. This fixed-resolution analogue of polynomial entropy gives one extra bit per doubling in the leading term.

**Mathematical research draft** · Fixed accuracy · Computer-assisted spectral proof

## 1. One message for the future

Let $\Psi=(u,v)$ be a field on the real line. Use laboratory time, characteristic speed one and total charge $Q=\int_{\mathbb R} (|u|^2+|v|^2)\ dx$. At preparation the encoder sees the entire input. It sends a single label. The decoder knows the field equation, apparatus and clock. Given a label and a permitted query, it must predict the reading without updates to absolute error $\epsilon=0.01$ in fractions of $Q$.

The spatial instruments record

$$
Y(t,X)=Q^{-1}\int_{X-12}^{X+12} (|u(x,t)|^2+|v(x,t)|^2)\ dx,
\qquad t+|X|+12\le T .
$$

Here $t\ge0$. The deadline allows the ends of the window to report to its centre and the centre to relay to the origin at speed one. All windows use simultaneous laboratory samples. We idealize synchronization, processing and bandwidth. Every query is chosen independently of the unknown preparation.

Write $N^{\ast}(T)$ for the least possible number of labels and $B^{\ast}(T)=\lceil\log_2N^{\ast}(T)\rceil$ for fixed-length bits. The decoder may output any prediction vector. At each finite horizon the observable pseudometric on preparations is the supremum of the reading differences over the admitted queries.

**Diameter lemma.** A set can share a label exactly when each coordinate has range at most $2\epsilon$. Necessity is the triangle inequality. Sufficiency follows by taking the midpoint of the supremum and infimum separately at each coordinate. Thus a pairwise incompatible set proves a lower bound. A cover by compatible sets proves an upper bound by resolving overlaps consistently. No probability distribution is assumed.

### Main result for disjoint preparations

For the common outer phase interval $I=[13\pi/16,15\pi/16]$ of Section 4, every initial intensity window has the same value throughout $I$. Compare two evolutions of these exact inputs.

| Observations | Preparation family | Fixed-length cost |
|---|---|---|
| Linear, all positive contractions | All of $I$ | Exactly 4 bits |
| Linear, spatial apertures | All of $I$ | At most 4 bits |
| Nonlinear, cone array | All of $I$ | At least $\log_2 T-O(1)$ |
| Nonlinear, cone array | Suitable intervals $J\subset I$ | $\log_2 T+O(1)$ |

The nonlinear array uses preinstalled centres $12k$ in $0.04t\le X\le0.11t$. Its accessible extent grows with $T$. The proof uses the companion spectral certificate and [Saalmann’s Theorem 1.2](https://arxiv.org/pdf/1807.00623#page=3). Section 10 gives a further result for a single moving window. The [proposed uniform estimate](../hidden-phase-review/uniform.md) needed for the stronger full-interval conclusion is under review.

## 2. A wave whose speed is given

In dimensionless laboratory coordinates the signal speed is one. Consider the massive Thirring equations in our conventions,

$$
i(\partial_t+\partial_x)u=v-|v|^2u,\qquad
i(\partial_t-\partial_x)v=u-|u|^2v .
$$

Denote the velocity by $b$ to distinguish it from the field $v$. Fix $a=\pi/6$, $b_0=1/4$, $b_1=1/2$ and let $b$ range over the entire closed interval $[b_0,b_1]$. Define

$$
\gamma=(1-b^2)^{-1/2},\quad s=\gamma b,\quad \xi=\gamma(x-bt),\quad
f(\xi)=\arctan\left[\tan(a/2)\tanh(\sin a\ \xi)\right].
$$

Take $A=\sqrt{2 f'(\xi)}$ and $\psi=\cos a\ (sx-\gamma t)$. The exact wave is

$$
u=\sqrt{\gamma+s}\ A e^{i(\psi+f)},\qquad
v=\sqrt{\gamma-s}\ A e^{i(\psi-f)} .
$$

For verification, $f'=\cos(2f)-\cos a$, $A'/A=-\sin(2f)$ and $(\gamma+s)(\gamma-s)=1$. Substitution gives $i(\partial_t+\partial_x)u/u=(\gamma-s)(e^{-2if}-2f')$, which equals $v/u-|v|^2$. The second equation follows with $s$ and $f$ reversed in this last expression. The density is $4\gamma f'(\xi)$, so the charge is $4a$ at every speed.

For a window of radius $R$ with signed displacement $d$ from the wave centre, the exact recorded fraction is

$$
W(b,d)=\frac{f(\gamma(d+R))-f(\gamma(d-R))}{a},\qquad R=12.
$$

This formula is even in $d$. It uses one simultaneous lab-time slice. The moving window is a prescribed readout path in laboratory coordinates. We do not assume a Lorentz-contracted proper detector.

**Reporting rule.** A record at time $t$ centred at $x$ is admitted when $t+|x|+R\le T$. For example, spatial samples can report to the centre of their window in time $R$, then relay to the origin at speed one. This idealizes synchronization, integration, bandwidth and processing delay. The set of allowed requests is identical for every preparation. No instrument is aimed using the unknown speed.

### Two uniform estimates

* If $|d|\le6$, the window contains the six units on either side of the wave centre. If $|d|\ge18$, it misses that inner interval apart from a possible endpoint. The mass fraction outside it is at most $4\tan(a/2)e^{-6}/a<0.006$, using $1-\tanh z\le2e^{-2z}$. The near and far readings therefore differ by more than 0.988, well over $2\epsilon$.
* Uniformly over $b,d$, one may use $|\partial_b W|_{d\ \text{fixed}}\le1$, $|\partial_d W|\le1$ and $|d\ \partial_d W|\le10$. Indeed $f'(z)\le0.135\ \mathrm{sech}^2(z/2)$ and $|zf'(z)|<0.2$ since $\mathrm{sech}^2(z/2)\le4e^{-|z|}$. In the first derivative use $\gamma'/\gamma=b/(1-b^2)\le2/3$. In the last use $\gamma d=\gamma(d\pm R)\mp\gamma R$ at the two endpoints, $\gamma<1.16$ and $a>0.5$.

These deliberately loose constants suffice for all three proofs.

## 3. Three costs for the same wave

![](aperture.svg)

**Figure 1.** Two alternative solutions at $t=192$. The selected detector integrates over $[36,60]$. The curves are exact densities for speeds 1/4 and 1/2.

**Fixed window.** The history is $W(b,bt)$. Its speed derivative is bounded by $1+10/b_0=41$, uniformly in time. Partition the speed interval into bins of width at most $2\epsilon/41$. The diameter criterion supplies a finite code for every deadline. Since the minimum is a bounded nondecreasing integer, it is eventually constant.

**Moving window.** Put $r=b-b_0\in[0,1/4]$. The history is $W(b_0+r,rt)$. For $r>0$ the derivative with respect to $\log r$ has magnitude at most $r+10<11$. Use one bin for $0\le r\le\epsilon/(1+T)$, where the direct derivative is at most $1+T$. Partition the remaining range into intervals of log-width at most $2\epsilon/11$. This gives $O(\log T)$ labels.

For a lower bound let $\tau=(T-18)/(1+b_1)$ for $T>18$. All moving-window samples through $\tau$ are admissible. Choose

$$
r_j=6\cdot 4^j/\tau,\qquad j=0,1,\ldots,\quad r_j\le1/4 .
$$

At the allowed time $t_j=6/r_j$, wave $j$ is six units from the moving window centre. Every faster member of this list is at least 24 units away. Each pair is incompatible. The list has $\Theta(\log T)$ members. Hence **$B^{\ast}=\log_2\log T+O(1)$**.

Even the fixed schedule $t_j=4^j$ suffices. Use $r_j=6/4^j$ for $j\ge3$ through the last admissible report. At $t_j$ every faster member is at least 24 units away. This gives the same order with logarithmically many samples. A single terminal reading has bounded cost.

**Distributed array.** The array has centres $12j$ for integer $j$. For any fixed window and time the speed derivative is at most $1+T$. Speed bins of width $2\epsilon/(1+T)$ suffice for the entire array, giving $O(T)$ labels.

At the same time $\tau$ as above choose speeds $b_j=b_0+24j/\tau\le b_1$. For any pair take the array centre nearest the slower wave. It lies within six units of that wave and at least 18 from the other. The report arrives by $T$ because $|x|\le b_1\tau+6$. The array contains all these windows in advance. There are $\Theta(T)$ incompatible preparations, so **$B^{\ast}=\log_2 T+O(1)$**.

At each deadline only finitely many sites contribute. A permanently bounded array eventually sees all the waves leave and has a finite ceiling.

## 4. A phase invisible to every initial aperture

![](orange.png)

Take $g(x)=\exp[-1/(1-(x/4)^2)]$ on $|x|<4$ and zero elsewhere. In both equations set the same two initial components

$$
u(x,0)=v(x,0)=K\lbrace g(x)+e^{i\theta}[g(x-12)+g(x+12)]/2\rbrace,
$$

where $K^2\int g^2=0.8$. Thus $Q=2.4$. The supports are disjoint, so $|u|^2+|v|^2$ agrees pointwise for all phases. A measurement that recombines distant coherent modes could distinguish phases already at preparation.

### Exact cost for a stronger linear receiver

Remove the cubic terms in Section 2. In Fourier space the generator has Hermitian symbol with diagonal $k,-k$ and off-diagonal entries 1. Evolution is unitary. After normalizing charge, write the field as $C_t+e^{i\theta}O_t$ where $C_t\perp O_t$, $\Vert C_t\Vert ^2=2/3$ and $\Vert O_t\Vert ^2=1/3$. For $0\le P\le1$ let the reading be its quadratic form. Orthogonality gives $|\langle C_t,PO_t\rangle|\le\Vert C_t\Vert \Vert O_t\Vert /2$ by inserting $(2P-1)/2$. For any two phases a projection onto an equal superposition of the two unit modes, with suitable phase, attains the largest difference. The class contains every such projector in advance. Hence

$$
d(\theta,\phi)=\frac{2\sqrt2}{3}\left|\sin\frac{\theta-\phi}{2}\right|,
\qquad
\delta=2\arcsin\left(\frac{2\epsilon}{2\sqrt2/3}\right).
$$

A compatible class has pairwise circular distances at most $\delta$. Fix a member and unwrap the others into $[-\delta,\delta]$ about it. Since $2\delta<\pi$, distances in that chart are ordinary distances. The class lies in an arc of length $\delta$, even if it is disconnected. Conversely such an arc works by the diameter lemma. Covering by arcs gives **exactly 149 labels on the circle and 10 on $I$**, the ceilings of $2\pi/\delta$ and $(\pi/8)/\delta$. The [rational check](precision.py) compares the squared diameters of equal arcs just above and below each threshold. Spatial windows inherit both upper bounds.

## 5. How phase selects outgoing speed

![](spectrum.svg)

*Figure 2. The large rectangle contains one root for every nominated phase. The smaller rectangles enclose it at the endpoints. The other root is its reflection in rapidity.*

Change the sign of the second field for [Saalmann’s Lax pair](https://arxiv.org/pdf/1807.00623#page=3). Put $\lambda=-e^{-i(a+ih)/2}$. The strip $0<a<\pi$ covers the second quadrant. After removing the vacuum factor, the entry that tests decay equals the scattering coefficient $\alpha$. The real, even shape of each bump makes its zero-phase transfer symmetric by reversing space and transposing the ordered products. A phase rotation acts by diagonal conjugation. With equal outer phases the coefficient therefore has the form

$$
F(a+ih,\cos\theta)=A(a+ih)+B(a+ih)\cos\theta.
$$

**Spectral lemma.** Throughout $I$ there are precisely two simple zeros in quadrant II and no axial resonances. One zero lies in $0.19<a<0.30$, $0.045<h<0.105$. The other has the same angle and opposite $h$. The rightward speed $b=\tanh|h|$ lies strictly inside the cone and varies on every nondegenerate phase subinterval.

The [companion certificate](certificate.md) proves the count. It closes the unbounded region analytically, bounds the normalized transfer errors and checks a common signed coordinate at the four corners of each full cosine strip. This reduces the original 217,809 tests to 1,659 rows including the closing chord. Both checks return identical integer minima. The whole winding is two and the smaller winding one. Reflection accounts for both multiplicities. Simplicity gives analytic dependence by the implicit function theorem. The disjoint height enclosures force nonconstancy. No assumption of monotonicity between samples is needed.

A [second count with Arb](../../../../synthesis/consolidation/returns/pattern/compact/balls/proof.md) uses Taylor transfers and a parameter-dependent Krawczyk test. It gives $db/d\theta>0$ throughout $I$. At the endpoints $b$ increases from 0.0653891 to 0.0823080. The step from spectral data to an actual window reading follows below.

## 6. From two poles to one measured pulse

Apply [Saalmann’s Theorem 1.2](https://arxiv.org/pdf/1807.00623#page=3) for each phase. The compact smooth data lie in $(H^2\cap H^{1,1})^2$. The [root count](certificate.md) supplies $G_2$ with distinct velocities. See [Section 11](#what-the-comparison-establishes) for the alternative hypotheses. For each fixed phase the theorem gives a reflectionless two-soliton field with these poles and nonzero adjusted norming constants. The componentwise field error is $O_\theta(t^{-1/2})$ uniformly in any fixed closed interior cone, for example $-0.2\le x/t\le0.2$. All apertures used below lie inside this enlarged cone eventually. For the charge on any fixed-length aperture use

$$
\left|\Vert \Psi\Vert _{L^2(D)}^2-\Vert S\Vert _{L^2(D)}^2\right|
\le\Vert \Psi-S\Vert _{L^2(D)}(2\sqrt{2.4}+\Vert \Psi-S\Vert _{L^2(D)}).
$$

Here $\Psi$ is the actual field, $S$ the reflectionless field and $D$ the interval. This uses conserved total charge and avoids any global integration of a cone estimate.

**A finite-dimensional reduction.** Use the first formulation in [Saalmann, (2.11), (2.17), (2.22)–(2.24)](https://arxiv.org/pdf/1807.00623#page=7). Denote the two upper half-plane poles by $w_j=\lambda_j^{-2}=e^{-h_j+ia_j}$ and the spectral variable by $\zeta$. Here $c_j$ denotes the adjusted residue matrix parameter. Before adjustment it is $-2C_j/\lambda_j^2$ for the original norming constant $C_j$. The [normalization note](../hidden-phase-review/norming.md) derives both residues. Put

$$
q_j=c_j\exp\left[\tfrac i2(w_j-w_j^{-1})x-\tfrac i2(w_j+w_j^{-1})t\right].
$$

Then $|q_j|=|c_j|\exp[-\kappa_j(x-b_jt)]$, $\kappa_j=\cosh h_j\sin a_j$, $b_j=-\tanh h_j$. In particular the left-moving factor is exponentially small uniformly on $x\ge-12$. This half-line is useful for also treating the fixed receiver. The other exponential can have arbitrary magnitude.

For reflectionless data there is no real-axis jump. Write the first row of the normalized meromorphic matrix as

$$
M_{11}=1+\sum_j A_j/(\zeta-w_j),\qquad
M_{12}=\sum_j B_j/(\zeta-\bar w_j).
$$

The residue conditions are precisely

$$
A_j=w_j q_j\sum_k\frac{B_k}{w_j-\bar w_k},\qquad
B_j=-\bar q_j\left(1+\sum_k\frac{A_k}{\bar w_j-w_k}\right).
$$

Divide both right-pole equations, including their left sides, by $1+|q_R|$. All coefficients and right sides are bounded. Set $q_L=0$ temporarily. Then $A_L=B_L=0$. Ordering the left equations first gives a block triangular system. The determinant of the scaled right block, with $w=w_R$, $q=q_R$, is

$$
\frac{1+wr}{(1+|q|)^2},\qquad r=\frac{|q|^2}{4(\mathrm{Im}\ w)^2}.
$$

Its modulus is at least $\frac12\min(1,\mathrm{Re}\ w/[4(\mathrm{Im}\ w)^2])>0$ because $a<0.30$. The adjugate formula now bounds the inverse independently of $|q_R|$. Restoring $q_L$ changes the bounded system and its right side by $O_\theta(|q_L|)$. For late times the inverse perturbation series converges uniformly in $x\ge-12$. The coefficients, hence $M_{11}(0)$, differ from the one-pole answer by $O_\theta(e^{-ct})$ there for some $c>0$. This proof only inverts a four-by-four scalar system.

Solving the one-pole equations gives

$$
M_{11}^{R}(0)=\frac{1+\bar w r}{1+w r},\qquad
|w|r=e^{-2\kappa(x-bt-s)},\qquad
s=\frac{1}{2\kappa}\log\frac{|w||c_R|^2}{4(\mathrm{Im}\ w)^2}.
$$

Equation (2.24) identifies the first quantity with the exponential of **minus** half the imaginary unit times the charge to the right of $x$. To fix the $4\pi$ ambiguity, take the ratio of the two tail phasors. It lies uniformly near one on the connected half-line and tends to one as $x\to+\infty$, where both tails vanish. Its small continuous argument therefore yields the actual tail difference. Equivalently, continuously increase the aperture from zero width to 24 within the enlarged cone.

## 7. From the tail integral to a common start

**Check in the reciprocal variable.** In [the second formulation, (2.26)–(2.28)](https://arxiv.org/pdf/1807.00623#page=8) the lower pole is $z=1/w=\lambda^2$ and the exponent has the opposite spatial sign. The same row system holds with $z,\hat q$. The reconstruction has the opposite sign. The [corrected column conversion](../hidden-phase-review/norming.md) gives $c_R=-w\hat c_R$ for corresponding parameters. Since $|\mathrm{Im}\ z|=|\mathrm{Im}\ w|/|w|^2$, we obtain $|w||c_R|^2/(\mathrm{Im}\ w)^2=|z||\hat c_R|^2/(\mathrm{Im}\ z)^2$. Thus the shifts agree and the phasors are conjugate.

Let $\gamma=\cosh h$, $b>0$ be the rightward speed and $f_a(u)=\arctan[\tan(a/2)\tanh(u\sin a)]$. The argument of $1+e^{ia}e^{-2\kappa y}$ is $a/2-f_a(\gamma y)$. Subtracting the two endpoint tails therefore gives

$$
W_\theta(d)=\frac4{2.4}\lbrace f_a(\gamma(d+12))-f_a(\gamma(d-12))\rbrace,
$$

$$
Y_\theta(t,X)=W_\theta(X-b(\theta)t-s_\theta)
+O_\theta(t^{-1/2})+O_\theta(e^{-ct}) .
$$

The remainder is uniform in the allowed window centres for each phase. The estimate includes $X=0$. The outgoing pulse carries $4a$, but the original denominator is **2.4**. The late shift is fixed for each phase. Its continuity will never be required.


### Visibility and continuity

When $|d|\le6$, the window contains the inner six spatial units on either side. The fraction is at least

$$
(8/2.4)\arctan[\tan(0.095)\tanh(6\sin 0.19)]>0.2574 .
$$

At $|d|\ge42$ the window is beyond distance 30. Bounding the hyperbolic tangent tail gives at most $(16/2.4)\tan(0.15)e^{-60\sin 0.19}<0.000013$. The [portable replay](replay.json) checks both inequalities by rational Taylor bounds. They suffice even with two errors of $\eta=0.005$. On the enclosed parameter ranges $W_\theta$ varies continuously in sup norm. It has uniformly bounded $\partial_d W_\theta$ and $d\ \partial_dW_\theta$ by the explicit exponential tails.

The finite-time fields vary continuously with the phase. For example along each characteristic the cubic term only rotates that component. Growth of its modulus is bounded by the other modulus, giving an exponential sup bound on each finite time interval. On the resulting bounded ball the local terms are Lipschitz, so the characteristic integral equations and Grönwall give uniform continuous dependence for bounded times. Fixed-width integrals inherit this property.

Allow all $0\le X\le0.11t$ for this step, including the origin. For each positive integer $n$ and rational $p$ let

$$
F_{n,p}=\lbrace \theta\in I:\ |Y_\theta(t,X)-W_\theta(X-b(\theta)t-p)|\le\eta
\text{ for every such }X,\ t\ge n\rbrace.
$$

These sets are closed by continuity at each fixed query. They cover $I$ by individual convergence and uniform approximation of a single finite shift by a rational. In every open subinterval, apply Baire category to a nondegenerate closed interval inside it. One of the closed sets contains an interval. Hence the union of their relative interiors is open and dense in $I$. This gives neither a full-measure statement nor a known onset time. Choose a compact neighbourhood $J$ in one such interior. The speed image $b(J)$ is an interval of positive length by analyticity and the separated endpoint boxes.

## 8. Three receivers after scattering

![](blue.png)

*Conceptual illustration of the array. Only a fixed list of window positions enters the argument.*

**Array.** At $t=(T-12)/1.11$, choose speeds spaced by $48/t$ in $b(J)$. The installed site nearest the slower trial centre $bt+p$ is within six units of it and at least 42 from the faster centre. The selection only witnesses a difference between two pre-existing record vectors. The strict uniform speed margin keeps this site inside the cone at late times. Near minus far minus $2\eta$ exceeds $2\epsilon$. This packs $\Omega(T)$ labels, even at one snapshot. On a fixed geometric schedule use the last admissible time, still of order $T$.

For the upper bound cover early histories by finitely many sets of diameter $\le2\epsilon$ by finite-time continuity and compactness. Also partition by profile shape in sup norm at diameter $\epsilon-\eta$, using finitely many sets. Intersect with speed bins of width $(\epsilon-\eta)/(LT)$ where $L>0$ bounds $|\partial_dW|$. Late differences are at most $2(\epsilon-\eta)+2\eta$. The number of labels is $O(T)$. Thus $B^{\ast}=\log_2T+O(1)$.

**Centre.** Since $b$ is bounded below by a positive constant and $p$ is fixed, the trial profiles eventually vanish uniformly at the origin to any chosen accuracy. A finite cover of the earlier histories then suffices for all time. The nondecreasing integer label count eventually stabilizes.

**One moving window.** Choose any $b_0$ in the interior of $b(J)$ and prescribe $X(t)=b_0t+p$ once. After a fixed start it is in the cone. Earlier queries are again covered by finite-time continuity. Let $r=b-b_0$. The late comparison profile is $W_\theta(-rt)$. Partition first by shape. Use one bin for $|r|\le(\epsilon-\eta)/(2LT)$ and, on each side, bins of constant width in $\log|r|$ chosen so that the displacement contribution is at most $\epsilon-\eta$. This uses the bound on $|d\ \partial_d W|$. Thus $O(\log T)$ labels suffice.

For a matching lower bound use observation times $t_j=8^j$ and choose $r_j=6/t_j$ for all sufficiently large $j$ with $(1+b_0)t_j+|p|+12\le T$. At $t_j$ that trial centre is six away and all earlier indexed, faster centres are at least 48 away. There are $\Theta(\log T)$ pairwise incompatible preparations. Hence $B^{\ast}=\log_2\log T+O(1)$. A schedule $4^j$ works as well by retaining even indices. The receiver speed and offset here depend on the existence interval. This does not assign that rate to index 14.

## 9. A lower coefficient on the entire phase interval

The following refinement needs no location for $J$. Write $V=b(I)$ and let $|V|$ denote length. Enumerate the compact sets $E_i=b(F_{n_i,p_i})$. They cover $V$. At a common late time $t$ the normalized trial centres from the first $m$ sets fill

$$
U_m(t)=\bigcup_{i=1}^m(E_i+p_i/t).
$$

For fixed $m$ its length tends to $|\bigcup_{i\le m}E_i|$. Indeed translation is continuous in $L^1$ for each bounded measurable indicator, and the difference of the union indicators is bounded by the sum of those differences. Equivalently approximate the finitely many compact sets in measure by finite unions of intervals.

A lattice of spacing $48/t$ with a suitably chosen origin hits $U_m(t)$ in at least $t|U_m(t)|/48$ points, by averaging the origin over one period. This auxiliary lattice selects **preparations**, while the physical array keeps its original spacing 12 and origin. Choose a realizing phase for each point. With $m$ fixed, two selected points might be witnessed by the same phase through different offsets. This is impossible at spacing $48/t$, since the near/far test would give contradictory readings at a single site for that phase. Every pair passes the same separation test as in Section 8. For fixed $m$ all onsets and offsets involved are finite and the cone margin is uniform.

Take the lower limit in $T$ first, then increase $m$. Countable continuity of length from below yields

$$
\liminf_{T\to\infty}\frac{N^{\ast}_{\mathrm{array}}(I,T)}{T}
\ \ge\ \frac{|V|}{48(1.11)}
\ \ge\ \frac{\tanh(0.076)-\tanh(0.073)}{48(1.11)}>0 .
$$

This proof uses only one snapshot at $t=(T-12)/1.11$ for each deadline. A fixed geometric schedule incurs the corresponding loss by its maximum time ratio. The lower bound persists when adding sites or preparations.

### Full histories give a larger coefficient

Hajduch proposed observing earlier, when a pulse is nine units ahead of an installed site. This gives a factor of eight. Placing it at the **aperture edge** gives a factor of 24. Both refinements require access to the full history. The same two records in any comparison are always read at the same site and time.

Write $u,p$ for the velocity and trial offset of a preparation. Fix $m$ and $\delta>0$. Repeat the lattice argument above with spacing $(D+\delta)/t$ in $U_m(t)$. Order any two selected trial centres by their positions at $t$, with left one $ut+p$ and gap $G\ge D+\delta$. The order of their velocities need not agree.

Choose the site $X=12\lfloor(ut+p-r)/12\rfloor$. At time $t-\tau$, where $\tau=(ut+p-r-X)/u$, the left centre is exactly $r$ units ahead of $X$. Since $u>0.04$, we have $0\le\tau<300$. For the right offset $p'$ and $P=\max_{i\le m}|p_i|$, the earlier gap satisfies

$$
G(1-\tau/t)+(p'-p)\tau/t
\ \ge\ (D+\delta)(1-300/t)-600P/t\ \ge\ D
$$

for all sufficiently large $t$. The strict speed margins and bounded offsets put $X$ in the permitted cone at this earlier time, beyond all selected onsets. Its report arrives by $1.11(t-\tau)+12\le T$.

### Why two units suffice

For $r=9$ and $D=6$ the near profile exceeds $0.2395$ and the far one is below $0.123$. For the first estimate add the contributions from lengths 3 and 21 on opposite sides of the pulse. For the second, the nearest endpoint is at least 3 away. The next estimates use the same argument with a different choice of site.

For $r=12$ and $D=2$ the near profile exceeds $0.158$. Use $a=0.19$ and $\gamma=1$ in the contribution from distance 0 to 24. For distances at least 14 the far profile is at most

$$
\frac53 \tan(a/2)\ [1-\tanh(2\sin a)] < 0.119 .
$$

Indeed arctangent is 1-Lipschitz. The product increases with $a$ since its logarithmic derivative is $1/\sin a-2\cos a\ [1+\tanh(2\sin a)]\ge 1/a-2(1+2a)>0$ up to $0.30$. Substitute that endpoint. Even after two errors of $0.005$, the gap exceeds $0.029>2\epsilon$. The [rational check](../hidden-phase-review/contrast.py) verifies both pairs of constants.

Thus distinct lattice points require distinct labels, even if a phase admits several trial shifts. First let $T$ tend to infinity at fixed $m,\delta$, then let $m$ grow and finally decrease $\delta$ to zero. The count is at least $t|U_m(t)|/(2+\delta)$, giving

$$
\liminf_{T\to\infty}\frac{N^{\ast}_{\mathrm{array}}(I,T)}{T}
\ \ge\ \frac{|V|}{2(1.11)} .
$$

This improves the lower coefficient for labels. The bit growth order is unchanged. The full-interval upper bound remains open.

**Subsequent addendum for review.** The [two orientations of the aperture](../hidden-phase-review/coefficient.md) reduce the separation to 0.67. A [spectral derivative check](../hidden-phase-review/speed.md) and a [proposed uniform limit](../hidden-phase-review/uniform.md) address the full coefficient separately. The printed paper retains the argument above.

### The prescribed phase-14 receiver

Let $\theta_{\ast}=14\pi/16$ and prescribe $X(t)=b(\theta_{\ast})t+d$ with **exact** speed. If $m=W_{\theta_{\ast}}(d-s_{\theta_{\ast}})>2\epsilon$, the matched reading tends to $m$. Every preparation with a different speed gives a limiting reading of zero. Choose $\delta>0$ with $m-3\delta>2\epsilon$.

Given finitely many already selected unmatched phases, take a late observation time when all their readings are below $\delta$ and the matched reading exceeds $m-\delta$. By continuity at this finite time, choose another unmatched phase within $\delta$ in reading of the matched one. Arbitrarily close unmatched phases exist by analyticity and nonconstancy. This adds one incompatible preparation while preserving all previous pair witnesses. Each finite stage has a finite reporting deadline. By monotonicity $B^{\ast}(T)\to\infty$. Any unbounded schedule suffices. No rate follows.

Choosing $d=s_{\theta_{\ast}}$ guarantees visibility existentially. Even an integer offset within six of that shift works. The [separate zero-offset estimate](../hidden-phase-review/matched.md) uses stronger scattering hypotheses. A fixed speed error eventually moves the target out of a bounded window. A dense open set of good phases alone cannot decide a specified phase.

## 10. When the matched wave misses the window

**Speed statement.** For Lebesgue-almost every $v\in V$ and every fixed finite offset $d$, the single prescribed receiver $X(t)=vt+d$ on the entire phase interval requires $\Omega(\log T)$ labels, even if it reads only at $t_j=16^j$. The good speeds include a relatively open dense subset. The exceptional set can be chosen independently of $d$. No visibility assumption on the exactly matched pulse is needed.

**Proof.** By the Lebesgue density theorem almost every point of each compact speed image $E_i$ in Section 9 is a density-one point of that set. Countably many null sets are still null and the images cover $V$. Fix one such $v\in E_i$ and its trial shift $p_i$. Independently, the interiors of the $E_i$ have dense union in $V$ by Baire applied on every subinterval of $V$. Interior points away from the endpoints of $V$ are density-one points.

For any $d$ put $D=d-p_i$, choose $\sigma=1$ for $D\ge0$ and $-1$ otherwise, and write $A=|D|$. For each sufficiently large $j$, the interval

$$
v+\sigma[(A+3)/t_j,(A+6)/t_j]
$$

meets $E_i$. Indeed it has length $3/t_j$, and the complement of $E_i$ inside the centred interval of radius $(A+6)/t_j$ has length $o(1/t_j)$ for this fixed $A$. Select a speed there and a realizing preparation in the corresponding $F_{n_i,p_i}$. Its trial centre at time $t_j$ is three to six units from the receiver. An earlier choice at index $k<j$ is now at distance at least

$$
(t_j/t_k)(A+3)-A\ \ge\ 15A+48 .
$$

Thus the new preparation is incompatible with all preceding ones at this one scheduled query. The window is eventually in the cone and the report arrives by $(1+v)t_j+|d|+12$. The packing has $\log_{16}T-O_{v,d}(1)$ members. In particular $B^{\ast}\ge\log_2\log T-O_{v,d}(1)$. This uses the receiver's actual speed. It need not be the speed of a particular nominated initial phase.

**An upper bound after an arbitrarily small exclusion.** For any $\delta>0$ take $K$ to be the union of the first $m$ closed good sets, with $m$ large enough that both $|I\setminus K|<\delta$ and $|V\setminus b(K)|<\delta$. This follows by continuity from below in the two finite intervals. Choose $\delta$ smaller than both interval lengths. The same compact $K$ works for all three instruments. Each constituent has a common onset and trial shift, so finite addition gives the array and central upper bounds from Section 8. The array lower bound follows from Section 9 with positive speed measure. For the moving upper bound on one constituent, write $y=d-p_i-(b-v)t$. The derivative for a fixed shape in log relative speed is bounded by

$$
|(b-v)t\ W_\theta'(y)|\le \sup_z|zW_\theta'(z)|+|d-p_i|L .
$$

The two-sided log bins and small innermost bin therefore work for every fixed offset. The density argument on the finite collection gives the reverse bound for almost every $v\in b(K)$, for every fixed $d$. Thus on the **same arbitrarily large compact subfamily** the central, moving and array costs are eventually constant, $\log_2\log T+O(1)$ and $\log_2 T+O(1)$ respectively, with the stated speed qualification. No uniformity as $\delta\downarrow0$ has been proved.

The speed statement cannot settle a specified real number by itself. A sufficient local certificate at the exact phase-14 speed would be membership in the interior of a single $E_i$, or density one there. Either would give the scheduled lower bound even for zero offset. Section 9 gives a different route to divergence if the matched pulse is visible.

## 11. What the comparison establishes

An isometry preserves a finite net of a compact input family at every time. For unit fields and a positive contraction, the difference of readings is at most twice the norm distance. An input net of radius $\epsilon/2$ therefore works forever. Unitarity gives this property in Section 4. A common modulus of continuity of the measurements matters when their number grows.

Translation already makes a prescribed classical pulse sensitive to a speed error over time. Here the nonlinear three-packet evolution turns a phase invisible to every initial aperture into such a speed difference. Nonlinearity alone would not ensure this effect.

**Which entropy?** Let $C_T(r)$ be the minimum number of closed supremum-norm balls of radius $r$, centred on actual histories, covering the admitted histories. The diameter lemma gives

$$
C_T(2\epsilon)\le N^{\ast}(T)\le C_T(\epsilon).
$$

For the first inequality choose a representative of each used label. The second uses the centres as predictions. This is a fixed-resolution analogue of [Marco’s polynomial entropy](https://arxiv.org/abs/0907.5363) for a specified observation protocol. We take no zero-error limit and assign no entropy to the entire field flow. A linear label count gives $\log_2 T+O(1)$ bits. Exponential growth of the distinguishable histories would cost order $T$ bits. Related questions include [estimation entropy](https://arxiv.org/abs/1605.03210) and [dynamical phase retrieval](https://arxiv.org/abs/2102.00536).

### What remains open

[He, Liu and Qu](https://arxiv.org/pdf/2307.15323#page=3) give a separate resolution theorem for weighted data through two derivatives, generic poles and distinct speeds. The [hypotheses and open question](../hidden-phase-review/next.md) distinguish uniformity in the ray from uniformity in the preparation. For the full-interval upper bound, a common onset of 0.005 aperture accuracy would suffice. It even bounds the shifts automatically. Otherwise phases with escaping shifts would converge along a subsequence, yet give a vanishing profile at a fixed late site where the limiting preparation is bright. This contradicts finite-time continuity with the margins in Section 7. The [aperture argument](../hidden-phase-review/uniform.md) and [residue conversion](../hidden-phase-review/norming.md) merit specialist scrutiny.

### Reproduction and contributions

The [integer audit](README.md) and [Arb check](../../../../synthesis/consolidation/returns/pattern/compact/balls/README.md) share the analytic tail estimate. A separate field evolution through time 600 gave endpoint speeds 0.065516 and 0.082397. The two histories differ by 0.301 of total charge at site 36 but by less than 0.001 at site 48 on the finest grid. Finite simulations cannot establish uniform asymptotics.

**Martin Hajduch**, author and founder of Relative Infinity, contributed the phase factorization, local uniformity argument, alternative pole reduction, endpoint simplification, sharp linear covering argument and time adjustment in Section 9. The project provides the software. OpenAI Codex assisted extensively with mathematics, software, analysis, writing and layout. The scenes are AI illustrations. The vector figures use the stated formulas and enclosures. External peer review and laboratory validation remain outstanding.
