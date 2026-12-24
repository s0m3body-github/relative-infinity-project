# From the two zeros to the prediction cost

**Proof for review · 22 December 2026**

Take the compact phase family $I=[13\pi/16,15\pi/16]$ in the [spectral certificate](certificate.md). This argument uses that certificate and [Saalmann's Theorem 1.2](https://arxiv.org/pdf/1807.00623#page=3) as inputs. The theorem is used as stated in the preprint. The computational replay does not verify its proof.

## 1. Operational statement

A predictor receives a single fixed-length label at preparation. Its answer for each specified query can be any real number. It gets no updates. The law, apparatus and clock are known. With signal speed one and laboratory coordinates, request

$$
Y_\theta(t,X)=\frac{1}{2.4}\int_{X-12}^{X+12}(|u|^2+|v|^2)\,dx,
\qquad t+|X|+12\le T .
$$

Here $t\ge0$, and the reporting deadline includes light travel from the aperture to its centre and then to the origin. Put $\epsilon=0.01$. A class can share a label if and only if its range in every coordinate has width at most $2\epsilon$. Decode by the midpoint of the two extrema, using infima and suprema if necessary. Write $N^*$ for the minimum number of labels and $B^*=\lceil\log_2N^*\rceil$. Array sites are installed in advance at $X=12k$, $k\in\mathbb Z$, and only sites with $0.04t\le X\le0.11t$ are queried.

**Claim.** Each point of a relatively open dense subset of $I$ has a compact phase neighbourhood $J$ of positive length with $N^*_{\mathrm{array}}(J,T)=\Theta(T)$. On all of $I$, the same array requires $\Omega(T)$ labels. Section 5 gives a lower coefficient. A matching upper bound on all of $I$ remains open. On the same $J$ one can arrange a moving window with $\Theta(\log T)$ labels, while the central window needs only $O(1)$. Section 7 extends the moving lower bound to almost every speed, for **every** fixed offset.

**Linear comparison.** Every initial spatial intensity agrees at every phase because the packets are disjoint. Normalize the field by $\sqrt{2.4}$ and write it as $C+e^{i\theta}O$, with orthogonal parts of squared norms $2/3,1/3$. Unitary linear propagation preserves this fact. For any spatial window $P$ the modulus of the cross term $\langle C_t,P O_t\rangle$ is at most $\|C\|\|O\|/2$ by inserting $(2P-1)/2$. The reading difference for two phases is at most $(2\sqrt2/3)|\sin((\theta-\phi)/2)|$. Midpoint representatives of 149 equal sectors cover even the full circle to one percentage point for all time. On $I$ alone ten equal bins suffice, since each phase differs from its representative by at most $\pi/160$. These are upper bounds. The information cost of a simulator, the hardware and bandwidth of the array and microscopic preparation precision are separate quantities.

## 2. Passing from one preparation to its late detector trace

The compact smooth data have the weighted regularity required in the theorem. The [root count](certificate.md) supplies $G_2$ with distinct velocities. For each fixed phase the theorem gives a reflectionless two-soliton field with these poles and nonzero adjusted norming constants. The componentwise field error is $O_\theta(t^{-1/2})$ uniformly in any fixed closed interior cone, for example $-0.2\le x/t\le0.2$. All apertures used below lie inside this enlarged cone eventually. For the charge on any fixed-length aperture use

$$
\left|\|\Psi\|_{L^2(D)}^2-\|S\|_{L^2(D)}^2\right|
\le\|\Psi-S\|_{L^2(D)}(2\sqrt{2.4}+\|\Psi-S\|_{L^2(D)}).
$$

Here $\Psi$ is the actual field, $S$ the reflectionless field and $D$ the interval. This uses conserved total charge and avoids any global integration of a cone estimate.

**A finite-dimensional reduction.** Use the first formulation in [Saalmann, (2.11), (2.17), (2.22)–(2.24)](https://arxiv.org/pdf/1807.00623#page=7). Denote the two upper half-plane poles by $w_j=\lambda_j^{-2}=e^{-h_j+ia_j}$ and the spectral variable by $\zeta$. For a fixed preparation let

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
\frac{1+wr}{(1+|q|)^2},\qquad r=\frac{|q|^2}{4(\operatorname{Im}w)^2}.
$$

Its modulus is at least $\frac12\min(1,\operatorname{Re}w/[4(\operatorname{Im}w)^2])>0$ because $a<0.30$. The adjugate formula now bounds the inverse independently of $|q_R|$. Restoring $q_L$ changes the bounded system and its right side by $O_\theta(|q_L|)$. For late times the inverse perturbation series converges uniformly in $x\ge-12$. The coefficients, hence $M_{11}(0)$, differ from the one-pole answer by $O_\theta(e^{-ct})$ there for some $c>0$. This proof only inverts a four-by-four scalar system.

Solving the one-pole equations gives

$$
M_{11}^{R}(0)=\frac{1+\bar w r}{1+w r},\qquad
|w|r=e^{-2\kappa(x-bt-s)},\qquad
s=\frac{1}{2\kappa}\log\frac{|w||c_R|^2}{4(\operatorname{Im}w)^2}.
$$

Equation (2.24) identifies the first quantity with the exponential of **minus** half the imaginary unit times the charge to the right of $x$. To fix the $4\pi$ ambiguity, take the ratio of the two tail phasors. It lies uniformly near one on the connected half-line and tends to one as $x\to+\infty$, where both tails vanish. Its small continuous argument therefore yields the actual tail difference. Equivalently, continuously increase the aperture from zero width to 24 within the enlarged cone.

**Cross-check using the colleague's convention.** In [the second formulation, (2.26)–(2.28)](https://arxiv.org/pdf/1807.00623#page=8) the lower pole is $z=1/w=\lambda^2$ and the exponent has the opposite spatial sign. The same row system holds with $z,\hat q$. The reconstruction has the opposite sign. From (2.18), $c_R=-\hat c_R/\lambda_R^4$, so $|w||c_R|^2/(\operatorname{Im}w)^2=|z||\hat c_R|^2/(\operatorname{Im}z)^2$. Thus the shifts agree and the phasors are conjugate. This verifies the key denominator in the proposed small-jump reduction with a separate elementary argument.

Let $\gamma=\cosh h$, $b>0$ be the rightward speed and $f_a(u)=\arctan[\tan(a/2)\tanh(u\sin a)]$. The argument of $1+e^{ia}e^{-2\kappa y}$ is $a/2-f_a(\gamma y)$. Subtracting the two endpoint tails therefore gives

$$
W_\theta(d)=\frac4{2.4}\{f_a(\gamma(d+12))-f_a(\gamma(d-12))\},
$$

$$
Y_\theta(t,X)=W_\theta(X-b(\theta)t-s_\theta)
+O_\theta(t^{-1/2})+O_\theta(e^{-ct}) .
$$

The remainder is uniform in the allowed window centres for each phase. We also obtain it for $X=0$. The full right pulse carries $4a$, but the original denominator is **2.4**. The late shift is fixed for each phase. Its continuity will never be required.

## 3. Visibility, continuity and a common start on a smaller interval

When $|d|\le6$, the window contains the inner six spatial units on either side. The fraction is at least

$$
(8/2.4)\arctan[\tan(0.095)\tanh(6\sin 0.19)]>0.2574 .
$$

At $|d|\ge42$ the window is beyond distance 30. Bounding the hyperbolic tangent tail gives at most $(16/2.4)\tan(0.15)e^{-60\sin 0.19}<0.000013$. The [portable replay](replay.json) checks both inequalities by rational Taylor bounds. They suffice even with two errors of $\eta=0.005$. On the enclosed parameter ranges $W_\theta$ varies continuously in sup norm. It has uniformly bounded $\partial_d W_\theta$ and $d\,\partial_dW_\theta$ by the explicit exponential tails.

The finite-time fields vary continuously with the phase. For example along each characteristic the cubic term only rotates that component. Growth of its modulus is bounded by the other modulus, giving an exponential sup bound on each finite time interval. On the resulting bounded ball the local terms are Lipschitz, so the characteristic integral equations and Grönwall give uniform continuous dependence for bounded times. Fixed-width integrals inherit this property.

Allow all $0\le X\le0.11t$ for this step, including the origin. For each positive integer $n$ and rational $p$ let

$$
F_{n,p}=\{\theta\in I:\ |Y_\theta(t,X)-W_\theta(X-b(\theta)t-p)|\le\eta
\text{ for every such }X,\ t\ge n\}.
$$

These sets are closed by continuity at each fixed query. They cover $I$ by individual convergence and uniform approximation of a single finite shift by a rational. In every open subinterval, apply Baire category to a nondegenerate closed interval inside it. One of the closed sets contains an interval. Hence the union of their relative interiors is open and dense in $I$. This gives neither a full-measure statement nor a known onset time. Choose a compact neighbourhood $J$ in one such interior. The speed image $b(J)$ is an interval of positive length by analyticity and the separated endpoint boxes.

## 4. Three receivers on the same compact family

**Array.** At $t=(T-12)/1.11$, choose speeds spaced by $48/t$ in $b(J)$. The installed site nearest the slower trial centre $bt+p$ is within six units of it and at least 42 from the faster centre. The selection only witnesses a difference between two pre-existing record vectors. The strict uniform speed margin keeps this site inside the cone at late times. Near minus far minus $2\eta$ exceeds $2\epsilon$. This packs $\Omega(T)$ labels, even at one snapshot. On a fixed geometric schedule use the last admissible time, still of order $T$.

For the upper bound cover early histories by finitely many sets of diameter $\le2\epsilon$ by finite-time continuity and compactness. Also partition by profile shape in sup norm at diameter $\epsilon-\eta$, using finitely many sets. Intersect with speed bins of width $(\epsilon-\eta)/(LT)$ where $L>0$ bounds $|\partial_dW|$. Late differences are at most $2(\epsilon-\eta)+2\eta$. The number of labels is $O(T)$. Thus $B^*=\log_2T+O(1)$.

**Centre.** Since $b$ is bounded below by a positive constant and $p$ is fixed, the trial profiles eventually vanish uniformly at the origin to any chosen accuracy. A finite cover of the earlier histories then suffices for all time. The nondecreasing integer label count eventually stabilizes.

**One moving window.** Choose any $b_0$ in the interior of $b(J)$ and prescribe $X(t)=b_0t+p$ once. After a fixed start it is in the cone. Earlier queries are again covered by finite-time continuity. Let $r=b-b_0$. The late comparison profile is $W_\theta(-rt)$. Partition first by shape. Use one bin for $|r|\le(\epsilon-\eta)/(2LT)$ and, on each side, bins of constant width in $\log|r|$ chosen so that the displacement contribution is at most $\epsilon-\eta$. This uses the bound on $|d\,\partial_d W|$. Thus $O(\log T)$ labels suffice.

For a matching lower bound use observation times $t_j=8^j$ and choose $r_j=6/t_j$ for all sufficiently large $j$ with $(1+b_0)t_j+|p|+12\le T$. At $t_j$ that trial centre is six away and all earlier indexed, faster centres are at least 48 away. There are $\Theta(\log T)$ pairwise incompatible preparations. Hence $B^*=\log_2\log T+O(1)$. A schedule $4^j$ works as well by retaining even indices. The receiver speed and offset here depend on the existence interval. This does not assign that rate to index 14.

## 5. A lower coefficient on the entire phase interval

The following refinement needs no location for $J$. Write $V=b(I)$ and let $|V|$ denote length. Enumerate the compact sets $E_i=b(F_{n_i,p_i})$. They cover $V$. At a common late time $t$ the normalized trial centres from the first $m$ sets fill

$$
U_m(t)=\bigcup_{i=1}^m(E_i+p_i/t).
$$

For fixed $m$ its length tends to $|\bigcup_{i\le m}E_i|$. Indeed translation is continuous in $L^1$ for each bounded measurable indicator, and the difference of the union indicators is bounded by the sum of those differences. Equivalently approximate the finitely many compact sets in measure by finite unions of intervals.

A lattice of spacing $48/t$ with a suitably chosen origin hits $U_m(t)$ in at least $t|U_m(t)|/48$ points, by averaging the origin over one period. This auxiliary lattice selects **preparations**, while the physical array keeps its original spacing 12 and origin. Choose a realizing phase for each point. With $m$ fixed, two selected points might be witnessed by the same phase through different offsets. This is impossible at spacing $48/t$, since the near/far test would give contradictory readings at a single site for that phase. Every pair passes the same separation test as in Section 4. For fixed $m$ all onsets and offsets involved are finite and the cone margin is uniform.

Take the lower limit in $T$ first, then increase $m$. Countable continuity of length from below yields

$$
\liminf_{T\to\infty}\frac{N^*_{\mathrm{array}}(I,T)}{T}
\ \ge\ \frac{|V|}{48(1.11)}
\ \ge\ \frac{\tanh(0.076)-\tanh(0.073)}{48(1.11)}>0 .
$$

This coefficient is for access to all permitted times. A fixed geometric schedule has the corresponding loss by its maximum time ratio. The same lower bound applies when more sites or more preparations are added. This argument supplies no onset, and no global upper estimate.

## 6. The prescribed phase-14 receiver

Let $\theta_*=14\pi/16$ and prescribe $X(t)=b(\theta_*)t+d$ with **exact** speed. If $m=W_{\theta_*}(d-s_{\theta_*})>2\epsilon$, the matched reading tends to $m$. Every preparation with a different speed gives a limiting reading of zero. Choose $\delta>0$ with $m-3\delta>2\epsilon$.

Given finitely many already selected unmatched phases, take a late observation time when all their readings are below $\delta$ and the matched reading exceeds $m-\delta$. By continuity at this finite time, choose another unmatched phase within $\delta$ in reading of the matched one. Arbitrarily close unmatched phases exist by analyticity and nonconstancy. This adds one incompatible preparation while preserving all previous pair witnesses. Each finite stage has a finite reporting deadline. By monotonicity $B^*(T)\to\infty$. Any unbounded schedule suffices. No rate follows.

Choosing $d=s_{\theta_*}$ guarantees visibility existentially. Even an integer offset within six of that shift works. Neither statement verifies the zero-offset instrument in the numerical protocol. The exact matched speed also differs conceptually from a rounded forecast. A fixed speed error eventually moves the target out of a bounded window. A dense open set of good phases cannot by itself decide a specified phase.

## 7. A moving receiver need not see the exactly matched pulse

**Speed statement.** For Lebesgue-almost every $v\in V$ and every fixed finite offset $d$, the single prescribed receiver $X(t)=vt+d$ on the entire phase interval requires $\Omega(\log T)$ labels, even if it reads only at $t_j=16^j$. The good speeds include a relatively open dense subset. The exceptional set can be chosen independently of $d$. No visibility assumption on the exactly matched pulse is needed.

**Proof.** By the Lebesgue density theorem almost every point of each compact speed image $E_i$ in Section 5 is a density-one point of that set. Countably many null sets are still null and the images cover $V$. Fix one such $v\in E_i$ and its trial shift $p_i$. Independently, the interiors of the $E_i$ have dense union in $V$ by Baire applied on every subinterval of $V$. Interior points away from the endpoints of $V$ are density-one points.

For any $d$ put $D=d-p_i$, choose $\sigma=1$ for $D\ge0$ and $-1$ otherwise, and write $A=|D|$. For each sufficiently large $j$, the interval

$$
v+\sigma[(A+3)/t_j,(A+6)/t_j]
$$

meets $E_i$. Indeed it has length $3/t_j$, and the complement of $E_i$ inside the centred interval of radius $(A+6)/t_j$ has length $o(1/t_j)$ for this fixed $A$. Select a speed there and a realizing preparation in the corresponding $F_{n_i,p_i}$. Its trial centre at time $t_j$ is three to six units from the receiver. An earlier choice at index $k<j$ is now at distance at least

$$
(t_j/t_k)(A+3)-A\ \ge\ 15A+48 .
$$

Thus the new preparation is incompatible with all preceding ones at this one scheduled query. The window is eventually in the cone and the report arrives by $(1+v)t_j+|d|+12$. The packing has $\log_{16}T-O_{v,d}(1)$ members. In particular $B^*\ge\log_2\log T-O_{v,d}(1)$. This uses the receiver's actual speed. It need not be the speed of a particular nominated initial phase.

**An upper bound after an arbitrarily small exclusion.** For any $\delta>0$ take $K$ to be the union of the first $m$ closed good sets, with $m$ large enough that both $|I\setminus K|<\delta$ and $|V\setminus b(K)|<\delta$. This follows by continuity from below in the two finite intervals. Choose $\delta$ smaller than both interval lengths. The same compact $K$ works for all three instruments. Each constituent has a common onset and trial shift, so finite addition gives the array and central upper bounds from Section 4. The array lower bound follows from Section 5 with positive speed measure. For the moving upper bound on one constituent, write $y=d-p_i-(b-v)t$. The derivative for a fixed shape in log relative speed is bounded by

$$
|(b-v)t\,W_\theta'(y)|\le \sup_z|zW_\theta'(z)|+|d-p_i|L .
$$

The two-sided log bins and small innermost bin therefore work for every fixed offset. The density argument on the finite collection gives the reverse bound for almost every $v\in b(K)$, for every fixed $d$. Thus on the **same arbitrarily large compact subfamily** the central, moving and array costs are eventually constant, $\log_2\log T+O(1)$ and $\log_2 T+O(1)$ respectively, with the stated speed qualification. No uniformity as $\delta\downarrow0$ has been proved.

The speed statement cannot settle a specified real number by itself. A sufficient local certificate at the exact phase-14 speed would be membership in the interior of a single $E_i$, or density one there. Either would give the scheduled lower bound even for zero offset. Section 6 gives a different route to divergence if the matched pulse is visible.

*These are mathematical field predictions at fixed accuracy. The packet family, equation, protocol and reporting rule are assumptions. No comparison to experimental data or claim about the processing capacity of nature is involved.*
