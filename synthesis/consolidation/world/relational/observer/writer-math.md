# Why one launch window controls the prediction cost

**Relative Infinity™ · [Experiment](writer.md) · [Window forecast](writer-window-protocol.md) · [Numerical evidence](writer-runs.md)**

## 1. From physical state to overlap

Use the [registered contact flows](../../../../../simulator/observer_register.py) and the [stationary reference](isolation.md). All frequencies match. In the common rotating frame each writer's population difference $w$ is conserved. The real memory has zero imaginary coherence, also conserved during writing. The reciprocal force and writer phase change vanish. Along each full isolated unit-speed crossing the spatial profile integrates to one. Thus $\theta=n\pi w/9$ with no label needed by the dynamics. The blank exports the old real pair. Its contact with the stationary reference has

$$
m=\frac{\pi}{4}\cos(\theta-4^\circ),\qquad D=\frac{2K(m)}{\pi}-1 ,
$$

where $K$ uses the elliptic parameter. The integral for $D$ increases strictly with $m$. Nonpositive $D$ gives zero collector action. The integer [upper endpoint](observer-writer-window.json) gives $2D\le0.833280987517810306<0.84$ at maximum alignment. This keeps positive overlaps within the compact contact edges.

Put $L=2D>0$, $p(u)=\tfrac{3\pi}{2}\sin^2(\pi u/2)$ and $q(u)=p(L-u)$. With unit incident amplitude and empty auxiliary and collector, let $v=(S,H,C)^T$ solve

$$
v'=(pX+qY)v,\quad v(0)=e_1,\qquad
Xv=(-H,S,0)^T,\quad Yv=(0,-C,H)^T .
$$

Write $a(L)=C(L)$. The real source has action two, so $N_C=2a^2$. The barrier height $2N_C/3$ must exceed relative kinetic energy $1/36$ for the equal masses to exchange velocities. The launch criterion is $N_C>1/24$.

## 2. A positive derivative without assuming the source stays positive

Let $U(t,s)$ denote propagation at fixed $L$ and $P$ exchange source and collector. With $A=pX+qY$ we have $PA(L-u)P=-A(u)$. Consequently $U(L,u)^Te_3=P v(L-u)$ by the endpoint equation. Vary $L$ at fixed $u$. The endpoint term vanishes since $q(L)=0$, and $\partial_L q=-\partial_u q$. Integrate by parts in the variation of constants formula. The two boundary terms vanish by $q(L)=0$ and $Ye_1=0$. Differentiating $U(L,u)Yv(u)$ inserts $p(YX-XY)$, with $(YX-XY)v=(-C,0,S)^T$. Hence

$$
a'(L)=\int_0^L p(u)q(u)
\big[S(u)S(L-u)-C(u)C(L-u)\big]\,du .
$$

A pointwise sign assertion about the bracket is unnecessary. Write $P_0(u)=\int_0^u p(t)\,dt$. The last two components undergo a driven rotation, so $\sqrt{H^2+C^2}\le P_0$ by norm preservation. Integrating $S'=-pH$ gives $0\le 1-S\le P_0^2/2$. For $v_*=L-u$, use $(1-S(u))(1-S(v_*))\ge0$. The bracket is at least

$$
1-\frac12(P_0(u)+P_0(v_*))^2 .
$$

Set $B=3\pi^3/8$. The first two bounds of the cosine series give
$Bu^2(1-\pi^2u^2/12)\le p(u)\le Bu^2$ and $P_0(u)\le Bu^3/3$. Bound the positive $pq$ from below and the subtracted term using the upper bound. Under density $30x^2(1-x)^2$ on the unit interval the averages of $x^2+(1-x)^2$ and $(x^3+(1-x)^3)^2$ are $4/7$ and $1/7$. Scaling $u=Lx$ gives

$$
a'(L)\ge \frac{B^2 L^5}{30}
\left(1-\frac{\pi^2L^2}{21}-\frac{B^2L^6}{126}\right)>0 .
$$

Even replacing $\pi^2,B,L$ in the parenthesis by $10,12,0.84$ leaves a positive rational lower bound. Since $a(0)=0$, the squared response increases too. This argument uses the particular profile, speed, empty auxiliary and short overlap. The earlier imperfect-reader theorem did not assume monotonicity.

There is exactly one launch arc. If $\beta$ is its half-width, the measured bit is

$$
Y(n)=1\quad\Longleftrightarrow\quad
\operatorname{dist}_{360^\circ}(20^\circ n w,4^\circ)<\beta,
\qquad 10.41070^\circ<\beta<10.41078^\circ .
$$

The [calculation](writer_window.py) uses a floating root only to select endpoints. Integer propagation places the lower endpoint above $1/24$ and the upper one below it. The 2,048 and 8,192 cell enclosures left both signs unresolved. At 32,768 cells the inner action was at least 0.0416667442 and the outer at most 0.0416665873. Derivative estimates at 83 lengths agreed with centered differences within $1.91\times10^{-10}$. The integral inequality establishes the continuum claim.

## 3. Rational increments

If $w/18=p/q$ in lowest terms, the orientation returns after $q$ writes. Retaining the residue suffices. For any smaller candidate period $k>0$, the multiples of $k$ reach a subgroup of order $q/\gcd(q,k)\ge2$. It contains an angle in $[120^\circ,240^\circ]$. At that angle $m<0$, whereas zero launches. Therefore $k$ cannot be a period. Any two equal predictive states among the first $q$ prefixes would give an eventual period less than $q$. Periodicity from the start propagates that equality back to every residue. Thus $q$ is minimal. The zero increment gives $q=1$.

For a concrete distinguishing continuation let $d=j-i$ be a difference of residues. Find a pivot $r$ with $Y(r)\ne Y(r+d)$. Append $(r-i)\bmod q$ writes and request a read. The [stored pivots](observer-writer.json) cover every difference. The dyadic cases can also be proved directly with the proposed $q/2$ and $q/3$ checks, since 2 and 3 are then the only prime divisors.

## 4. A quantitative bound at an irrational increment

Measure angles in turns and set $\alpha=1/(18\sqrt2)$. The [density of irrational rotations](https://arxiv.org/abs/1808.09911) rules out an eventual period $p$, since every subsequence of step $p>0$ enters the interiors of both answer regions. The following direct estimate also bounds the finite-horizon cost.

For every integer $p\ge1$ let $r$ be the nearest integer to $p\alpha$ and $\delta=\|p\alpha\|_{\mathbb R/\mathbb Z}$. Then $\delta>1/(80p)$. If $r=0$ this follows from $\alpha>1/80$. Otherwise $p\alpha\ge1/2$, and

$$
\delta=\frac{|p^2-648r^2|}{648(p\alpha+r)}
\ge\frac{1}{648\cdot3p\alpha}>\frac{1}{80p}.
$$

The integer numerator is nonzero and $r\le2p\alpha$. For a positive integer $Q$, pigeonhole the first $Q+1$ multiples of $\alpha$ in $Q$ bins. We get a rational $a/q$ with $q\le Q$ and $|q\alpha-a|\le1/Q$. Reduce it to $a'/q'$. Still $\|q'\alpha\|\le1/Q$, so $q'>Q/80$. The first $q'$ multiples lie within $1/Q$ of their corresponding points on the uniform grid of denominator $q'$. Every translated block of $Q$ consecutive iterates therefore has largest circular gap at most $82/Q$.

The open launch arc has length $\ell=2\beta/360^\circ$ between $1/45$ and $1/2$. Translating it by $p\alpha$ creates a disagreement interval of length $\min(\ell,\delta)>1/(80p)$, ignoring endpoints. A block of $Q=6561p$ iterates must enter this interval since $82/Q<1/(80p)$.

If a machine has $m$ states, two of its first $m+1$ states coincide at $i<j\le m$, with $p=j-i$. Compare stops at $i+t$ and $j+t$ for $0\le t<Q$. At least one pair requires opposite answers. Both stops are allowed whenever $H\ge6562m$. Storing the count gives the converse upper bound, hence

$$
H/6562<M(H)\le H+1 .
$$

The constants are deliberately loose. This proves $\Theta(H)$ states for this ideal writer and $\log_2 H+O(1)$ bits. The argument does not assign that rate to arbitrary irrational increments. The [state-count calculation](../../../../../simulator/predictive-states.md) gives exact minima at the listed finite horizons.

## 5. Calibration as a separate input

For fixed unknown $w\in[0.99,1.01]$, answers through $H$ can change only at the gain cuts

$$
w=\frac{360k+4\pm\beta}{20n},\qquad 1\le n\le H ,
$$

with angles in degrees. The [rational sweep](observer-writer-window.json) checks that the cut brackets are disjoint, avoid the domain endpoints and carry the indicated crossing directions. For $n\le108$, $0\le k\le\lfloor n/16\rfloor+1$ more than covers the positive gain domain. Each cut changes one bit. A tie takes the adjacent non-launch value. Count **distinct strings**, since intervals need not in general have distinct outputs. At $H=108$ the 14 cuts give 15 different strings. A single initial message shared by two different strings fails at their first differing stop. A string index suffices. The exact partition assumes an ideal encoder. Any bounded observation error admitting a common reading across a boundary precludes a uniform exact guarantee there.

A different gain on every write changes the explanation. At any one stop all angles in the same interval remain attainable, so the first ambiguous stop at 36 is unchanged. The fixed-gain string count no longer applies. For example, the first writer can be accurate in two histories with different late decisions.

## 6. Outward arithmetic for the terminal signs

The [bounds implementation](writer_bounds.py) uses integer units $10^{-18}$. Enclose $\sqrt2$ by integer square root, fold angles around 0 and 180 degrees, enclose cosines with alternating sums and $\pi$ by the [Machin bounds](alignment.py). Monotone flight uses the [elliptic series and tail](isolation_bounds.py). For $D\le0$ action is zero. For small positive $D$ the [rotation commutator estimate](finite-reader.md) gives $|a|\le49D^6$.

For a displacement box choose its midpoint on the integer grid. Use the same fractional coordinate for both overlaps. Each channel's nonnegative scaled rate grows with $D$ for $0\le2D\le1$. Its integral is $P_0(2D)$ with derivative bounded by 10. Variation of constants with orthogonal propagators bounds the change in received amplitude by 20 times the maximum displacement change.

At that midpoint partition the overlap into $N$ cells of width $h$. Integrate each rate using the [outward sine primitive](isolation_margin.py). For a cell let $B_0=\int A$. Advance with $I+B_0+B_0^2/2$. For exact rate integrals the operator error of replacing the second ordered term by $B_0^2/2$ is at most $80h^3/12$. Indeed $\|[X,Y]\|=1$, the rates are below 5, their derivatives below 8, and the commutator integrand is bounded by $80|t-s|$ with prefactor $1/2$ on the time triangle. The third-order remainder is at most $8^3h^3/6$ by the iterated integral with the exact propagator of norm one. The code checks the incoming computed norm is at most two. This allows $200h^3$ per cell. For $N\ge16$, $\|B_0\|\le8h\le1/2$ also holds for the lower rate integrals. The polynomial perturbation on the incoming vector is bounded by four times the sum of the two rate-integral widths. Add three integer ticks for final coordinate rounding. Telescope against the exact rotations, which do not enlarge prior errors. Take the absolute amplitude interval, square, multiply by two and compare integers to $1/24$.

For unknown gain, disjoint decisions at the two attainable extrema certify ambiguity. Otherwise subdivide the whole displacement interval until every piece agrees, or report unresolved. This first check requires no monotonicity of the collector action. The later one-window proof reproduces all sampled signs and the same ambiguous counts. Outward arithmetic covers the reduced equations under the model assumptions. It does not bound rounding in the full floating point world integrations.
