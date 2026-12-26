# The cost of resolving a moving pulse

*Hidden Phase · Research addendum for review · 22 December 2026*

**The reviewer’s factor of 70.59 works.** Comparing both sides of the same edge improves the factor to **71.64**. There is also a way to count the labels without choosing an arbitrary common separation. Each speed contributes according to its own detector resolution and the time left after its signal travels back.

[Illustrated addendum](../hidden-phase/Hidden-Phase-Addendum.pdf) · [Question for the reviewer](question.md) · [Original paper](../hidden-phase/paper.md) · [Proof of speed ordering](speed.md) · [Proposed uniform limit](uniform.md)

## 1. Three claims with different assumptions

The initial state is the compact three-packet family in [Sections 4–5](../hidden-phase/paper.md). The common outer phase ranges over $I=[13\pi/16,15\pi/16]$. In the massive Thirring evolution the right-moving pulse has speed $b=b(\theta)$ with image $V$. Time and speed refer to the laboratory frame with characteristic speed one. Window readings are fractions of the original total charge 2.4.

One preparation label must predict **every** preinstalled reading with error at most $\epsilon=0.01$. The full record contains the radius-12 windows centred at $X=12k$ for every real time $t\ge0$ satisfying

$$
0.04t\le X\le0.11t,\qquad t+|X|+12\le T .
$$

Write $N^{\ast}(I,T)$ for the minimum label count. Two preparations are incompatible if their records differ by more than $2\epsilon$ somewhere. Pairwise compatibility suffices for a whole label, by using the midpoint of each coordinate range.

**First, an elementary bound.** Under the individual scattering assumptions in the paper, the lower limit of $N^{\ast}(I,T)/T$ is at least $|V|/(0.67\cdot1.11)$. This uses the original spectral box. The two orientations and the timing proof are given below.

**Second, a sharper lower bound.** With the [speed certificate](speed.md) the branch is one-to-one. The individual asymptotics imply

$$
\liminf_{T\to\infty}\frac{N^{\ast}(I,T)}{T}\ \ge\
\mathcal C,\qquad
\mathcal C=\int_V\frac{db}{(1+b)D_\epsilon(W_b)} .
$$

The same integral restricted to a compact set of speeds gives the exact limit there for suitable sets losing arbitrarily little speed length. Section 5 explains the quantifiers.

**Third, the proposed full equality.** If the [uniform aperture proof](uniform.md) survives review, the same formula holds with a limit and equality for the entire interval. This last assertion is submitted for specialist scrutiny. The first two do not require that proof.

The [rational enclosure](speed.md) is $0.038776385\le\mathcal C\le0.039235489$ in labels per unit deadline. It bounds a mathematical integral. It supplies no forecast for the error at a particular finite deadline. The fixed-length cost is $\lceil\log_2N^{\ast}\rceil$. Improving a label coefficient leaves the logarithmic order in bits unchanged wherever the matching upper bound holds.

## 2. Let the larger reading choose the edge

Use the single-pulse aperture profile, with $a$ the spectral angle and $h$ the rapidity,

$$
W(x)=\tfrac53[f(x+12)-f(x-12)],\quad
f(y)=\arctan(c\tanh(\kappa y)),\quad
c=\tan(a/2),\quad \kappa=\cosh(h)\sin a.
$$

It is even and strictly decreasing on $x>0$ because $f'$ is positive, even and strictly decreasing on the positive half-line. Suppose the two trial centres are at least $D$ apart and choose a reference distance $r\ge0$. Label the profiles so $W_1(r)\ge W_2(r)$. Put the first centre at signed distance $+r$ if it is on the left, or $-r$ if on the right, with the other centre farther outside. The contrast is at least $W_2(r)-W_2(r+D)$. This avoids subtracting unrelated extrema of two shapes.

**Why either sign is available.** Repeat the [closed cover of Section 7](../hidden-phase/paper.md#7-from-the-tail-integral-to-a-common-start) for the chosen error $\eta$. Keep its first $m$ sets with compact speed images $E_i$, rational offsets $p_i$, bounded by $P$ in absolute value, and finite onset times. At $t=(T-12)/1.11$ take trial centres divided by $t$ in

$$
U_m(t)=\bigcup_{i\le m}(E_i+p_i/t).
$$

For fixed $\delta>0$ a lattice of spacing $(D+\delta)/t$ with a suitable origin hits this union at least $t|U_m(t)|/(D+\delta)$ times by averaging. Select one witness per hit. For any pair order the trial positions at time $t$. If the chosen track is $us+p$ and the desired signed distance is $r_0=\pm r$, use

$$
X=12\left\lfloor(ut+p-r_0)/12\right\rfloor,\quad
\tau=(ut+p-r_0-X)/u,\quad s=t-\tau .
$$

Here $0\le\tau<300$. The original gap $G$ becomes $G(1-\tau/t)+(p_{\mathrm{right}}-p_{\mathrm{left}})\tau/t$. It stays at least $(D+\delta)(1-300/t)-600P/t\ge D$ for sufficiently large $t$. The speed margin puts the site inside the cone. The deadline follows from $s+X+12\le1.11t+12$. Thus both readings occur together at a permitted site and time. Different pairs can use different entries of the same record.

Whenever contrast minus $2\eta$ exceeds 0.02 the witnesses must all have different labels, even if a phase could occur in several cover sets. For fixed $m$, translation continuity in $L^1$ gives $|U_m(t)|\to|\bigcup_{i\le m}E_i|$. Take the lower limit in $T$, then $m\to\infty$ and $\delta\downarrow0$. This gives $|V|/(1.11D)$.

## 3. Two certified separations and a sharper question

Use $c_-=\tan(0.095)$, $c_+=\tan(0.15)$, $K=\sin(0.19)$ and $g(x)=\arctan(c_-\tanh(Kx))$. At $r=12$ the drop is at least

$$
\tfrac53[g(D)-2c_+e^{-48K}] .
$$

The second term pays for the entire tail of $f$ beyond 24. A tighter comparison takes $r=12-D/2$. The positive contribution is now $2f(D/2)$. The opposing edge costs only an increment over $[24-D/2,24+D/2]$. Since $f'(x)\le4c\kappa e^{-2\kappa x}$ there and $k e^{-(48-D)k}$ decreases for $k\ge K$, the drop is at least

$$
\tfrac53[2g(D/2)-4c_+DK e^{-(48-D)K}] .
$$

| Comparison | D | Error per preparation | Drop before errors | After both errors |
|---|---:|---:|---:|---:|
| Reviewer’s edge | 0.68 | 0.0001 | ≥ 0.020224563371 | ≥ 0.020024563371 |
| Centred displacement | 0.67 | 0.000001 | ≥ 0.020051529986 | ≥ 0.020049529986 |

[The rational check](edges.py) uses a lower sine bound for $K$ in both expressions and rounds final lower bounds down. The proof uses all times. The [original snapshot argument](https://github.com/s0m3body-github/relative-infinity-project/blob/e468f0138bc2bef11bba999172c09d7e37258ce7/foundations/hidden_phase/review/history.md) keeps separation 48. The improvement factors compare $48/D$ with the same conservative reporting factor 1.11.

**The detector’s intrinsic resolution.** For a profile $W_b$ at speed $b$ define

$$
H_b(d)=\sup_{x\in\mathbb R}|W_b(x)-W_b(x+d)|
=\max_{x\ge0}[W_b(x)-W_b(x+d)],\qquad d\ge0 .
$$

Indeed the two absolute distances differ by at most $d$. For $d>0$ the maximum is attained since both tails vanish. A maximizing position at any finite positive $d$ proves strict increase at every larger displacement. The modulus increases continuously from zero to the limiting peak $W_b(0)>0.02$. Uniform continuity of the profiles in supremum norm gives joint continuity. Thus the infimum in the reviewer’s strict-inequality definition is the unique root $D_b$ of $H_b(D_b)=2\epsilon$. At equality the two records can still be compatible. The root varies continuously and stays strictly positive on the compact speed interval.

## 4. Why the integral counts optimal labels

Let $K_0\subseteq V$ be compact. Suppose its phase selector, shapes and shifts are continuous, early records depend continuously on speed uniformly on bounded time intervals, and the translated approximation error tends uniformly to zero on $K_0$. Write $\rho_T(b,b')$ for the supremum distance of two full records.

**The local distance.** Take any $b_n\le b'_n$ in $K_0$, $b_n\to b$, $T_n\to\infty$, and $T_n(b'_n-b_n)\to l<\infty$. Then

$$
\rho_{T_n}(b_n,b'_n)\ \longrightarrow\ H_b(l/(1+b)).
$$

For the upper bound follow nearly maximizing queries along subsequences. Bounded times give zero in the limit. At diverging times both readings vanish unless some centre stays within bounded distance of a pulse on a subsequence. In that case $X=b_n t+O(1)$ since the two shifts are bounded and the relative displacement stays bounded. Reporting forces $t/T_n\le 1/(1+b)+o(1)$. The profile and shift differences vanish by continuity. Monotonicity of $H_b$ gives the bound.

For the converse choose a maximizing $x\ge0$ for the limiting displacement and take the slower centre. Start at $t_{\ast}=(T_n-12-C_{\ast})/(1+b_n)$ with $C_{\ast}>\sup|s|+x$. Apply the floor formula of Section 2 with $p=s(b_n)$ and $r_0=x$. This loses less than 300 units. The site lies in the cone eventually and $t+X+12\le T_n$. The second signed distance tends to $x+l/(1+b)$. This yields the limit. If instead $T_n(b'_n-b_n)\to\infty$, the same argument with $x=0$ gives lower limit at least $W_b(0)>2\epsilon$, even if the speeds do not converge to each other.

**Counting.** Extend $D_b$ continuously and positively through the gaps of $K_0$ by linear interpolation. Change coordinates using $z'(b)=1/[(1+b)D_b]$. For any $0<\delta<1$ and all sufficiently large $T$, pairs at $z$-distance at most $(1-\delta)/T$ are compatible. All pairs at distance at least $(1+\delta)/T$ are incompatible. Otherwise compactness gives a contradicting sequence by the preceding limits and the mean value theorem.

Each label therefore fits in an interval of length at most $(1+\delta)/T$, even for nonmeasurable classes. Conversely keep only bins of width $(1-\delta)/T$ meeting $z(K_0)$. Their union lies in a shrinking neighbourhood of that compact set, whose length tends to $|z(K_0)|$. The diameter lemma gives valid decoders. Letting $\delta$ decrease to zero proves

$$
\lim_{T\to\infty}N^{\ast}(K_0,T)/T=|z(K_0)|=\int_{K_0}\frac{db}{(1+b)D_b}.
$$

## 5. How much follows from individual convergence?

The [speed argument](speed.md) makes $\theta\mapsto b$ a homeomorphism onto $V$. We can select $K_0$ with arbitrarily small loss of **speed length**, even before resolving uniformity over the entire interval. The set may have gaps and its onset time is unknown.

Fix a total loss $\sigma>0$ and choose $\eta_j\downarrow0$. For each $j$ use the countable closed cover from Section 2 with error $\eta_j$. Use the actual field approximation on **all real window centres** in the cone to define this cover, as allowed by the individual scattering argument. Only the installed lattice sites are scored in the information problem. Choose finitely many of the compact speed images losing less than $\sigma/2^{j+1}$ in length. Disjointify them in order and take compact subsets of the pieces by inner regularity, losing less than another $\sigma/2^{j+1}$. Start at $j=1$.

Intersect the resulting finite compact unions over all $j$. Their intersection $K_0$ loses at most $\sigma$. At each $j$ the assigned rational shift $p_j$ is continuous on $K_0$ because the finitely many compact pieces are disjoint. There is a common onset for that level.

For any selected speed $b$ the true individual shift $s_b$ is finite. Compare the true and approximate profiles along $X=bt+y$ as $t\to\infty$ for every real $y$. These positions eventually lie inside the cone. Consequently

$$
H_b(|s_b-p_j(b)|)\le\eta_j .
$$

For every fixed $d>0$ the minimum of $H_b(d)$ on $V$ is positive. Hence $p_j\to s$ uniformly on $K_0$, proving continuity of $s$ there. After the common onset at level $j$ the true-shift approximation costs at most $2\eta_j$ uniformly. Section 4 now applies.

Restricting the preparation family can only reduce the label count. The integrand is bounded, so letting $\sigma\downarrow0$ proves the full lower bound $\liminf N^{\ast}(I,T)/T\ge\mathcal C$. A small exceptional set could still carry an expensive finite-time transient. This selection argument by itself gives no matching full upper bound.

**What would settle equality?** The [uniform limit proposed for review](uniform.md) gives a continuous shift and a common vanishing aperture error directly on $V$. If valid, Section 4 applies with $K_0=V$. This would give $N^{\ast}(I,T)=\mathcal C T+o(T)$ for this array, and $B^{\ast}(I,T)=\log_2 T+O(1)$. This statement concerns the preparation message under the prescribed observation and reporting model.

## 6. Computing the resolution without a spatial search

For $a,\kappa$ at a fixed speed abbreviate $A=\sin a\sinh(24\kappa)$ and $B=\cos a\cosh(24\kappa)$. The tangent difference formula gives

$$
W(x)=\tfrac53\arctan\frac{A}{\cosh(2\kappa x)+B}.
$$

For $d>0$ let $u=\kappa d$, $z=\cosh(2\kappa x+u)$, $P=B\cosh u$ and $C=A^2+B^2+\sinh^2u$. All relevant angles are in the principal range, so maximizing the drop for $x\ge0$ is equivalent to maximizing

$$
\tan\left(\tfrac35[W(x)-W(x+d)]\right)
=\frac{2A\sinh u\sqrt{z^2-1}}{z^2+2Pz+C}.
$$

The derivative has the sign of $-z^3+(C+2)z+2P$. At $\cosh u$ this is $\cosh u[A^2+(B+1)^2]>0$. There is exactly one positive root since the polynomial first increases and then decreases on the positive half-line. This reduces the maximization to one scalar root, followed by another for $H_b(d)=0.02$.

The [floating-point check](resolution.py) compares that maximum with direct evaluation at the optimizer and on an independent spatial grid. It checks 267 profiles and all four corners of the broad parameter box. At $a=0.19$, $|h|=0.045$ the resolution is about 0.667344. That corner explains why a proposed separation of 0.66 would need more information than the original box alone supplies. It need not occur on the actual branch.

| Nested phase samples | Trapezoidal estimate in the coordinate log(1 + b) |
|---:|---:|
| 33 | 0.039006518536 |
| 65 | 0.039006457909 |
| 129 | 0.039006442747 |
| 257 | 0.039006438956 |

These estimates suggest the size of the integral. The [outward rational calculation](speed.md) instead encloses the parameter over each continuous interval and bounds the resolution by explicit profile inequalities. Its error control is independent of convergence of the trapezoidal rule.

**Credit and scope.** Martin Hajduch founded Relative Infinity and proposed the physical programme. The independent reviewer suggested the adaptive edge, the smaller allowance and the velocity integral. Astra, an AI research assistant, developed the centred comparison, coefficient proof, speed calculation and proposed uniformity argument for review. These are mathematical statements about specified evolution and observations. No physical capacity of nature or laboratory signal has been inferred.
