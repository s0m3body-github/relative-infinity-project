# How much signal must a finite-speed completion leave?

[Objective present](../../../../foundations/present/README.md) · [Counterexample and cluster family](cluster.md) · [Exact verifier](attainment.py) · [Certificates](attainment.json) · [Prior work](literature.md#four-stations)

**2.175919 percentage points** is the smallest possible worst change in a receiver’s event probability for an explicit four-qubit realization with $S=7.3481470988965\ldots$. [Bancal et al., supplement pp. 7–8](https://arxiv.org/pdf/1110.3795#page=7) report 7.3481 as the quantum maximum. Our integer amplitude ratios and measurement bases give rational probabilities at that precision. We certify the minimum for those inputs without assuming that the search found a global quantum maximum.

The general bound is $S\le 7+16\delta$. It holds for every allowed completion of two consistent no-signalling marginals and for every relabelling that preserves the early and late pairs. **The bound can be sharp, but it does not determine the minimum in general.**

| Ideal input | Best Bancal score | Bancal floor | Exact minimum | Minimum if every pair must hide the change |
|---|---:|---:|---:|---:|
| [High score](attainment.py) | 7.348147 | 2.175919 | 2.175919 | 4.351839 |
| [Printed example](bancal.py) | 7.201390 | 1.258687 | 1.258687 | 2.517374 |
| [Pauli counterexample](cluster.md#exact-counterexample-with-a-positive-bancal-violation) | 7.049261 | 0.307882 | 9.174877 | 9.174877 |
| [Linear cluster](cluster.md#the-linear-cluster-and-white-noise) | 6.828427 | 0 | 10.355339 | 10.355339 |

Changes are in percentage points, rounded. These are mathematical comparisons of ideal probabilities. There are no measured counts, estimates of a propagation speed or claims of priority.

**How large can the minimum get?** The [universal argument](ceiling.md) bounds it by $(3\sqrt2-4)/2$, about 12.132%. The linear cluster forces 10.355%. Whether that is the largest possible minimum remains open.

## What must be preserved?

Each station has two free settings and binary outcomes. Write settings $x,y,z,w$ and bits $a,b,c,d$ in station order $A,B,C,D$. Bit zero denotes sign $+1$. The settings are independent of the source. Fix the complete tables $U=ABD$ and $V=ACD$. They obey no-signalling and agree on $M=AD$. After drawing the earlier outcomes $a,d$, the late stations $B,C$ may use arbitrary shared randomness conditional on $x,w,a,d$, independent of $y,z$. Each response sees only its own late setting. Equivalently, for each early context choose nonnegative weights on the 16 tables $(b_0,b_1,c_0,c_1)$, with total mass $M(a,d\mid x,w)$.

For a completion $P$, omit one station and vary its setting, fixing the three others. Compare the two distributions of the three retained bits. Total variation is half the sum of absolute differences over all eight outcomes, equivalently the largest absolute event difference. Write $\Delta_A(y,z,w)$ and $\Delta_D(x,y,z)$ for the two early senders. Omitting $B$ or $C$ gives zero by construction. Let $\delta$ be the maximum over all 32 comparisons and $\delta_*$ its minimum over completions. Write $\beta$ for the maximum variation seen by the pair $BC$ alone when $x$ or $w$ changes. All other pairs are protected by $U,V$.

## The inequality and its relabellings

Each product below denotes a correlator on the kept tables. Parentheses abbreviate sums of correlators measured at separate settings. In the convention of [supplementary equation 4](https://arxiv.org/pdf/1110.3795#page=7),

$$
\begin{aligned}
S={}&-3(A_0+D_0)-B_0-B_1-C_0+A_0D_0\\
&-A_1(B_0+B_1)(1+D_0)+(1+A_0)(B_0-B_1)D_1+A_0(B_0+B_1)D_0\\
&+[A_0-D_0+A_0D_0+2A_1(1+D_0)]C_0-2(1+A_0)C_1D_1 .
\end{aligned}
$$

For the omitted setting write four signed corner differences

$$
\begin{aligned}
a_y &= P(BCD=000\mid 0y00)-P(BCD=000\mid 1y00),\\
d_y &= P(ABC=000\mid 0y10)-P(ABC=000\mid 0y11).
\end{aligned}
$$

Let $I$ be the [probability expression in equation 5](https://arxiv.org/pdf/1110.3795#page=7), implemented in [`witness`](bancal.py). Its first twelve terms are nonnegative. For deterministic indicators $u,i$ of outcome zero at $B$ and $v,j$ at $C$, in setting order, its conditional bracket is $1-u-v+uv+uj+iv-ij\ge0$. This holds on all 16 tables. Averaging at the specified early context preserves the sign. Zero-mass contexts contribute zero. Thus $I(P)\ge0$.

**The identity needs only the kept marginals.** Construct the signed array

$$
Q(a,b,c,d\mid x,y,z,w)=\tfrac12 U(a,b,d\mid x,y,w)+\tfrac12 V(a,c,d\mid x,z,w)-\tfrac14 M(a,d\mid x,w).
$$

It sums to the two requested tables and is no-signalling in every direction. Some entries may be negative. The linear identity $8I(Q)=7-S$ holds on this array. One way to check it is to evaluate all 256 fully deterministic product tables. They span the signed no-signalling space because at each station the constant and two spin coordinates are spanned by the four deterministic assignments, and their products span the correlators.

At fixed $x,y,z,w,a,d$, the $b,c$ block of $P-Q$ has zero row and column sums. It equals a scalar times

$$
\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
$$

Collecting those entries in equation 5 gives $I(P)-I(Q)=a_0+a_1+d_0-d_1$. The [checker](test_bancal.py) tests this linear identity on all 64 single-block directions. The [signed extension test](test_scope.py) includes two marginals without any nonnegative no-signalling joint realization. Only $P$ needs the positivity argument.

Each corner difference $q$ is one entry of such a block at fixed spectator outcome. That block contributes $2|q|$ to the triple variation. Hence

$$
S-7=8(a_0+a_1+d_0-d_1-I(P))
\le 4\sum_{y=0}^1[\Delta_A(y,0,0)+\Delta_D(0,y,1)]\le16\delta .
$$

One can preselect the four events. For each comparison accept equal $B,C$ bits with spectator zero. Complement the last event to reverse the sign of $d_1$. The average of the four signed probability changes is at least $(S-7)/16$. Each receiver needs only the scheduled comparison and its three bits.

Exchange the early stations, exchange the late stations, swap settings independently, and reverse either outcome convention at each setting. These $2^2 2^4 2^8$ transformations give [8,192 distinct forms](scope.py). Use $\max(0,(S_{\max}-7)/16)$ as a floor. Exchanging $B,C$ on the printed example sends the original score to $-1.256007\ldots$ while the relabelled score and minimum stay unchanged.

## Which records must reveal the change?

Let $f=(S-7)/16>0$. If $\delta=f$, every inequality above is tight. Thus $I(P)=0$, the four signed corners $a_0,a_1,d_0,-d_1$ all equal $f/2$, and the other spectator block in each comparison vanishes. The $BC$ pair alone sees variation $f$ in each. **Only four contrasts have to attain the maximum** on the two Bancal examples.

The twelve others cannot all vanish. For fixed $y,z$, the four $BC$ distributions at the four choices of $(x,w)$ form a square. One edge is forced to have variation $f$. The three remaining edges give a path between the same endpoints, so their variations sum to at least $f$. Our [certificates](attainment.json) cap every other triple comparison at $f/3$. Thus all twelve attain exactly $f/3$ in these completions. This minimizes the largest remaining change as well.

**Price of keeping the pair silent.** Let $q,q'$ be the two spectator corners in one triple difference. Its variation is $t=2(|q|+|q'|)$, and the pair variation is $p=2|q+q'|$. Since $4|q|\le t+p$, summing over the same four contrasts proves

$$
S\le7+8(\delta+\beta).
$$

If the pair may change by at most $\epsilon\ge0$, the exact minimum for both Bancal examples is therefore

$$
\boxed{\displaystyle \delta_*(\epsilon)=\max(f,2f-\epsilon)}.
$$

For attainment, the certificates give one completion with $(\beta,\delta)=(f,f)$ and another with $(0,2f)$. Mix them with weight $\min(1,\epsilon/f)$ on the first. Convexity of total variation gives the upper bound. In the [linear cluster example](cluster.md) all $BC$ pair means vanish already at the triple optimum.

## How far does equality extend?

Let $W$ be uniform white noise. For each Bancal target $Q$ the [threshold reconstruction](attainment.py) certifies a zero-signal completion at visibility $\eta_0=7/S_Q$. It works with the unnormalized array $7Q+(S_Q-7)W$ of mass $S_Q$ to keep the arithmetic exact. Mix the threshold completion with the pure one above $\eta_0$, and with uniform noise below it. The same proof applies to the pair-hidden completion. For every $0\le\eta\le1$ replace $f$ in the tradeoff by

$$
f_\eta=\max(0,(\eta S_Q-7)/16).
$$

This also covers every mixture of the two targets with each other and white noise. The line $S=7$ cuts the triangle at the two certified thresholds. On either side, mix the witnesses at the vertices of that region. Beyond this family, [a rational counterexample](cluster.md) makes another inequality decisive even though $S_{\max}>7$.

## What can a physical observer collect?

Take light speed one in a prescribed frame. Put $A=(0,12)$ at time zero, $D=(0,-12)$ at 3 and $B=(-3,0),C=(3,0)$ at 6. All setting events are pairwise spacelike. At hypothetical influence speed 10, $A$ can reach $D$ and both can reach both late stations. The simultaneous late stations cannot reach each other. At speed 6 even the first link fails.

A receiver at $(0,-5)$ at time 12 can receive $B,C,D$ by light and lies outside the light cone of $A$. At $(0,5)$ it can instead receive $A,B,C$ outside the cone of $D$. Each late distance is $\sqrt{34}<6$. The inaccessible source is 17 away. The receiver has no access to the hidden variable or the omitted input. The probability differences concern repeated preparations.

For the printed example [all 24 sequential orders](bancal.json) reproduce the supplied joint Born law within $1.4\times10^{-16}$ per entry. The conditional product $U V/M$ on positive-mass branches instead changes the $ABC$ even-parity probability from 0.500000 to 0.24867045 at $xyz=001$ as $w$ changes. That 25.133-point change belongs to this simple completion.

A proposed link law must justify the two kept marginals across timing arrangements. With free settings it can change at least one of them, accept the signal, or evade conditional locality of the late pair. A direct zero-delay link could evade that cut. A hidden global order and an order-free joint draw can both give the same distribution of records. The [stored-program comparison](../../../../foundations/present/answers/README.md) shows why even a forced disagreement between executions need not be visible in one trial. Distinguishing the two laws would require a physical interaction sensitive to the order, with a record available to an observer.

The [two-trial test](../../../../foundations/present/answers/records.md) supplies a particular latch and a word comparator. Switching the requested order changes their mismatch rate under retention. This uses a second preparation and a new memory channel. The single-trial signal above keeps its original meaning.

## Reproduce the comparison

Run from the root with NumPy and python-flint. The first command verifies the stored supports without SciPy. Add SciPy for the tests and the numerical search.

```sh
python3 -m repo.publication.diligence.papers.attainment
python3 -m unittest repo.publication.diligence.papers.test_bancal repo.publication.diligence.papers.test_exact repo.publication.diligence.papers.test_scope repo.publication.diligence.papers.test_attainment
mkdir -p build
python3 -m repo.publication.diligence.papers.bancal > build/four-stations.json
```

[`HIGH` and `COUNTER`](attainment.py) specify real integer amplitudes in binary $ABCD$ order. Normalize each vector. The first setting measures $Z$. The second has outcome bras $(c,s),(-s,c)$ divided by $\sqrt{c^2+s^2}$. The high point came from maximizing the top Bell-operator eigenvalue over four real measurement angles, then rounding the amplitudes and half-angle tangents to rational inputs.

The [original verifier](exact.py) retains the [106-column certificate](sharp.json). Its sixteen tight comparisons describe that solution. The [new supports](attainment.json) store column numbers $xwadb_0b_1c_0c_1$ and active inequalities. The verifier reconstructs weights by rational elimination, checks their signs and both complete marginals, and directly checks all 32 eight-outcome variations. For the printed state its basis is $(1,r,t,rt,h,rh,th,rth)$ with $r=\sqrt2,t=\sqrt5,h=\sqrt{10-2t}$. Integer square-root enclosures must separate every nonzero sign.

The [second numerical program](scope.py) keeps just one joint corner per block, uses positivity and all eight conditional CH inequalities ([Fine’s theorem](https://arxiv.org/abs/1403.7136)), and checks primal and dual residuals. The exact support checks use the 256 deterministic responses directly.
