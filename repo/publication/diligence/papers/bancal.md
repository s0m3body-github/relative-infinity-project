# How much signal must a finite-speed completion leave?

[Objective present](../../../../foundations/present/README.md) · [Probability tables and solver](bancal.py) · [Numerical readings](bancal.json) · [Exact verifier](exact.py) · [Certificate](sharp.json)

**Conditional result.** For the explicit state and settings of [Bancal et al., supplement pp. 7–8](https://arxiv.org/pdf/1110.3795#page=7), keep the full $ABD$ and $ACD$ quantum distributions. Require $B,C$ to use local responses conditional on the earlier settings and outcomes at $A,D$. The smallest possible **worst change in probability of a three-record event** when the omitted station changes its setting is

$$
\delta_*=(S_Q-7)/16=0.01258687106294\ldots .
$$

The minimum is about 1.26 percentage points, even allowing arbitrary shared randomness between the two late stations. The known obstruction is due to Bancal et al. Here the probability metric, lower bound and attaining completion are explicit for their example. This is a calculation with ideal probabilities. There are no measured counts, experimental limits on a speed, or claims of priority.

## What can a physical observer collect?

Take light speed one in a prescribed frame. Use $A=(0,12)$ at time zero, $D=(0,-12)$ at 3 and $B=(-3,0),C=(3,0)$ at 6. Every pair of setting events is spacelike. At hypothetical influence speed 10, $A$ can reach $D$ and both can reach both late stations. The simultaneous late stations cannot reach each other. At speed 6 even the first link fails. These are geometry checks, with no inference about the speed of a project link.

Each station latches a binary setting and a binary outcome. A receiver at $(0,-5)$ at time 12 can receive $B,C,D$ by light and lies outside the light cone of $A$. At $(0,5)$ it can instead receive $A,B,C$ outside the cone of $D$. For example, each late distance is $\sqrt{34}<6$. The inaccessible source is 17 away. The receiver can use a fixed lookup on the three arriving bits at fixed local settings. It has no access to the hidden variable or the omitted input. A probability difference concerns repeated preparations, with no perfect decoding promised on one trial.

Write settings $x,y,z,w$ and outcomes $a,b,c,d$ in station order. Settings are free inputs independent of the source. Let $Q$ be the Born table with outcome zero denoting eigenvalue $+1$. The computational comparison uses the following three rules.

| Rule | Observable result |
|---|---|
| One draw from $Q$ | $S_Q=7.201389937007023$. Maximum remote change below $10^{-15}$. |
| Sequential conditional draws | All 24 orders reproduce the same table within $1.4\times10^{-16}$ per entry. Every prefix marginal sets still unavailable settings to zero. This uses the supplied joint law. |
| Conditional local responses at $B,C$ | The simple product gives 0.25133 maximum change. Optimizing over all correlated local tables reduces it to $\delta_*$ and no further. |

For the product, draw $A,D$ first from their marginal, then use $Q(b\mid a,d,x,w,y)Q(c\mid a,d,x,w,z)$. With $xyz=001$ the $ABC$ receiver computes even parity. Its probability drops from 0.500000 to 0.24867045 as $w$ changes from zero to one. Each individual station still passes a marginal test. This is why the three records matter.

The two quantum marginals are **assumptions on the completion**. For a finite-speed theory they require further justification, e.g. by comparing timing arrangements and requiring the relevant earlier records to stay unchanged. A preferred order alone implies neither this cut nor those marginals. A direct nonspatial link between the late stations evades the cut. Allowing a different $ABD$ or $ACD$ distribution changes the problem. No rule for making such links, durable memory saving, or physical mechanism for selecting an outcome follows here.

## A lower bound in four signed probabilities

Let $P$ be any allowed completion. Total variation is half the sum of absolute differences over the eight outcomes, equivalently the largest absolute event difference. Let $\delta$ be its maximum over the omitted station and the other three settings. Define

$$
\begin{aligned}
a_y &= P(BCD=000\mid 0y00)-P(BCD=000\mid 1y00),\\
d_y &= P(ABC=000\mid 0y10)-P(ABC=000\mid 0y11).
\end{aligned}
$$

Use the positive probability expression $I$ in [equation 5](https://arxiv.org/pdf/1110.3795#page=7). Its first twelve terms are nonnegative. For deterministic indicators $u,i$ of outcome zero at $B$ and $v,j$ at $C$, in setting order, its conditional bracket is $1-u-v+uv+uj+iv-ij\ge0$. This holds on all 16 tables. Averaging at fixed $x,w,a,d$ preserves it, including a zero-mass conditioning event when written in joint probabilities. Hence $I(P)\ge0$. Only for the **quantum** table use $I(Q)=(7-S_Q)/8$.

At any fixed $x,y,z,w,a,d$, matching $ABD$ and $ACD$ makes the $b,c$ block of $P-Q$ have zero row and column sums. It must equal

$$
q_{ad}^{xyzw}\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
$$

Collecting those entries in equation 5 gives

$$
I(P)-I(Q)=a_0+a_1+d_0-d_1 .
$$

For example at $x=w=z=0$ the two coefficients for each $y$ sum $q_{00}^{0y00}+q_{10}^{0y00}$, with the opposite contributions at $x=1$. At $x=0,z=1$ the differences across $w$ sum over $d$, with opposite signs for the two $y$. [The checker](test_bancal.py) tests this linear identity on all 64 single-block directions. It also checks all 256 fully local deterministic tables.

Each displayed event difference is one corner of a checkerboard in a three-record difference, with the spectator outcome fixed. This follows because $Q$ has no signal and both fixed marginals agree. That block alone contributes twice the absolute corner value to total variation. Consequently

$$
(S_Q-7)/8 \le I(P)-I(Q)\le 4\delta/2.
$$

This derivation never assumes the signalling $P$ satisfies the no-signalling rewrite of equation 5.

## Attainment without trusting the optimizer

For each $x,w,a,d$ permit 16 nonnegative weights on the tables $(b_0,b_1,c_0,c_1)$. Their sum is $Q(a,d\mid x,w)$, so they encode a conditional shared variable and never depend on the late settings. The 256 weights cover the entire stipulated local class. The linear program minimizes a common upper bound on the triple variations subject to the marginal equalities. Its dual agrees numerically. That agreement alone would leave the upper witness uncertified.

The [certificate](sharp.json) stores 106 column indices and the tight constraint indices. An index is the binary number $xwadb_0b_1c_0c_1$. With $r=\sqrt2$, $t=\sqrt5$ and $h=\sqrt{10-2t}$, represent entries by rational coefficients of $(1,r,t,rt,h,rh,th,rth)$. The exact state uses amplitudes multiplied by 60, and the detector effects use integer scales. The independent projector construction agrees with the trigonometric calculation to within $7\times10^{-17}$.

[Reconstruction](exact.py) fixes the objective to the proved lower bound and solves the indicated equalities by rational elimination. The verifier then checks every weight, both complete marginals, and all 32 receiver contrasts using the **full eight-outcome differences**. Sixteen attain the bound. Nonzero signs require strict rational separation using integer square-root enclosures. An undecided sign raises an error. The solver merely suggests which equalities to try. The stored certificate can be verified without SciPy or an optimization run.

```sh
python3 -m repo.publication.diligence.papers.exact
python3 -m unittest repo.publication.diligence.papers.test_bancal repo.publication.diligence.papers.test_exact
python3 -m repo.publication.diligence.papers.bancal > build/four-stations.json
```

Run from the root with NumPy and python-flint. Create the output directory with `mkdir -p build` first. Add SciPy for the tests and the numerical search. Compare the objective and residuals with [the record](bancal.json). Different optimal tables can expose different maximizing events. The white-noise threshold in the record is where this particular inequality stops witnessing a violation. It gives no sufficiency result for the whole class.
