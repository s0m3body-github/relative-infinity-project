# Can a four-station model hide the signal and still match the observations?

[Cluster experiment](cluster.md) · [Code](tolerance.py) · [Controls](test_tolerance.py) · [Results and sample sizes](tolerance.json)

**The full-record check is CHSH after using the early signs to relabel the late pair.** At $x=w=1$ the four signed correlators use $(-1)^y a$ when $z=0$ and $d$ when $z=1$. Without those early signs the late correlators average to zero on this target. Write $S_{BC}=4r$ for the corrected CHSH value and $T=4(r+v)$ for the [six terms](cluster.md) measured without ever scoring B and C together. Then

$$
D_{\min}=[S_{BC}-2-2\tau]_+/8,\qquad
\delta_{\min}=[(T-6-2\tau)/8-\epsilon_B-\epsilon_C]_+ .
$$

At 80% visibility the first cost is 3.284 percentage points at zero contact and the second is zero even for exact triples. This is a negative control for the claim that detecting a discrepancy implies a signal. At this visibility contact on $(S_{BC}-2)/2\simeq13.14\%$ of trials suffices to erase even the full discrepancy. The fraction equals the minimum average communication in bits in [Pironio (2003), Proposition 4](https://arxiv.org/pdf/quant-ph/0304176#page=5) for these no-signalling CHSH pairs. The identification works here because every exceptional trial can use one bit. A physical contact allowance still needs its own justification.

The [loss study](loss.md) asks what can be inferred when only the two triples are observed and a missing detection is itself a record. All results are model predictions. No laboratory counts enter.

## Two demands on one model

Use the [linear cluster state](cluster.md#the-linear-cluster-and-white-noise) with probability $\eta$ and uniform noise otherwise. Measure $(X,Z)$ at $A,D$, $(Z,X)$ at $C$ and $((Z+X)/\sqrt2,(Z-X)/\sqrt2)$ at $B$. Let $r=\eta/\sqrt2$, $v=\eta$. The early settings are $x,w$ at $A,D$ with sign outcomes $a,d$. The late settings $y,z$ at $B,C$ are free and independent of the earlier record and any shared program. The late stations may know that record. Outcomes are binary and every trial counts.

On ordinary trials each late response can depend on its own setting and shared randomness. Allow an exception with probability at most $\tau$ given $x=w=1$, decided before $y,z$. On exceptional trials even joint responses are allowed. The lower bounds need conditional locality only in this one early context. The construction keeps every other early context local. The allowance is a model parameter. Converting a timing uncertainty to $\tau$ would require a separate physical argument.

Use total variation (TV) for each fixed setting tuple. Require the $ABD$ and $ACD$ distributions to be within $\epsilon_B,\epsilon_C$ of their respective targets at every tuple. Let $\delta$ be the largest TV change in any three outcomes when the omitted station changes setting. Let $D$ be the largest TV distance between a complete four-outcome distribution and its target. The two measurements compare different pairs of distributions.

**Result.** Write $L=(1+\tau)/2$ and $[u]_+=\max(0,u)$. One completion attains both minima simultaneously.

$$
\boxed{\delta_{\min}=\left[\frac{r+v-1-L}{2}-\epsilon_B-\epsilon_C\right]_+,\qquad
D_{\min}=\frac{[r-L]_+}{2}.}
$$

| Visibility | Contact allowance | Tolerance on each triple | Minimum signal | Minimum full error |
|---:|---:|---:|---:|---:|
| 100% | 0 | 0 | 10.3553% | 10.3553% |
| 100% | 0 | $(\sqrt2-1)/8$ | 0 | 10.3553% |
| 80% | 0 | 0 | 0 | 3.2843% |
| 80% | 10% | 0 | 0 | 0.7843% |

At zero contact and exact triples the two minima reach zero at different visibilities. The forced signal vanishes at $\eta\le6/(4+2\sqrt2)$. The complete distribution becomes reproducible at $\eta\le1/\sqrt2$. Relaxing the accuracy of the triples can remove a *requirement* to signal. It cannot change the cost of reproducing the full target.

## Lower bounds from a single game

Set $x=w=1$. Score a win when

$$
bc=\begin{cases}(-1)^y a & z=0,\\ d & z=1.\end{cases}
$$

The four required products multiply to $-1$. Four products from any predetermined $b_0,b_1,c_0,c_1$ multiply to $+1$. Thus for uniform $y,z$ the win probability is at most $(3+\tau)/4=(1+L)/2$. The [quantum law](../../../../foundations/present/answers/cluster.py) gives $(1+r)/2$ at each setting. A single event probability changes by at most TV, giving the bound on $D$.

To bound $\delta$, start instead at $(x,w)=(0,1)$ for $z=1$. There $ab$ has mean at least $r-2\epsilon_B$ and $acd$ has mean at least $v-2\epsilon_C$. The product $bcd$ has mean at least $r+v-1-2(\epsilon_B+\epsilon_C)$ by the union bound on the two failures. Changing $x$ to 1 costs at most $2\delta$ in this mean. For $z=0$, start at $(1,0)$ and multiply $(-1)^y abd$ by $cd$, then change $w$ to 1. This gives the same lower bound on every signed game correlator at $(1,1)$. Their mean is at most $L$. This proves the first inequality even if the tolerated marginals themselves vary with the omitted setting.

## One construction reaching both bounds

Choose $a,d$ fair and independent. Set $\ell=\min(r,L)$. Reduce $r,v$ to $r',v'$ by nonnegative amounts at most $2\epsilon_B,2\epsilon_C$, respectively. Make their sum of reductions

$$
s=\min\{2(\epsilon_B+\epsilon_C),[r+v-1-\ell]_+\},\qquad
k=\max(\ell,r'+v'-1).
$$

For the three early settings other than 11 prepare two signs $u,t$ with means $r',v'$ and product mean $k$. Their joint probabilities are $(1+u r'+t v'+ut k)/4$. Indeed $r'+v'-1\le k\le\min(r',v')$, since $\ell\le r\le v$ and any reduction stops before either mean crosses $\ell$. Give the unused $C$ setting a fair independent answer.

| $xw$ | $B_y$ | $C_w$ |
|---|---|---|
| 00 | $au$ | $dt$ |
| 01 | $au$ | $adt$ |
| 10 | $(-1)^y adu$ | $dt$ |

At 11 take unbiased late signs with each signed game correlator $\ell$. Up to $\ell=1/2$ use the [local distribution on quadruples](cluster.md#a-family-with-a-closed-form-answer), proportional to $1+\ell[a(b_0-b_1)c_0+d(b_0+b_1)c_1]$. Above $1/2$ mix the endpoint with a perfect game on a fraction $2\ell-1\le\tau$ of trials. One transmitted bit $y$ suffices for that part if both sides already share a fair $b$.

The target has the same table with $r',v',k,\ell$ replaced by $r,v,r,r$ respectively, by the [projector expansion](../../../../foundations/present/answers/cluster.py). Summing out $C$ or $B$ gives maximum errors $(r-r')/2$ and $(v-v')/2$. Only the four transferred comparisons can change, each by $(k-\ell)/2$. At 11 the full error is $(r-\ell)/2$. Elsewhere the unused setting costs $(r-r')/2$. For the used setting $r-k\ge s$, so the product term dominates the sum of changes in the two single means. Half the sum of absolute changes in the four probabilities gives TV $(r-k)/2$. Both errors are bounded by the 11 cost. Substitution proves simultaneous attainment.

## A fixed-sample test

Keep $x=w=1$. Collect all outcomes, draw fresh uniform late settings, and fix $n$ in advance. Require the contact probability bound **conditional on the history before each trial**. Then the probability of at least $m$ wins is bounded by the upper tail of $\mathrm{Binomial}(n,(3+\tau)/4)$, even with memory. To see this, generate each win from a fresh uniform variable and its conditional win probability. Using the same uniforms at the constant upper limit dominates every count. This is the [standard binary-game argument of Elkouss and Wehner](https://arxiv.org/pdf/1510.07233#page=5).

For $r>L$ this bound is sharp. The 11 construction reaches it independently each trial. For the target and that particular null, each setting and early outcome has the same probability and the conditional late pair is uniform within wins and within losses. The likelihood ratio therefore increases with the total number of wins alone. An upper-tail test randomized at the boundary to use all of its size is most powerful against the independent target even among tests using every recorded bit at 11.

**Example with 1,024 trials at 80% visibility.** At nominal 5% size without randomizing, reject with at least 792 wins for $\tau=0$ (size 4.38%, power 77.96%). For $\tau=0.1$ require 816 wins (size 4.94%, power 14.64%). These are design calculations. A 10% chance of perfect contact for the *entire run* defeats the second size guarantee, since perfect play alone would trigger rejection in at least 10% of runs. No trial selection by detection outcome, input dependence or adaptive stopping is covered. A count of wins tests conditional locality under the stated timing and setting assumptions. It cannot identify a universal present, intrinsic randomness or experience.

## Checks and precedents

[Li et al.](https://arxiv.org/abs/2608.05271) give the cluster witness. [Jones](https://github.com/stevenwarejones/forced-signaling/blob/da7aef0e294b2f7eab11bca07d97748b0864db31/paper/main.tex#L396) discusses approximate marginals and gives the exact fixed-marginal result. Here the two separate tolerances and the contact allowance enter a joint construction for two objectives. We claim no priority. The [universal ceiling](ceiling.md) across quantum inputs remains open.

The program compares an explicit local mixture with two linear programs over arbitrary normalized outcome tables constrained only by the tolerances and the 11 win cap. This enlarges the feasible set. An initial bug compared the full table with zero, returning $1/2$ even for uniform noise. The corrected [regression](test_tolerance.py) requires zero there. Across 182 cases the largest discrepancy or constraint error was below $5.4\times10^{-16}$. The saved reduction used seven new tests and 32 previous controls. An eighth test now checks all 18 binomial thresholds with integer weights. All 40 tests passed on replay. The proof supplies the continuous result.

With NumPy and SciPy, run from the repository root.

~~~sh
python3 -m unittest repo.publication.diligence.papers.test_tolerance
python3 -m repo.publication.diligence.papers.tolerance
~~~
