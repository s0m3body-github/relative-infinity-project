# When does a memory change the next decision?

[Overview](README.md) · [Prospective comparison](protocol.md) · [Subsequent conjecture](edge.md) · [Integer search](keepbit.json) · [Threshold checks](keepedge.json)

Use signs $\pm1$. A fair hidden mask $M_i$ has one-step correlation $c$. The observer gets one hint $Z_i=M_i E_i$ per completed probe. Initially the independent error signs have mean $v$ and are independent of the mask trajectory. For $0<v<1$ put $p=(1+v)/2,\ q=1-p$. Compare controllers on the correlation $d=E[M_n G]$ with their final guess $G$. Agreement probability is $(1+d)/2$. An independent additional delay of $g$ mask transitions gives correlation $c^g d$ before any known sign correction. All horizons start from scratch. Time, controller parameters and the deadline can be supplied in advance. No extra storage may carry history between hints.

The threshold for full Bayesian filtering is related to the discord transition in [Lathouwers and Bechhoefer, *When memory pays*](https://arxiv.org/abs/1704.08719). The question here is how much of the first improvement a controller with just two physical states can capture. No priority claim is made.

## A sharp cutoff and the price of the first useful decision

For $0\le c\le1$, let $b_i$ be the posterior mean of $M_i$ given the full history. Conditioning on the latest sign $z$ gives
$$
b_i=\frac{c b_{i-1}+vz}{1+cvzb_{i-1}},\qquad b_0=0.
$$
The update is increasing in the previous mean and in the observation. The largest possible mean $a_i$ follows the all-plus recursion. It increases toward the positive fixed point of $cv a^2+(1-c)a-v=0$. The smallest mean is $-a_i$.

Overriding the latest report can strictly improve a decision precisely when $ca_{i-1}>v$. At equality the two decisions tie. Inserting $v/c$ into the fixed-point equation gives the following rule, with $c=0$ immediate.

* For $c\le c_*=(1+v^2)/2$, **even complete recall cannot improve agreement** at any deadline. A more confident assessment is still possible.
* Above $c_*$ there is a first profitable deadline $N$. It is one plus the least $k$ with $ca_k>v$. It diverges on approaching the boundary. Negative persistence with known sign can be treated by multiplying both hidden and observed signs by $(-1)^i$.

At $N$ only two histories strictly favor an override. They consist of $N-1$ equal reports followed by their opposite. To prove this consider a prefix containing a minus. Immediately after its last minus its posterior is nonpositive by minimality of $N$. The remaining run has length at most $N-2$, too short to force a positive override. Reflect the argument for the other sign.

Let $P_k$ be the probability of $k$ consecutive pluses from the start, obtained from $P_0=1$ and $P_{j+1}=P_j(1+cv a_j)/2$. Overriding just the plus run improves correlation by
$$
g=P_{N-1}(ca_{N-1}-v).
$$
Indeed the final minus has conditional probability $(1-cv a_{N-1})/2$, and the signed gain is twice its posterior bias. Full recall gains $2g$.

**One bit gains exactly $g$.** Store whether every previous hint was plus. At the final step override a minus only if that bit is set. For the converse fix the randomness of any controller in advance, independently of the source. Each of its two states right before the last hint can specify follow, invert, always plus or always minus. Invert is dominated in expectation by follow because fresh error is independent of the state and $v>0$. To profit on both exceptional prefixes the two remaining actions would have to be opposite constants. That ignores the last hint and cannot exceed $v$ by minimality and the subsequent mask transition. At most one profitable override remains. The deterministic bound survives mixing. This is a result about an externally supplied binary goal.

[Exact enumeration](edge_study.py) checked all 54 grid cases whose onset fell within 12 probes. The one-bit and full-history improvements had ratio one half in all 54. At $v=0.7$ the boundary is $0.745$, corresponding to a mask reversal probability of $0.1275$ per step. At a fraction $10^{-9}$ of the distance from that boundary to one, the first useful decision is at probe 14 and the one-bit correlation gain is only $2.15\times10^{-12}$. At a fraction $10^{-18}$ it is at probe 26 and the gain is about $8.06\times10^{-23}$. These last values use the exact extremal-run recursion. The short exhaustive grid did not reach those two onsets.

### Test the noise before counting the memory

At the boundary with $v=0.7$, 12 hints cut optimal mean binary log loss by 0.139967 bits relative to the latest report alone. Both decisions still match the mask 85% of the time. This difference is conditional mutual information about the current mask. It is not a conscious experience score.

If the sensor instead keeps its error sign with probability $h$ and otherwise independently redraws it, its one-probe calibration stays unchanged. For a constant mask and 12 hints the best correlations are 0.994686, 0.915129, 0.734474 and 0.700000 at $h=0,0.5,0.9,1$. At full persistence reversing the fair mask and the fixed unknown orientation together preserves all hints. Extra reports do nothing. The [calculation](edge.py) evolves both sign chains, retaining the latest hint for each history.

## Two-state optimum at a fixed mask

Now take $c=1$. At deadline $n$ let $a,b$ be the probabilities that the stored sign is plus conditional on a plus and a minus mask respectively. Define $D_n=\max(a-b)$ and $U_n=\max(qa-pb)$ over clocked two-state programs. The latter is a tilted terminal comparison. Both start at zero since a constant minus is allowed. Fresh, independent randomized gates cannot improve linear terminal rewards because their tapes can be fixed in advance.

For fixed prior programming, orient the previous bit so plus favors a plus mask. The previous bit and new report are conditionally independent given the mask. Their likelihood ratios are ordered in both signs. An optimal last gate for either linear comparison therefore has a monotone truth table, including ties and zero-mass inputs. The possibilities are constants, either input, AND or OR.

* For the balanced comparison, a final OR gives $v+qa-pb$. A final AND gives the same optimum by sign reflection. Holding and loading give $D_{n-1}$ and $v$.
* For the tilted comparison AND gives $pq(a-b)$. OR gives $q^2a-p^2b\le pq(a-b)$. Holding gives $U_{n-1}$ and loading gives zero.

Thus
$$
D_n=\max(D_{n-1},v+U_{n-1}),\quad
U_n=\max(U_{n-1},pq D_{n-1}),\quad
D_n=v\sum_{j=0}^{\lceil n/2\rceil-1}(pq)^j.
$$
Load the first hint and alternate AND then OR. Hold at the last tick of an even deadline. This establishes the every-other-probe ties for separately optimized deadlines. At $v=7/10$ the limit is $280/349$ in correlation, about 90.115% agreement. An externally timed third state [changes the asymptote](devices.md).

## Independent optimization and a coarser general bound

The [integer solver](bit.py) keeps the convex hull of $(E[B],E[M_i B])$ for the current bit $B$. Each of 16 Boolean maps is affine on these coordinates. If its sign polynomial is $w+xB+yZ+zBZ$, the update of $(u,r)$ is
$$
(u',r')=(w+xu+zvcr,\ xcr+yv+zvu).
$$
The mask is fair. Exact integer cross products discard interior points without changing any future linear optimum. Each retained point stores a witness program. Re-evolve each selected program by propagating four integer masses instead. Each hexadecimal digit encodes truth values with bit index $2[B>0]+[Z>0]$. The study also exhausted all $16^4$ four-step programs in each of 99 cases. The static formula passed 352 archived checks including sign reversal. The alternating rule and the two terminal recursions agreed on the additional grid through 256 ticks.

For an independent ceiling, before the next report let the posterior means at the two memory states be $b_s$ with masses $w_s$. They average to zero. Their mean absolute value $d$ is at most $|c|$ times the previous optimal correlation. After a fresh report the best correlation is $\sum_s w_s\max(v,|b_s|)$, by the binary update. If both means fall on the same side of the magnitude threshold, this gives $d$ or $v$. Otherwise the stronger state contributes $d/2$ and has mass at least $d/2$, so the result is at most $v+(1-v)d/2$. Induction from zero gives the registered ceiling $v/[1-|c|(1-v)/2]$. It is looser than the static optimum.
