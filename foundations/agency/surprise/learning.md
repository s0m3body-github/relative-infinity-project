# Can it learn which question to expect?

[Overview](README.md) · [Task scores](math.md) · [Delivery comparison](delivery.md) · [Calibration results](learning.json)

The actor can collect local comparisons during its own life before choosing what to do. It knows two candidate laws and their equal prior. It never sees the actual regime, which remains fixed. No training lives supply labels. A comparison independently ends its life with probability $d$ before it can use the result. The surviving actor sees one agreement bit. The hazard is an explicit extra assumption, separate from the energy and maintenance reserves used later. The reference source, alignment, inference and counter are granted.

## Task relevance

The hidden regime is $r=3/4$ or $1$. Each sample uses two reference tasks with one fresh common fair bit independent of the organism's wiring. Each answer independently copies the bit with probability r, else gives a fair bit. A single answer stays fair. Both reuse the reference with probability $r^2$, hence

$$
P(\mathrm{agree}\mid r)=(1+r^2)/2.
$$

Agreement shifts the mean relevance to $203/228$. Disagreement excludes the high regime and leaves $3/4$. The actor chooses a two-round policy using the [whole set of attainable lines](demand.json), since each policy scores $a+br$ and thus depends only on the posterior mean.

| First recall | No calibration | One free sample | Break-even risk for that single comparison |
|---|---:|---:|---:|
| Movement available | 115229/262144 | 3703085/8388608 | 15757/3703085 |
| Reserves alone | 7187/16384 | 1847017/4194304 | 7145/1847017 |

With either memory the learned policy buys the diagnostic after agreement and skips on disagreement. Without a sample the two policies start with opposite actions. At risk $1/1000$ it is still worth sampling with either memory. At $1/100$ the optimal controller declines even with an allowance of eight samples. The eight-sample, zero-risk policy with full recall loses to the prior policy at the single intermediate rate $r=7/8$. The two-law model that made the observations useful also limits transfer.

## Copy reliability

For a separate delivery problem the unknown branch probability b is 0 or 1. Send a local test bit, compare the return, and discard both payloads. A failed transfer still agrees half the time, so $P(\mathrm{match}\mid b)=(1+b)/2$. Disagreement reveals a failed channel. After n successive matches the posterior probability of perfect copying is $2^n/(1+2^n)$.

With the first diagnostic compulsory, a single mismatch sends the controller back to its own route. Allow it to skip the diagnostic and the relevant boundary becomes $48/49$. Passing that boundary requires $2^n>48$. A budget of five cannot change what it does, even with no mortality cost. Six can.

| Free comparisons allowed | Best optional score per birth | Expected comparisons used |
|---:|---:|---:|
| 0 through 5 | 7/16 | 0 with stopping on ties |
| 6 | 897/2048 | 255/64 |
| 7 | 1797/4096 | 575/128 |
| 8 | 3597/8192 | 1279/256 |

One comparison alone is worthless here. Any positive independent hazard makes that one comparison worse than abstention. Yet at $d=1/10000$ the optimal eight-sample policy starts to compare. At $d=1/1000$ it never starts. This shows why valuing only the next observation can miss a reason to learn.

**A failed transfer to intermediate rates.** Freeze the zero-risk eight-comparison policy. It tests and sends only on eight matches, otherwise sends an uninformed successor. Relative to the blind policy the gain at a fixed true b is

$$
\left(\frac{1+b}{2}\right)^8\frac{49b-48}{256}.
$$

It is strictly negative at all three withheld rates $1/4,1/2,3/4$, even with free observations. The design prior gives positive average gain $13/8192$. The mechanism overinterprets a streak when intermediate rates are possible.

## Independent accounting

In [the exact planner](learn.py), let $u,v$ be unnormalized regime masses at one history. Let $p_i$ be agreement likelihoods and $A(u,v)$ the greatest weighted score of any immediate plan. With j remaining samples compute

$$
V_j(u,v)=\max\left\{A(u,v),(1-d)\big[V_{j-1}(up_0,vp_1)+
 V_{j-1}(u(1-p_0),v(1-p_1))\big]\right\},
\qquad V_0=A .
$$

An exact tie stops. Independently send the two true regimes through the frozen tree, retaining deaths. The mean score has to equal the backward value. The probability of termination during calibration equals d times the expected number of attempted comparisons. A matched-marginal shuffle replaces the shared reference or test bit by an independent one for the second output. Reoptimizing gives the blind score. Running the trained policy unchanged can do worse. The [study](learn_study.py) checks 180 combinations of four access conditions, five hazards and nine budgets. In the archive each branch lists mismatch then match. Held-rate pairs list frozen and blind scores, respectively.

The optimizer can learn which offered regime fits its own observations. Designing the diagnostic itself, discovering other possible regimes and deciding what the external answer is worth remain supplied or open.
