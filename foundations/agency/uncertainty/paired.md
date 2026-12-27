# How many initially different places does a record require?

[Study](README.md) · [Plan](protocol.md) · [Local transport](cone.py) · [Gate](action.py) · [Exact array results](cone.json) · [Decision results](action.json)

Two classical lines have matching laws, timing and all local preparations except at up to $f$ unknown sites. Those sites can differ arbitrarily. Every exchange travels at most one edge per tick. The two exterior environments may differ. The detector sees paired outputs locally. Uncounted differences in a clock, feedback, hidden store or controls violate the contract. No operation copies an unknown quantum state.

## A sharp certificate from disagreements

For $0\le i<n$ inspect only $0\le t\le\min(i,n-1-i)$. A discrepancy at $(i,t)$ requires an initial difference in $[i-t,i+t]$. With common deterministic dynamics an induction on $t$ proves this by tracing the two input histories backwards.

Select the earliest right endpoint of an unhit interval, mark it and repeat. Every interval hit at this step contains that point. Each new triggering interval is disjoint from all earlier triggers. Thus the number $J$ of marked positions equals both the minimum number of points intersecting every interval and the maximum number of disjoint triggering intervals. If $J>f$ the deterministic rival fails. A single propagating disturbance can cause many differences but cannot by itself yield $J>1$.

**Why no stronger zero-error test exists for this interface.** At each paired site install the same two local output tapes in both regions, one per desired display. Include a local position in the tapes and a clock. In one region propagate a selector bit by OR of self and neighbours from the marked sites and from outside the line. In the other all selectors stay zero. Every requested mismatch is reached in time. Where the tapes agree the selector is invisible. This constructs both displays, even after the exterior can enter. The executable witness tests the disagreement pattern with one display fixed. The same proof allows either display to be arbitrary. The rival has unbounded local storage and one prescribed trial. A fixed gate, restricted storage or a new intervention can impose further constraints.

## When can one moving observer know?

At tick $t$ each discrepancy sends a pulse right for $t$ hops. The pulse arrives at socket $r=i+t$ at tick $2t$. A reader travels right, visiting $r$ at tick $r$. A pulse arrives in time exactly when $i\ge t$. A socket outside the array never participates. With coincident arrival the pulse is deposited first. The first pulse to a socket gives the largest left endpoint $r-2t$. Only that one matters.

The reader carries the score and the distance since the last mark (initially from position $-1$). Mark precisely when the distance exceeds $2t$ for the stored pulse. At tick $n-1$ the result is in one receiver. This charges aligned sensors, comparison, independent pulse lanes or queues, ages, synchronization, local storage and a moving counter. The scheduler advances the lanes in parallel. The counter sees only the current socket. The model supplies transport and memory operations without an energy or reset law.

## Exact detection rates

Let $F(n)=\lfloor(n+1)^2/4\rfloor$ count the protected space-time cells. For independent fair differences, $P(J=0)=2^{-F(n)}$. For $0\le f<n$ put $n-f=(f+1)a+b$, $0\le b<f+1$, and $C=(f+1-b)F(a)+bF(a+1)$. Then

$$
2^{-C}\le P(J\le f)\le {n\choose f}2^{-C}.
$$

Fix $f$ possible initial defects. Outside their influence there is one protected triangle per intervening gap, including both ends. All these differences must vanish. The increments of $F$ are nondecreasing, so balanced lengths leave the fewest cells protected. One balanced choice proves the lower bound. Union over choices proves the upper. At fixed $f$, the negative base-two logarithm of the miss probability is $n^2/[4(f+1)]+O(\log n)$.

For an exact count allow correlated times **within** a column but independent identical columns. Write $S_h$ for the probability of agreement through $h$ actions at a site. Put $A_0=1$ and $A_n=\prod_{i=0}^{n-1}S_{\min(i+1,n-i)}$. Then $P_n(0)=A_n$ and

$$
P_n(j)=\sum_{d=1}^n(A_{d-1}-A_d)P_{n-d}(j-1),\qquad j\ge1.
$$

The first mark is at $d-1$ with probability $A_{d-1}-A_d$. Only intervals strictly to its right can contribute again. Their columns are independent of that event. The direct bit case uses $S_h=2^{-h}$. With nine sites and one allowed defect, 17,696 of $2^{25}$ patterns remain compatible.

## Which questions let uncertainty reach the detector?

Use the [previous decision rule](../regulation/controller.md). A device predicts from the previous target and its last change. After a wrong prediction, a new fair bit can invert the next action. Both devices start quiet. A question sets a common target, revealed to the comparator after the action. Its choice may depend on the earlier shared local history, never on a current alternative. Until the first difference the two gates agree.

* Closed gates give identical decisions. A switch between repeating and flipping the previous target forces an error and opens both gates.
* With open gates the probability of two correct actions is $1/4$, and two wrong actions also have probability $1/4$. The other outcomes already distinguish the replicas.

Let $C_h,O_h$ minimize the probability of $h$ more matching decisions starting closed or open. Both equal 1 at zero. Then $C_{h+1}=\min(C_h,O_h)$ and $O_{h+1}=(C_h+O_h)/4$. The ratio $C_h/O_h$ stays in $[1,3]$ by the update $r\mapsto4/(1+r)$. So forcing an opening is always optimal. Starting with a flip, alternate flips and repeats. The target sequence is `11001100…`. It minimizes every prefix survival probability simultaneously, with $S_0=S_1=1$ and $4S_{h+2}=S_{h+1}+S_h$.

Later disagreements at a given site have larger intervals containing the first one. Couple the first disagreement times by the same uniform quantile in each independent column. Earlier disagreements shrink intervals, or add one where no protected discrepancy was present. The minimum hitting count can only increase. This proves optimality for every $f$ among these independent local designs.

| Input reaching the action, 23 paired sites | Probability of remaining compatible with at most three initial differences |
|---|---:|
| Direct independent fair alternatives | $5.47523\,10^{-10}$ |
| Independent fair alternatives, alternating regime | 0.002095707 |
| Independent four-bit deterministic starts, same regime | 0.002193445 |
| Independent fair alternatives, quiet target | 1 |
| Identical hidden tapes in each pair | 1 |

The four-bit control uses $z\mapsto(5z+1)\bmod16$ with the high bit read before each update. Its independent starts can differ at far more than three sites. The large rejection rate is correct for the declared comparison and would be misleading as evidence of intrinsic chance. Independent **complete** 12-bit tapes reproduce the entire fair-input law exactly, even through the feedback.

**The detector's own memory changes the optimum.** For one pair, two independent final actions of the same bias $p$ differ with probability $2p(1-p)\le1/2$. Exactly two of the 4,096 length-12 targets attain the maximum, including ten zeroes followed by one and zero. Exactly four minimize every prefix agreement, none of them terminal maximizers. Under the repeated switch policy, the last outputs differ with probability $932295/2097152$, while the whole histories agree with probability only $13447/2097152$. A late agreement can conceal earlier differences. The [terminal comparison](audit-plan.md) was added after the first prefix results.
