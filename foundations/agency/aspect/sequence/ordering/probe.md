# Can we detect a writable device without knowing how to write it?

[Overview](README.md) · [Independent requests](probe-plan.md) · [Optimized counts](mix-plan.md) · [Replay](replay.md)

**Yes, against a specific fixed reference.** No knowledge of the ordinary fault distribution is needed. A positive result alone does not establish that the observer can control the device. [Two devices that show why](window.md)

## A simple test

1. Read 25 signs. During the next 32 returns, request an independent fair sign at exactly **14** uniformly chosen distinct positions. At other positions leave the return alone. Read another 25 signs.
2. Keep just the event that the two majorities differ. Use 29 independent preparations. Flag the fixed reference if any event occurs.

The reference ignores returns and reports a fixed fair type with independent error $1/8$ at each step. Its reversal probability is $p_0=2u(1-u)$ for $u=P(\mathrm{Bin}(25,1/8)\ge13)$. The alternative allows **any** mechanism with at least 99% public reversal under some writer using the same port. Each requested sign independently replaces the natural return with probability $1/4$. The writer can observe the emissions and earlier public events. The receiving mechanism gets only the returned sign. No mode indicator, timing change or delivery flag reaches it. Blind requests, delivery opportunities and ordinary innovations are independent. The ordinary law, initial preparation and observer must be the same in both runs.

| Blind design | Certified reversal floor | Trials sufficient for 95% |
|---|---:|---:|
| Request in every slot | 1.37183% | 217 |
| Independently request with probability 7/16 | 9.71968% | 30 |
| Always request 13 positions | 9.79726% | 30 |
| Always request 14 positions | 9.84998% | 29 |
| Fair choice of 13 or 14 | 9.85455% | 29 |
| Optimized mixture of 13 and 14 | 9.85458% | 29 |

Fourteen positions alone guarantee **95.0568%** detection at **0.01256%** false alarms against the reference. The test costs 2,378 slots and 406 requested signs plus advance position selection, a clock, majority storage and independent preparations. The earlier [passive test](../finite/noise.md) used 1,062 preparations and required independent ordinary faults. The new test changes the intervention budget. Neither number is a general cost of discovering control.

## Why this reaches unknown adaptive writers

Freeze the ordinary innovations of the device, channel and active writer. At every history this fixes the natural sign that would return before replacement. Record a mathematical one if the actual return **changes that natural sign**. This differs from a discrepancy against the emitted sign on a faulty wire. The observer never sees this change word. For a fixed ordinary tape the change word determines the whole device history and the scored event. Use the same event function under both policies.

* The active writer either leaves the natural sign intact or attempts to change it, with success probability $1/4$. Grant the writer any binary tree on past changes. This can only enlarge the class.
* The blind writer requests a fair sign, so an attempted change from the natural sign actually occurs with probability $1/8$ per selected position, independently even for history-dependent natural signs.

For a **particular** word with $k$ changes, a uniform $j$-position schedule gives mass

$$
B_{jk}=\frac{\binom{32-k}{j-k}}{\binom{32}{j}}\frac{7^{j-k}}{8^j}
$$

when $k\le j$, zero otherwise. For count weights $w_j$, let $B_k=\sum_j w_jB_{jk}$. Independent invitations of probability $\alpha$ instead give $(\alpha/8)^k(1-\alpha/8)^{32-k}$.

Let $A,B$ denote the active and blind event probabilities. For slope $\lambda\ge0$, bound $\lambda A-B$ from above. At depth $t$ a reachable leaf prefix has $k$ changes and $d$ failed attempts to change the natural sign. Its active mass is $3^d/4^{k+d}$. At a leaf choose whether to include it in the event. An unreachable active leaf can only reduce the objective if included. The two possible decisions at an internal node are hold and attempt. Therefore

$$
\begin{aligned}
V(32,k,d)&=[\lambda 3^d/4^{k+d}-B_k]_+,\\
V(t,k,d)&=\max\{V(t+1,k,d),\,V(t+1,k+1,d)+V(t+1,k,d+1)\},\\
B&\ge 0.99\lambda - V(0,0,0).
\end{aligned}
$$

The final inequality holds after averaging tapes since $\lambda A-B$ is linear. Only the **average** active score has to reach 99%. [Direct evaluation](audit.py) uses the single slope $6552009322208992165888/1222410995890274027745$ for all four fixed or mixed 13/14 designs. Their entries are lower bounds at that slope. In particular 30 trials for 13 is a sufficient count. The first two rows use their own [optimized slopes](probe.json).

## What was optimized?

For each tree and accepted event let $a$ be active success, $b_j$ blind success at count $j$ and $c$ the indicator that the empty change word is accepted. Maximize a common lower bound $z$ over count weights and nonnegative $\lambda,\mu$, requiring for **every** such row

$$
z\le\sum_j w_j b_j+\lambda(0.99-a)+\mu(c-p_0).
$$

Use $\mu=0$ unless ordinary success is separately bounded above by $p_0$. With that bound, subtract $\mu$ from the leaf payoff before taking the positive part at $k=0$. The recursion finds a most violated row. The [rational solver](mix.py) adds it and repeats. At termination a mixture of generated trees attains $A\ge0.99$ and blind score at most $z$ for **every** count, and respects the passive limit where imposed. This establishes both directions for the enlarged tree game. See the [lower and upper witnesses](mix.json).

At 32 slots the optimal weights on 13 and 14 are $57869/114913$ and $57044/114913$. Both passive conventions give the same floor. With the same mixture on every independent preparation, $1-(1-z)^m$ is 94.52451% at 28 and 95.06410% at 29. This optimality covers uniform positions at a given count with fair blind signs and an event-only decision of any reversal. It leaves open more informative records, different schedules, and whether a physical device can implement the worst-case trees.

**A single exposed mode bit breaks the guarantee.** Have the device invert its type only if that bit says the successful writer is present. It then scores $1-p_0$ when commanded and $p_0$ under blind testing. Our [second calculation](audit.json) retains this failure. All these probabilities are conditional design results. No human or laboratory device was assumed to meet the 99% requirement.

Related methods include [controlled sensing](https://arxiv.org/abs/1205.0858) and [solving games by generating policies](https://www.cs.cmu.edu/~ggordon/nips03/nips03game.pdf). The specific port, event and adversary above define the result. Priority has not been assessed.
