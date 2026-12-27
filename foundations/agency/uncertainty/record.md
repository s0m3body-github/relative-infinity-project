# How long can a closed machine imitate a fresh source?

[Question](README.md) · [Plan](protocol.md) · [Streaming detector](recurrence.py) · [Exact counts](recurrence.json)

The classical rival has at most $K$ complete dynamical states, a deterministic successor and a fixed binary reading of each state. A physical state includes every degree of freedom that can later change a reading. No driving signal, independent clock input, changing decoder or disturbance from the read is allowed. The map and initial state are unknown. Measure one bit per transition.

## Exact test for one observer

Every word of length at most $K$ is possible. Write a longer word as $x_0,\ldots,x_{K+m-1}$. It can be produced **if and only if** its last $m$ bits also occur starting at some position $0\le i<K$. Overlaps count.

* By the time the machine visits state number $K$ along the trajectory (indexing from zero), it must be on a cycle. Its current state has appeared at some earlier $i$. The entire common future agrees.
* Conversely take a chain of $K$ states labelled by the initial $K$ bits. Set the successor of its last state to $i$. The observed equality is exactly the required lag $K-i$ for all remaining bits, even when the comparison overlaps itself.

For example, `10000` admits a two-state transient followed by a fixed point. With a reversible update on a finite state space the orbit must repeat from the beginning. In that case retain only lags $p\le K$ with $x_j=x_{j-p}$ for every $j\ge p$. This distinction matters when a reset is irreversible.

The [listener](recurrence.py) keeps the last $K$ readings, a mask of allowed lags and a startup mask. Once full, a disagreement at lag $p$ deletes that lag permanently. An empty mask is a conclusive exclusion under the assumptions. The implementation uses three $K$-bit registers plus working space. The startup mask could instead be a saturating counter. No inspection of the generator is needed.

This is also expensive for the observer. For an exact deterministic detector required to work at every deadline, consider all primitive binary words $w$ of length $K$ (each has least cyclic period $K$). After prefix $w$, continuation $ww$ is possible. After any other length-$K$ prefix $v$, that same continuation would force a period $p\le K$ on $ww$ and thus invariance of $w$ under rotation by $p$. Only $p=K$ survives, forcing $v=w$. The internal states after the primitive prefixes must all differ. At most $\sum_{j\le K/2}2^j$ words are nonprimitive. The observer therefore needs at least $K-o(1)$ bits asymptotically. A bound of $b$ bits **in the generator** allows $K=2^b$.

## How often does a fresh record pass?

Assume fair independent readings. For every candidate earlier start, all $m$ required equalities hold with probability $2^{-m}$. At lag $p$, specifying the first $p$ bits fixes the rest of the compared substring. With $r=\max(0,K-m+1)$,

$$
\frac{r}{2^m+r-1}\le P(\text{compatible})\le\min(1,K2^{-m}).
$$

For the lower bound count matches among the $r$ earlier starts wholly outside the suffix. Each pair of earlier words coincides with probability $2^{-m}$ even if they overlap. The independent random suffix then equals their common value with probability $2^{-m}$. For the match count $J$, apply $P(J>0)\ge (EJ)^2/E[J^2]$ when $r>0$. Thus fixed detection power strictly between zero and one requires $K+\log_2 K+O(1)$ readings at large $K$.

| Cap $K$ | First length with at least 99% detection | Compatible per million just before | At that length |
|---:|---:|---:|---:|
| 1 | 8 | 15,625 | 7,812 |
| 16 | 27 | 14,243 | 7,132 |
| 128 | 142 | 15,343 | 7,699 |
| 1,024 | 1,041 | 15,483 | 7,771 |

Rates are rounded down. The comparison uses integers. For $K=16$, precisely 957,282 of 134,217,728 length-27 words remain possible. These are probabilities under the fair alternative. They give no posterior probability for a deterministic universe.

### Counting with overlaps

Reverse the word and fix its initial length-$m$ template. For an extension of length $j$, the number $A_j$ ending with a copy of that template is 1 at zero, the indicator of self-overlap at shift $j$ for $0<j<m$, and $2^{j-m}$ for $j\ge m$. Let $B_j$ count extensions whose first return is at $j>0$. Splitting at that first return gives $A(z)=1+B(z)A(z)$. Avoiding all returns through $K$ has generating function

$$
\frac{1-B(z)}{1-2z}=\frac1{(1-2z)A(z)}.
$$

The denominator is a degree-at-most-$m$ polynomial. Count by integer series inversion, grouping templates by their overlap pattern. Subtract the avoiding count from $2^K$ for each template and sum. See [Guibas and Odlyzko on string overlaps](https://www.sciencedirect.com/science/article/pii/0097316581900054) for the pattern-counting precedent. A separate prefix automaton and direct generation of small machines check this use of the method.

**Failure control.** $K$ zeroes followed by one excludes this class. One extra clock state permits it. One wrong read of an always-zero source also permits it. A large hidden deterministic source could pass the same statistical tests for freshness as a genuinely stochastic one. Certifying the cap and the sensor is the harder physical experiment.
