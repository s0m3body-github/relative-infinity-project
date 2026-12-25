# Calibration words and the states needed to use them

**Relative Infinity™ · 25 December 2026 · [Findings](cost.md) · [Time and information](cost-time.md) · [Evidence](cost-runs.md)**

## The prediction contract

Take the [proved launch interval](writer-math.md) of the real, isolated Hamiltonian register and its specified target. The family has a known blank and **one constant gain** $w\in[0.99,1.01]$. Every writer has that population difference. Each completed contact advances the register by $20w$ degrees. The truth at stop $n$ is

$$
Y_w(n)={\bf1}\{\operatorname{dist}_{360}(20nw,4)<\beta\},
\qquad 10.41070<\beta<10.41078 .
$$

At equality the target's limiting speed is $1/6$, below the strict $1/4$ test. This mathematical label uses the limit. Waiting for the bodies to separate would fail there.

An ideal encoder sees the gain before writing. Its message selects the starting state of **one** deterministic machine. Only the repeated symbol W and one terminal stop query follow. The stop may be any $0\le n\le H$. There is no clock, second consultation of the message, implicit counter or knowledge of the stop in advance. The answer is read from the current state. Count reachable predictive states including initial states. No separate halting state is required. The table and physical encoder are separate resources.

Let $K(H)$ be the minimum message alphabet size and $M(H)$ the minimum common state count. Two gains with distinct stop strings need different messages since their inputs thereafter are identical. A string index conversely suffices. Two initialized prefixes need distinct states if a common continuation ending within both deadlines requires opposite bits. This is the [simulator contract](../../../../../simulator/predictive-states.md).

## A binary record that retains the winding count

On the lifted line, every open launch interval has length strictly between 20.2 and twice 19.8. The closed gap between successive intervals exceeds 20.2. The step lies between 19.8 and 20.2. Thus each complete passage produces **one run of one or two ones**, including when a sample hits an endpoint. There is at least one zero between runs. This property would need a new proof for a narrower arc, different step range or a different receiver.

There is a useful converse for **finite** records. The bit at zero starts inside the known central interval. Each changed bit advances to the next interval or gap. An unchanged bit stays in the same one, since skipping a whole intervening piece takes more than one step. The prefix therefore fixes the lifted piece containing every sample. Requiring $20nw$ to lie in these specific pieces is an intersection of intervals in gain. Each stop string occupies one connected set, possibly a singleton.

This gives an exact way to count the continuum messages without assuming that all cuts are distinct. At positive stops solve

$$
w=(360k+4\pm\beta)/(20n).
$$

Count each distinct entering cut (minus sign) once in $[0.99,1.01)$ and each distinct leaving cut (plus sign) once in $(0.99,1.01]$. Add one. At an entering cut the exact tie agrees with the side just below. At a leaving cut it agrees with the side just above. At a shared interior cut with both kinds the exact tie contributes its own string. The connected-set argument rules out any later return of a departed string. There are $O(n)$ cuts per stop, giving $K(H)=O(H^2)$. Keeping a message index and a count through $H$ gives $M(H)\le (H+1)K(H)$. This upper bound allows sharing to improve the finite count.

## Exact restricted experiment

Set $w/18=p/q$ in lowest terms with $q\le Q$, and $H=3Q$. Use all positive fractions in $[11/200,101/1800]$. For a fixed gain, $q$ writes advance through $p$ full turns. In the **cyclic** word of length $q$ there are exactly $p$ transitions from zero to one. A run crossing the seam counts once. If a smaller fundamental period divided $q$, the number of copies would divide both $p$ and $q$. Hence the period is $q$. Distinct slopes have different frequencies $p/q$ of run beginnings under every shift.

For completeness, two infinite words of periods $q$ and $q'$ agreeing on $q+q'$ consecutive letters must agree forever from there. For each of the first $q$ letters compare with the one $q'$ later. Equality follows from the second word. The first word repeats every $q$, so these comparisons establish period $q'$ everywhere in it. The two words now have a common period and agree for at least that period.

For every gain consider the first $q$ prefixes of lengths $0,\ldots,q-1$. Each has at least $2Q$ common future output positions with every other selected prefix, counting the query now. No two such outputs of length $2Q$ agree. Within a gain they start at different phases of a primitive word. Across gains they would imply equal frequencies. Thus even a machine with overlapping paths cannot merge any of these states. Separate cycles attain the bound. Writing $\mathcal F_Q$ for the catalogue,

$$
K_Q=|\mathcal F_Q|,\qquad M_Q=\sum_{p/q\in\mathcal F_Q}q .
$$

The [calculation](catalogue.py) also checks the physical bit rule, finds cycles from the finite words and compares the distinct continuations against that upper construction. A finite comparison tests the implementation. The counting argument applies to every nonempty catalogue.

## Why the orders match for the continuum

A short lattice count suffices. For $Q/2<q\le Q$ and $p/q$ in the fixed interval, the number of integer pairs before reduction is $cQ^2+O(Q)$ with $c>0$, by summing the interval widths at each denominator. Those divisible by $d$ in both entries number $c(Q/d)^2+O(Q/d+1)$. The union bound over $2\le d\le Q$ discards at most

$$
cQ^2\sum_{d=2}^\infty d^{-2}+O(Q\log Q).
$$

The sum is strictly below one by comparison with $\sum_{d\ge2}1/[d(d-1)]$. A positive fraction of the pairs remain. Each surviving denominator is greater than $Q/2$. Taking $Q=\lfloor H/3\rfloor$ makes this catalogue a subproblem at every sufficiently large horizon. Combined with the upper bounds this proves

$$
\boxed{K(H)=\Theta(H^2),\qquad M(H)=\Theta(H^3).}
$$

The respective fixed-length costs are $2\log_2H+O(1)$ and $3\log_2H+O(1)$ bits. The latter already includes whatever calibration information must persist. A predictor with an extra calibrated observation at every write solves a different problem. So does one producing only a single answer at a known horizon. Cubic state count alone implies no cubic runtime, physical volume or energy requirement.

## A report with uncertainty

For a fixed reported $\hat w$, the exact supplementary alphabet is the number of distinct stop strings in its allowed interval. If the correct supplement is unavailable and that number exceeds one, no amount of storage gives an exact guarantee. A band strictly crossing $k$ distinct single cuts here contains $k+1$ words. At an endpoint use the strict launch convention above.

At 108 writes the [14 outward cut brackets](observer-writer-window.json) are disjoint. The nearby exit at 91 and entry at 108 have respective positions

$$
a=(1804+\beta)/1820,\qquad b=(2164-\beta)/2160.
$$

In millionths of nominal gain, the half-gap $(b-a)/2$ is between 51.523148 and 51.563645. At the specified report 0.99698052 the **nearer** distance lies between 51.520000 and 51.563334. These are different questions. On the closed interval between these two particular cuts the two bits are both zero, including each exact endpoint. At 50 ppm the whole band lies inside. At 52 ppm both outer open pieces are reached.

For a **uniform** supplement over all reports, let $L$ be the largest number of words compatible with any one report. Number the gain cells in order. Even an encoder that does not know the report can send the cell index modulo $L$. Every report meets a consecutive block of at most $L$ cells. Equal residues cannot collide there. One report attaining $L$ proves necessity. This last result assumes an exact encoder with access to the true class. Perpetual availability of the coarse report after initialization would have to be charged too.

## Mathematical precedents

The prefix argument above uses a weaker length than the classical [Fine–Wilf periodicity theorem](https://cs.uwaterloo.ca/~shallit/Talks/wilf5.pdf). The finite deadline is related to [minimal cover automata](https://www.sciencedirect.com/science/article/pii/S0304397500002929), where behaviour beyond a finite length can be left unspecified. Here different messages select different starts sharing one transition system.

[Cassaigne and Frid](https://www.sciencedirect.com/science/article/pii/S0304397507002034) study cubic growth in arithmetical complexity. [Frid and Jamet, pp. 453–454](https://numdam.org/item/10.1051/ita/2014019.pdf) discuss cubic factor counts at fixed interval length and the fourth-order count with the full family of binary rotations. The exponent alone is familiar. Here the starting phase and arc are fixed, the slope is restricted, and we count **reachable incompatible continuations** under a common deadline. The mechanism enabling the lower bound is the one-run-per-passage inequality supplied by the physical apparatus. Priority and broader mathematical novelty remain open.
