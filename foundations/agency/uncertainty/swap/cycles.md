# When one loop is best

[Overview](README.md) · [Hardware plan](cycle-plan.md) · [Generalization plan](beyond-plan.md) · [Binary computation](cycle.json) · [General records](alignment.json)

Imagine giving each of three detectors a new source. Sending each object to the next position compares all three in one loop. With six detectors one could instead make three separate exchanges. Here the number of contacts, ability to store histories and cost of routing must be distinguished. This section counts readings at fixed hardware and then varies the hardware. It allows known permutations and a joint mathematical decoder.

## A finite result for arbitrary classical histories

Take $m$ independent copies of a pair of finite records $(x,y)$ with a common, known joint law $J$. A record can itself be an entire history, have a different alphabet from the other, or include missing symbols. Compare two explanations of the observed matching, using one specified permutation $\pi$.
$$
P(x,y)=\prod_i J(x_i,y_i),\qquad Q_\pi(x,y)=\prod_i J(x_i,y_{\pi(i)}).
$$
We choose the wiring before observing either record. The optimal error under equal priors is
$$
E_\pi=\tfrac12\sum_{x,y}\min(P,Q_\pi).
$$
This is also the minimax error. Relabelling the two lists interchanges the hypotheses. For example take an involution $s$ reversing each cycle, $s\pi s=\pi^{-1}$. Map each $x_i$ to $x_{s(i)}$ and each $y_i$ to $y_{\pi s(i)}$. An unbiased tie gives equal risks.

**Result.** Merging two disjoint cycles strictly decreases this error whenever $J$ is dependent. A single cycle therefore minimizes the error at fixed $m$. If the records are independent within each unit then every wiring has risk one half. This holds for repeated uses within a record without a Markov assumption. Independence **across** units is essential.

**Derivation.** For positive $p,q$,
$$
\min(p,q)=\sqrt{pq}\exp(-|\log p-\log q|/2)
=\int_{\mathbb R}p^{1/2+it}q^{1/2-it}\frac{dt}{2\pi(t^2+1/4)}.
$$
The second equality follows by Fourier inversion of $\exp(-|x|/2)$, integrating the two exponential tails. Set each power of a zero probability to zero. Write $Z_t(x,y)=J(x,y)^{1/2+it}$ entry by entry and $G_t=Z_t Z_t^\dagger$. Summing first over $y$ produces a factor of $G_t$ for each edge between the corresponding $x$ indices. Closing a cycle takes the trace. Thus with cycle lengths $l_i$,
$$
2E_\pi=\int_{\mathbb R}\prod_i \operatorname{tr}(G_t^{l_i})\frac{dt}{2\pi(t^2+1/4)}.
$$
The matrix is positive semidefinite with trace one. At every frequency the change in the integrand when replacing lengths $h,k$ by $h+k$ removes the positive cross terms
$$
\operatorname{tr}(G_t^h)\operatorname{tr}(G_t^k)-\operatorname{tr}(G_t^{h+k})
=\sum_{i\ne j}\lambda_i^h\lambda_j^k\ge0.
$$
At zero frequency the entrywise square root of $J$ has rank one exactly at independence. Otherwise the decrease is strict on a neighbourhood by continuity. The same integral shows a single cycle's risk is nonincreasing with its length. The conclusion compares error probabilities, without assigning a transportation cost or implementing the optimal likelihood calculation in matter.

**Relation to existing mathematics.** [Cullina, Mittal and Kiyavash, *Fundamental Limits of Database Alignment*, especially Lemmas 1 and 2](https://arxiv.org/pdf/1805.03829) give the cycle factorization of matching generating functions and a square-root bound for confusion. Here integrating the complex powers recovers the exact two-assignment overlap and orders the wirings. This is a derivation for this protocol. We have not established mathematical priority. Quantum collective measurements, unequal priors and recovery of an unknown permutation are different problems.

**Checks.** [Direct enumeration](alignment.py) takes the minimum of the two integer masses at every record and verifies the tied and untied contributions under both assignments. There are 255 nonempty binary weight tables with entries 0 to 3, plus 24 indexed nonbinary fixtures, with alphabet sizes up to three. Every cycle type through six sites was tested. Over 101,850,492 raw records the [study](alignment_study.py) checked 24,831 cycle merges across 7,812 comparisons. The 64 independent fixtures had no advantage. For the nonbinary fixtures the nonzero weights are powers of four. The logarithmic frequencies reduce to integers in $\theta=t\log4$. The needed Fourier coefficient for exponent $k$ is $2^{-|k|}$, furnished by the periodic kernel $(3/4)/(5/4-\cos\theta)$. The 128-point spectral check agreed to $6.67\times10^{-16}$ in these runs. This floating comparison is a diagnostic. The finite risks come from the integer sums.

## Fixed hardware and repeated visits

Keep the [binary source and detector alternatives](cross.md) but use the same physical modes throughout. Each carrier is perfect with probability $w=2v-1$ and otherwise succeeds independently with probability one half. For a permanent draw of each mode, read each unit $n$ times, rewire once, then read each $n$ times again. This costs $2mn$ readings. The modes and unused half-pass draws can all be prepared before the experiment.

For any duration the two hypotheses have a common component. Every cycle can receive only perfect or only half-pass units. Its independent probability is $w^l+(1-w)^l$. Thus
$$
E_\pi(n)\ \ge\ \tfrac12\prod_i[w^{l_i}+(1-w)^{l_i}].
$$
In the limit a half-pass register is identified by its first failure almost surely. When the modes are known at both ends, the two predicted assignments coincide exactly on this common component, giving equality. With two units per side and $v=0.64$ the floor is **0.2984**, however long we wait. Even dozens of apparently independent trials on such hardware can mislead.

### Integer calculation

Keep the flag that a half record passed every time. Conditional on at least one failure every such word has the same probability and excludes a perfect mode. Thus the flag is sufficient. For $w=A/(A+B)$ and $s=2^n$ the unnormalized joint table and its total are
$$
J_*=\begin{pmatrix}B(s-1)^2&B(s-1)\\ B(s-1)&As^2+B\end{pmatrix},
\qquad d=(A+B)s^2.
$$
The log likelihood ratio is $\log(u/v_*)$ times the difference in counts of paired all-pass flags, where $u=J_{*00}J_{*11}$ and $v_*=J_{*01}J_{*10}$. Fix the orientation with positive score favouring the true matching. The score polynomial for one cycle of length $l$ is the trace of the $l$th power of a two-by-two matrix with entries $\sum_y J_*(x,y)z^{(x-x')y}$ indexed by $x',x$. Its trace is $d$ and determinant $u(1-z)+v_*(1-z^{-1})$. Hence
$$
T_0=2,\quad T_1=d,\qquad
T_l=dT_{l-1}+[u(z-1)+v_*(z^{-1}-1)]T_{l-2}.
$$
Multiply polynomials for independent cycles. Sum the coefficients of strictly negative **powers**, add half the central mass and divide by $d^m$. All masses are nonnegative. [Calculation](cycle.py) · [Independent full-word checks](cycle_study.py)

| Single-contact mean | Minimum units per side even with unlimited time, one cycle | Fewest readings, one cycle | Fewest readings, disjoint pairs |
|---:|---:|---:|---:|
| 0.60 | 18 | 192 | 208 |
| 0.64 | 12 | 136 | 156 |
| 0.66 | 11 | 120 | 144 |
| 0.68 | 9 | 104 | 128 |
| 0.70 | 8 | 96 | 120 |
| 0.75 | 7 | 88 | 108 |
| 0.90 | 18 | 156 | 176 |

The target is both errors at most 1%. At 0.64 the cheapest single cycle uses 17 units on each side and four readings per half, giving 0.00822280. With sixteen at the same duration it misses at 0.01027423. The best pairwise design uses 26 units per side with three readings per half. At 0.66 two single-cycle designs tie, 12 units with five visits per half and 15 with four. Performance worsens toward either pure-mode endpoint because there is less variation between units.

We searched up to 256 units and 32 visits per half, stopping the scan for a given duration after finding both first successful sizes. Larger counts at the same duration cost more. The floor bounds the cost of more than 32 visits and even a single visit per half past 256 units costs at least 514. The reduction verifies both bounds exceed each listed optimum. The [archive](cycle.json) includes 1,439,536 complete short records and 75,964 cycle-type checks at selected durations through twenty units. These optima assume equal durations, constant modes and a single fixed rewire. Unknown spatial drift can defeat the conclusion for a physical apparatus, as the [ring example](drift.md) shows.
