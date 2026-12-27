# Can less quantum memory cost more total memory?

[Overview](README.md) · [Receiver](apparatus.md) · [First prediction](bridge-plan.md) · [Cut forecast](cost-plan.md) · [Sector forecast](sectors-plan.md) · [Evidence](runs.md)

## A precise memory contract

Split a train of $n$ released flights after flight $j$. Reproduce its **entire joint density operator** on demand, including unused outputs. On the first side prepare the past together with the memory. On the other side use the memory and fresh independent supplies to prepare the remaining flights. Allow arbitrary processing separately within each side. All correlations across the cut must pass through the memory. An uncharged shared seed, outside clock carrying a trial label or shared entangled supply would change the problem.

The memory has mutually distinguishable classical settings. Setting $a$ allows a quantum system of dimension $d_a$ with no coherence between settings. Bound the largest dimension by $k$. Charge the total capacity $C=\sum_a d_a$, the number of perfectly distinguishable states of this direct sum. This permits different hardware sizes on different branches. A fixed-size quantum register with unused slots in every setting may cost more. Neither measure counts the energy of preparing the system.

**Result for a cut with at least two flights left.** Use only common marks, with residual visibility $x=\lambda\in[0,1]$. Let $r$ be the positive root of $1-r-r^2-r^3=0$, approximately 0.543689. Each entry is the *minimum* total capacity. A dash means exact simulation is impossible even with any finite number of the allowed sectors.

| Visibility | Classical only | At most two levels | At most three levels | At most four levels |
|---|---:|---:|---:|---:|
| $0$ | 4 | 4 | 4 | 4 |
| $0<x\le\sqrt2-1$ | — | 12 | 8 | 4 |
| $\sqrt2-1<x\le r$ | — | — | 8 | 4 |
| $r<x\le1/\sqrt3$ | — | — | 9 | 4 |
| $1/\sqrt3<x\le1/\sqrt2$ | — | — | 12 | 4 |
| $1/\sqrt2<x\le1$ | — | — | — | 4 |

For the earlier $x=(15/16)^d$ contacts a three-level limit costs 12 states at depths 6–8, nine at depth 9 and eight from depth 10. Two levels first suffice at depth 14 and require 12 states. With no coherent dimension restriction four states always suffice. At **any** strictly positive visibility the only way to stay within four total states is a single coherent four-level sector. The discontinuity at zero is for exact state reproduction. Finite resolution needs a separate analysis.

## Reducing the train to one edge

Use the [decoded bits](apparatus.md) at flight $i$ and call the simultaneous signs of $Z_u Z_v$ and $X_u X_v$ respectively $D_i,T_i$. Sometimes use their bits $d_i,t_i$ with sign $(-1)^{d_i},(-1)^{t_i}$. Common phase errors multiply a local term by $D_i$. Begin each site except the last in $|++\rangle$, apply its common dephasing, and put $I/4$ on the last. Apply two controlled phase gates on every edge, one per chain. This representation follows by expanding the two Hadamard paths and tracing the final controls. Diagonal errors commute with those gates.

Undo all edges except $(j,j+1)$ locally on their respective sides. Everything outside the remaining edge is a product with it and can be discarded or supplied independently. If both endpoints were prepared in $|++\rangle$, the two-site phase in the computational basis is
$$
(-1)^{u u'+v v'}=(-1)^{u d'+d u'+d d'}.
$$
Changing to the local $D,T$ eigenbasis therefore enforces $t=d'$ and $t'=d$ with phase $(-1)^{d d'}$. Swap the two label bits on the right, and cancel the known sign locally. The two independent common phase errors now damp coherence by $x$ for each different bit. The edge state is
$$
\rho_x=\frac14\sum_{a,b=0}^3 G_{ab}|aa\rangle\langle bb|,\qquad
G_{ab}=x^{\operatorname{dist}_{H}(a,b)},\quad G_{aa}=1.
$$
Here $a,b$ are two-bit labels and distance counts differing bits. Both sides can read the same uniformly distributed label. The partial transpose contains opposite eigenvalues $\pm G_{ab}/4$ for each unordered pair. Thus any $x>0$ leaves interflight entanglement. [Numerical reductions](cost.json) independently undo the local gates on every cut of trains of two to five flights.

**Terminal exception.** If the right side is just the final flight, that site was mixed. It acts as a classical control. At $x=0$ the two values of its parity suffice. The left input is invariant under flipping both X signs together, so only their relative sign survives. At $x>0$ the four occupations generally prepare different states on the left. The four-level table above applies only to the nonterminal edge. The rank-two result below describes the $D,T$ record at that final cut, without asserting a two-state cost for every observable there.

## A causal relay with only two classical bits

For the unmodified train the sign law is simple. Draw $D_1,\ldots,D_{n+1}$ independently and fairly, with $D_0=+1$. Then
$$
T_i=D_{i-1}D_{i+1},\qquad 1\le i\le n.
$$
The path checks give this rule up to $n-1$. The last unresolved bit is uniform because the last site was mixed. The marks commute with both local readings. These probabilities hold for all common visibilities. At a nonterminal cut either side can recover $D_j,D_{j+1}$ by its own reading. The remaining records are conditionally independent given them. With only one flight left the future reveals just $D_{j+1}$ of this pair. The probability matrix across the cut has ranks four and two respectively. [The first sweep](bridge.json) incorrectly required four even at two flights. Its density matrices agreed. The rank assertion failed and is retained.

At $x=0$ the state is diagonal in the product of those local bases. Indeed dephasing kills coherence between distinct $D$ words and the path determines the $T$ bits except for the uniform terminal bit. A stationary emitter can hold two signs, draw the next, emit the simultaneous eigenstate with the two required signs and shift the register. Within each flight this is a Bell state in the decoded labels. The classical memory replaces the connection between flights only. This explains why a receiver performing a joint measurement **between** flights can still score 85.355% with that emitter. It also supplies a causal two-bit construction valid for arbitrary finite lengths. For the last cut at zero, drawing the final unused sign on the right suffices.

## Why total capacity equals a support cost

Resolve the transmitted classical setting. Each subnormalized output is positive and the sum has support in the span of $|aa\rangle$. Positivity forces the same support for every summand. It has a positive semidefinite coefficient block $G^{(i)}$. If that block has $m$ nonzero diagonal entries, the right side must be able to recover each of those $m$ labels perfectly given the corresponding left-side reading. Their conditional memory states within the sector have mutually orthogonal supports. Thus $d_i\ge m$.

Conversely, given such blocks adding to $G$, choose sector $i$ with probability $\operatorname{tr}G^{(i)}/4$. Prepare its normalized correlated state on the past label and an $m$-level carrier. Expand the carrier on the receiving side into the corresponding basis labels. Restore the other sites and local gates. This attains the sum of block support sizes, including when a block itself is mixed. A rank-one decomposition within a sector does not need a further transmitted flag.

The smallest admissible $k$ alone is the Schmidt number of this state. Every pure vector in a decomposition has the form $\sum_a v_a|aa\rangle$, with Schmidt rank equal to its support size. Positive blocks can be split into pure terms on those same labels. The total capacity question additionally charges the sector labels. It differs from counting rank-one summands.

## Proof of the table

Take $0<x<1$ and draw the labels as the four vertices of a square. Adjacent correlations are $x$, opposite ones $x^2$. Every edge of the complete graph needs coverage. Equal and contained supports can be merged, and singletons folded into incident blocks. With only pairs all six pairs are necessary. Their off-diagonal magnitudes are bounded by half their combined diagonal budget. This requires $2x+x^2\le1$. Conversely give each pair block its off-diagonal on both diagonal positions and distribute the remaining slack equally on the three incident edges. This proves the 12-state column.

For triples, first permit all four triangles. Average a feasible decomposition over the square symmetries, merging into one block per missing corner. We can take real parts. On one triangle ordered by its right angle first, the block is forced to be
$$
\begin{pmatrix}
1-2b&x/2&x/2\\
x/2&b&x^2/2\\
x/2&x^2/2&b
\end{pmatrix}.
$$
Positivity requires $b\ge x^2/2$ and $(1-2b)(b+x^2/2)\ge x^2/2$. Taking $b=x^2/2$ works through $2x^2=1$. Above that point the left side decreases throughout the allowed range and already fails at its lower endpoint. This proves the coherent dimension limit and supplies 12 states where necessary.

**What if one triangle is missing?** Any cover costing less than 12 with triples allowed fits inside three triangles. Restrict to the three vertices of a missing triangle. Every contributing block there is on at most two vertices. Changing off-diagonals to minus their absolute value preserves positivity for each pair. The sum has diagonal one and off-diagonals at most $-x,-x,-x^2$. Testing it on the nonnegative vector $(2x,1,1)$ requires $3x^2\le1$. Conversely on these three labels put the two adjacent entries $x$ into pair blocks with diagonals $(1/2,1-x^2)$ and the opposite entry $x^2$ into a block with both diagonals $x^2$. These are positive for $3x^2\le1$. In each Gram representation extend to the fourth vertex by coefficients $(-x^2,x,x)$ on the first three. Distribute the residual fourth diagonal $(1-x^2)^2$ across the blocks. This gives three triples costing nine.

**Can eight states suffice?** A smaller cover is impossible. Eight forces two triangles and the one pair they miss. Let the missed pair be $i,j$. Its block must supply the entire entry $G_{ij}$. Eliminate the other two labels from $G$ by the Schur complement, leaving equal diagonals $h$ and off-diagonal $t$. A positive pair block below that residual can be averaged under the interchange of its ends. Its equal diagonals must be at least $G_{ij}$. It fits exactly when $2G_{ij}\le h+t$, by testing the symmetric direction. Taking both diagonals equal to $G_{ij}$ then works. After subtraction the two pivots are orthogonal. Eliminate each separately and split the remaining positive two-vertex residual between the triangles.

* For adjacent ends $(h,t)=(1-x^2)(1,x)$. The condition becomes $1-x-x^2-x^3\ge0$.
* For opposite ends $(h,t)=(1-x^2)(1,-x^2)/(1+x^2)$. This requires $1-4x^2-x^4\ge0$, the stricter condition.

The inclusion-minimal covers have total sizes 8, 9 or 12, as also checked by [exhaustion](sectors.json). At $x=1$ the rank-one matrix has full support. At $x=0$ four singleton sectors suffice. Perfect label agreement always requires at least four total states.

[Exact rational constructions](sectors.py) check every entry, support size and positive pivot, including the two candidate pair geometries. The tests bracket all five switches separately to 90 binary places. Endpoint inclusion and the continuous lower bounds follow algebraically.

## Relation to previous work and open question

The definitions draw on [Terhal and Horodecki on Schmidt number](https://arxiv.org/abs/quant-ph/9911117) and [Bisio et al. on the memory cost of protocols](https://arxiv.org/abs/1112.3853). The largest-block problem uses established [multilevel coherence tests](https://arxiv.org/abs/1707.05282). In square order $G$ is circulant. The [state exclusion criterion of Johnston, Russo and Sikora](https://arxiv.org/abs/2311.17047) also gives the three-level threshold from the square roots of its eigenvalues $1+x,1-x,\sqrt{1-x^2},\sqrt{1-x^2}$. Compare [factor width rank](https://arxiv.org/abs/2405.11556), which counts rank-one terms under a support constraint. Our objective sums support sizes of positive blocks with a charged physical sector. Priority has not been established.

The optimum across a single prescribed cut need not be simultaneously attainable across **all** cuts by the same repeated interaction. The two-bit classical endpoint and the original pair of coherent controls do have sequential constructions. Whether the intermediate tradeoffs can be maintained throughout one continuous train remains open.
