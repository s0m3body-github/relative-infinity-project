# Can local quantum storage substitute for a missing joint measurement?

[Question](README.md) · [One-flight limit](decisions.md) · [Forecast](cut-plan.md) · [Initial sweep](cut-first.json) · [Integer certificates](optimal.json)

## The constraint across a fixed cut

Keep all flights coherent. Permit arbitrary processing within each side of a fixed division, two-way classical messages and no external entangled assistance. Each side contains an odd number of critical qubits per flight. The local restrictions of $P,Q$ anticommute. Diagonalize one, then let the other identify its two eigenspaces. This represents the restrictions as $Z,X$ on one qubit per side tensored with identity. Local basis choices absorb the signs. Each joint sign sector thus corresponds to a Bell projector times identity on spectators. Average any proposed effect over the mixed spectators.

Every allowed two-outcome measurement has an acceptance effect $E$ with $0\le E\le I$ and $0\le E^\Gamma\le I$, since each effect is a sum or limit of positive product effects and transposition on one side preserves positivity on those terms. This is a relaxation to positive partial transpose (PPT). Average over conjugation by the commuting Pauli products separately in each flight. They are products across the cut, leave both states fixed and remove off-diagonals between joint sectors. In sign order $++,+-,-+,--$, transposition changes the sign of the $PQ$ term. Its action on the four diagonal entries is

$$
T=\frac12\begin{pmatrix}
1&1&1&-1\\1&1&-1&1\\1&-1&1&1\\-1&1&1&1
\end{pmatrix}.
$$

With $n$ copies both the effect vector $x$ and $T^{\otimes n}x$ must lie in the unit cube. These necessary inequalities allow more freedom than a specified protocol. Finding a matching attainable lower bound closes the question.

## Independent errors at 1%

At four flights no likelihood ratio ties. The unique optimum accepts all short positives and additionally one short negative with the other three outcomes $++$. The latter terms alone give $-1/4$ on the transposed row $(++ ,++ ,-- ,--)$, and $-1/2$ on the row with four $--$. The first test incorrectly took the former for the **minimum**. The unrestricted decision is impossible across this division. How much must it lose?

Average $x$ over permutations and independently swapping $-+$ with $--$ in each position. These operations preserve the objective and permute the output rows of the transpose map (the latter swap exchanges its first two rows). Input cells count $i$ occurrences of $++$, $j$ of $+-$ and $k$ of either negative. Output cells count $r$ short positives, $s$ occurrences of $-+$ and $t$ of $--$. Both triples sum to $n$. Define

$$
K_{rst,ijk}=[X^iY^jZ^k]\,(X+Y)^r(X-Y+2Z)^s(-X+Y+2Z)^t,\qquad B=K/2^n .
$$

This gives the compressed transpose $Bx$. [Full matrices through four flights](cut.py) check every column. Let $z=100^{90}$ and $(h,m,l)=z(H,M,L)$ from the [likelihoods](decisions.md). Up to positive scale and an additive constant the objective is $V\cdot x$ with

$$
V_{ijk}=\binom ni\binom{n-i}j2^k(h^i m^j l^k-z^n).
$$

The short decision $x^*$ accepts at $i+j$ positives if $(1+a)^{i+j}L^k>1$. Its transform $Bx^*$ is binary with that same rule at $r$ positives.

**How to verify the upper bound.** For each stored integer vector `weight` set $y=z^n\,\mathrm{weight}/2^{52}$. In both arrays below the componentwise sign agrees with the associated binary decision (zero is allowed).

$$
(2Bx^*-1)y\ge0,\qquad (2x^*-1)(V-B^\top y)\ge0 .
$$

Hence $V\cdot x=y\cdot Bx+(V-B^\top y)\cdot x$ is maximized at $x^*$ even if the two cube constraints could be optimized independently. The stored weights already have their output signs by construction. [The verifier](optimal.py) multiplies the second check by $2^{52+n}$ and compares integers. Linear programming suggests weights. Its rounding, optimality and floating residuals have no role in the sign test. The [first optimization](cut-first.json) left slack as large as $2.35\times10^{-15}$ in an upper bound. The [second calculation](optimal.json) certifies equality to the attainable short decision separately at horizons 1 through 16. The masks and weights are in `compositions(n)` order, first index ascending then second index ascending. No extrapolation to all horizons or other noise levels is implied.

## A case where coherent storage does help

Set $p=r=1$ in the [common-error control](decisions.md). Reuse gives one uniformly chosen Bell label repeated on all flights, renewal gives independent uniform labels. With one-flight separable measurements and classical storage the first outcome has identical laws. Conditioned on any earlier records the one-flight likelihood ratio is at most two, by the product-effect bound for each of the four possible labels and convexity. The transcript ratio is at most $2^{n-1}$. Accepting when all $P$ signs coincide reaches the corresponding success ceiling $1-2^{-n}$.

For a quantum memory let $d=2^n$. The partial transpose of the common state has eigenvalues of the form

$$
\frac{1}{4d}\sum_{i=1}^{4}(-1)^{n_i},\qquad \sum_i n_i=n ,
$$

since each row of $T$ negates exactly one label. Relative to the uniform state its largest eigenvalue is $b=d$ for even $n$ and $b=d/2$ for odd $n$. Thus $\operatorname{tr}(E\rho_{\rm common})\le b\operatorname{tr}(E\rho_{\rm uniform})$ by positivity of $E^\Gamma$. Any accept probability bounded this way yields accuracy at most $1-1/(2b)$.

Measure adjacent $P_jP_{j+1}$ and, for even $n$, also $\prod_j Q_j$. Their **local** restrictions commute because every included short pair overlaps the long product twice on every critical site. Even separate sites with storage can measure these products and compare classical outcomes. All checks pass under the common state. The independent linear constraints pass with probability $1/b$ under renewal. This attains the upper bound for every $n\ge1$. [Enumeration](cut-first.json) checks the first eight horizons. The common-error branch was added after the forecast about independent errors.

| Four flights | Accuracy |
|---|---:|
| Fresh complete errors on every flight, unrestricted | 50% |
| Common error, fixed odd cut, classical storage | 93.75% |
| Common error, fixed odd cut, coherent storage | 96.875% |
| Common error, paired laboratories or unrestricted | 99.21875% |

The sources and channel correlations must be specified jointly. Uniform marginals cannot tell these experiments apart. This example compares the permitted storage and operations. It does not exclude prepared classical records for a fixed choice of observation.
