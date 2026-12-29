# How many inputs must an observer check to rule out complete filtering?

[Study](README.md) · [Prediction](filter-plan.md) · [Construction](filters.py) · [Evidence](throughfilter.json)

A stored logical bit is sent to a gate on n lines. Each line can flip. At least m faults change the returned bit. For odd majority, $m=(n+1)/2$. The gate controls the next local operation, as in the [return experiment](proof.md). The bit being copied is fixed. Here the **joint** fault pattern is drawn afresh. Different physical assumptions about that draw can completely change the interpretation.

Take fifteen copies with single-line failure probability $1/16$. Suppose every combination of errors and non-errors on *any seven lines* has exactly the product probability. The complete fifteen-line law is still unknown.

| Allowed observation | Least chance of a wrong return | Independent model | Greatest chance |
|---|---:|---:|---:|
| Any one line | 0 | ≈0.000001005 | 15/128 |
| Any two lines | 0 | same | 15/1024 |
| Any seven lines | 0 | same | 6435/2147483648 |
| Any eight lines | 1/4294967296 | same | 6435/4294967296 |

The exact independent probability is $144855152747/144115188075855872$. The seven-line endpoints give **zero** and about **0.0000593 bits per vote** in the returned selector. Both endpoints allow genuinely unresolved microscopic events. The independent model gives about **0.0000215 bits**. Binary entropy is increasing on this range. These are example parameters with no hardware or neural calibration.

## Sharp low-error interval

Let $K$ count faults. Suppose any d distinct bits have the product Bernoulli law of parameter p. For $1\le d\le m\le n$ and $0<p\le1/n$,

$$
\boxed{\mathbf1_{d=m}p^m\ \le\ \Pr(K\ge m)\ \le\
\frac{\binom nd}{\binom md}p^d .}
$$

The upper bound follows by counting faulty d-sets. There are at least $\binom md$ on a failed vote and $\mathbb E\binom Kd=\binom nd p^d$. For $d=m$ a particular set of m faulty lines suffices. For smaller d the trivial lower bound is zero. These inequalities need no symmetry or rare-event assumption. The restrictions on p below ensure **attainment**.

For both endpoint constructions draw K and choose a uniform subset of K lines. Matching the first d binomial moments gives all required all-fault probabilities by symmetry. Inclusion-exclusion then fixes every mixed pattern on every inspected subset.

Write $b_j=\binom nj p^j$. For the upper endpoint put mass $w=b_d/\binom md$ at $L=m$. For the lower endpoint with $d=m$ put mass $w=p^m$ at $L=n$. In each case complete the law using only counts $0,\ldots,d-1$. The residual moments are $b_j(1-a_j)$ where $a_j=w\binom Lj/b_j$. We have $a_d=1$ and

$$
\frac{a_{j+1}}{a_j}=\frac{L-j}{(n-j)p}\ge1\qquad (j<d).
$$

Thus $1-a_j$ is nonnegative and decreasing. To get zero failures when $d<m$, take $w=0$, all $a_j=0$ and use counts $0,\ldots,d$.

For either truncation at h, invert the residual moments by expanding $\sum_{j=0}^h b_j(1-a_j)(z-1)^j$ in powers of z. The coefficient at k is

$$
\binom nk p^k \sum_{i=0}^{h-k}(-1)^i\binom{n-k}{i}p^i(1-a_{k+i}).
$$

The terms inside alternate with nonincreasing absolute values, since $(n-k-i)p/(i+1)\le1$. All masses are nonnegative. Evaluating at $z=1$ and restoring w gives total mass one. By construction the first d derivatives there match those of $(1-p+pz)^n$. These laws attain the endpoints. Mixing them fills the interval.

**Adverse case.** For $n=4,m=2,d=1,p=1/2$ zero failures would require at most one fault, but the expected count is two. The attempted safe histogram has a negative mass. The small-p sharpness claim cannot simply be extended to every p.

## What kind of quantum experiment would this be?

For any such joint law $P$ a device could prepare $\sum_z\sqrt{P(z)}|z\rangle$ and measure in the computational basis. A deterministic reversible vote followed by reading the vote register gives the same vote probabilities. This use of ordinary quantum theory specifies the probabilities. Treating the outcome as genuinely open given the prior world is another assumption. The subset comparison covers joint **classical error readings in the declared basis**, without arbitrary coherent inspection. A correlated classical sampler produces the same records. Preparing this joint state, recording the vote and resetting the apparatus have costs outside this bound.

The mathematical setting is the discrete moment problem and limited independence. Compare [Peled, Yadin and Yehudayoff](https://arxiv.org/abs/0801.0059) for the all-ones event and [work on exact extremal probabilities](https://arxiv.org/abs/2407.18688). The argument here supplies explicit witnesses for the stated threshold regime. We make no priority claim.

**Consequence for the brain–chip comparison.** A logical filter with zero escape contributes zero for any number of independent copies. A fixed positive escape probability can contribute arbitrarily many joint bits across enough independent devices. Forcing every collection of imperfect processors below a brain would require additional, independently justified constraints on which returns belong to one system. An additive count alone cannot guarantee it.
