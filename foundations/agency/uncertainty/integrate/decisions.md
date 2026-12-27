# When an extra observation changes the answer

[Overview](README.md) · [Source and rank bound](../witness/choices.md) · [Local meters](meter.py) · [Exact counts](decision.json) · [Coherent storage](cuts.md)

## Two states, four laboratories

For the specific 310-bit source with three-body protection, propagate each of the 256 possible parity products left by the first 304 independent signs. Average over the last six controls. [The reconstruction](meter.json) leaves only $I,P,Q,PQ$ with positive signs. Write $L_i$ for a final logical spin and $e_i$ for the last effective emission on its trajectory. With earlier single-qubit products $R_i$ of lengths 26, 19, 14 and 23 the restrictions are

$$
P_i=Z_{L_i}Y_{e_i},\qquad Q_i=X_{L_i}X_{e_i}R_i,\qquad P_iQ_i=Y_{L_i}Z_{e_i}R_i .
$$

The products $P,Q$ run over all four sites. Every remaining qubit is a spectator. With $D=2^{316}$ the states are $I/D$ under renewal and $(I+P+Q+PQ)/D$ under reuse. This uses fresh mixed inputs, no sign reference, no intercepted path and coherent storage of the addresses. The [original resource result](../witness/choices.md) concerns equality on all allowed marginals. The present task concerns discrimination of this one known rival.

Each local pair of operators commutes by two sign changes. The two states are diagonal in a common product basis across the four laboratories. A local joint measurement on each pair, the earlier single-qubit measurements and multiplying reported signs realize their joint sufficient statistic. Local eigenvectors within each pair can be entangled. Losing one critical qubit removes every nonidentity term. Local accessibility of both readings and distinguishability of reduced states answer different questions.

## Noise, grouping and the single-flight limit

Each independent replacement damps a nonidentity Pauli letter by $1-p$. Set $a=(1-p)^8$ and $c=(1-p)^{90}$. The three coefficients in order become $a,c,c$. In the order $++,+-,-+,--$ for $P,Q$, renewal has probability $1/4$ per outcome. Reuse divided by renewal has likelihood ratios

$$
H=1+a+2c,\quad M=1+a-2c,\quad L=1-a,\quad L.
$$

Accept reuse for ratio above one. Summing the larger masses under equal priors gives

$$
S_P=\tfrac12+a/4,\qquad S_{PQ}=\tfrac12+\max(a/4,a/8+c/4).
$$

The crossing occurs at $p=1-2^{-1/82}$, about 0.84174%. Above it the answer uses $P$ alone for this one question. At $p=0$ the two scores are 75% and 87.5%.

Partition the eight sites where the two products anticommute letter by letter. Other qubits can be placed anywhere. Every block with even count admits local simultaneous diagonalization. If some block has odd count, both sides of that cut have three anticommuting Hermitian Pauli restrictions, absorbing signs into one side. Their three means in any normalized positive operator have Euclidean length at most one since any unit linear combination squares to identity. For a product effect the signed change divided by its renewal mass is a bilinear form with diagonal entries $a,c,c$. Its magnitude is at most $a$. The inequality survives summation into any separable effect across the cut. Allow local ancillas and classical communication, with no supplied cross-cut entanglement.

For an outcome with renewal mass $t$ and change $d$, the two conditional probabilities $t\pm d/a$ following the two short readings simulate that outcome exactly under both hypotheses. They are nonnegative and sum to one over outcomes. At $a=0$ the states coincide. Consequently a single-flight separable instrument with classical output, even chosen adaptively on each fresh flight, can do no better than recording the short readings. Among [4,140 partitions](meter.json), 379 have all blocks even and 3,761 have an odd block. This counts arbitrary lab groupings of the eight only. Quantum storage across flights requires a [separate argument](cuts.md).

## A criterion for any number of independent flights

For fixed source type and independent preparations, the full and short likelihoods are products. Given $j$ short positives among $n$, the extreme refined ratios are $M^j L^{n-j}$ and $H^j L^{n-j}$. A strict improvement occurs exactly when, for some $j$,

$$
M^j L^{n-j}<1<H^j L^{n-j}.
$$

Indeed the contribution of a bin is the larger of its two masses. Summing maxima before merging strictly improves on taking the maximum afterwards exactly when both strict preferences occur. Ties alone do nothing. At 1% the first such bin is $n=4,j=3$. The short likelihood there is 0.549153. With all three long signs positive the likelihood is 1.575687. One long negative among those three puts it below one again. [Integer comparisons](decision.py) use the full rational masses before rounding.

**A general consequence.** Take two strictly positive laws on a finite alphabet. Hold the type fixed, draw independently, give both types equal prior and ask for minimum binary error. If a deterministic coarsening merges any unequal likelihood ratios, it strictly loses accuracy at **every sufficiently large horizon**. If each bin has constant ratio, it never loses accuracy.

To prove this choose log ratios $l<h$ in one bin. A strict straddle of zero works by pure repetition. If $l<h\le0$, choose a positive log ratio $z$ elsewhere in the alphabet. It exists since the mean likelihood under the denominator law is one. For an open interval of fractions $t$ in $(0,1)$,

$$
tl+(1-t)z<0<th+(1-t)z.
$$

This also holds for $h=0$. Reverse signs for the remaining case. All sufficiently fine integer grids $j/n$ intersect the interval. Use $j$ repetitions of either merged symbol and the same $n-j$ copies of the other symbol. The two sequences look identical after coarsening and require opposite decisions. Constant ratios give sufficiency directly by multiplication. This proof assumes fixed positive laws, with no lower bound on the size of the gain.

Thus every $0<p<1$ in this family eventually rewards retaining the refinement. The absolute advantage tends to zero because even the short empirical frequency separates the two laws in the limit. The gain need not increase monotonically. At 1% it rises to 0.02650 on flight five and falls to 0.00921 on flight six. At $p=0$ compare $1-4^{-n}/2$ with $1-2^{-n}/2$ directly. At $p=1$ independent preparations give chance.

## A change in the environment

Implement the replacement channel by random Pauli conjugations at each site. With probability $r$ use the same complete error pattern on every flight. Otherwise draw independently. This choice is made once per block. The one-flight law stays fixed. Under renewal the signs remain uniform and independent. Under reuse the shared branch has one common syndrome drawn from the single-flight distribution. This distinguishes static channel errors from independent replacement by fresh matter.

At $p=0.01,r=1/2$ the [four-flight optimum](decision.json) is 0.928397. The frozen independent-flight controller reaches 0.919332 and even the recalibrated short test reaches 0.922646. At $p=r=1$ agreement of all four syndrome pairs is certain under reuse and has probability $1/64$ under renewal. Independent errors at that same $p$ erase all evidence. An initially concealed tape with the prescribed joint error law gives the same readings. Repeated evidence can identify a persistent condition under stated assumptions about the competing preparations.
