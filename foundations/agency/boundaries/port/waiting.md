# Can extra time buy a trustworthy answer without a size bound?

[Protocol](watch-protocol.md) · [Local comparison and counting](watch.py) · [Evidence](watch.json) · [Finite private cost](private.md)

A revisable record eventually gives the correct geometry under arbitrary starting activity. Now make its first declaration irrevocable. For each even $n\ge4$ and either geometry require the right answer by tick $n+m_n$ with probability at least $1-\epsilon$. An error before the real echo counts even if the later signal would expose it. The sequence of nonnegative integer overheads is fixed in advance and nondecreasing. The observer never receives $n$.

## Two sources of uncertainty

Put out a left pulse at zero. At each even $s\ge4$ consider the candidate indicated by a unilateral arrival. Left indicates two arms, right a through path. Check that the samples strictly before $s$ satisfy the [parity constraints](dynamics.md) of that candidate. Compare the next $m_s$ arrivals with the corresponding sent pairs in the candidate order. Accept the first complete match. Pending checks may coexist. In every world the true start passes if the receiver has not already committed to a false answer. Order of deadlines ensures no later candidate wins.

**Random exterior, deterministic observer.** Prepare all old and current hidden bits independently and fairly. Send silence after the first pulse. Compare with a fictitious sequence of independent uniform incoming pairs. A proposed start $s$ passes the arm prefix with probability $1/16$, the through prefix with probability $1/4$. The corresponding unilateral marker has probability $1/4$, and silence costs another factor $4^{-m_s}$. Thus either match has probability $(5/64)4^{-m_s}$. In an actual world, if the check reaches the true marker it fails. Otherwise the probability is at most 16 times the fictitious value since the first $n$ pairs have only the parity constraints. Summing gives risk bounded by $(5/4)\sum_s4^{-m_s}$.

**Arbitrary fixed exterior, independent private probes.** Send a fresh independent fair pair at each tick after the first. The pre-arrival word is fixed. For any false $s<n$ at most one candidate passes the marker and parity tests. Conditional on such a candidate, each check of pilot $j$ fixes its value either to a prepared symbol or to a permutation of the earlier pilot $s+j-n<j$ when the comparison reaches the genuine echo. So exactly $4^{-m_s}$ of probe prefixes pass. This remains true for checks straddling the true arrival. Summing over starts is safe even if their successes are dependent. Analyze the uninterrupted experiment and then take its first match.

In both cases let $k=\lfloor\log_2(s/2)\rfloor\ge1$ and choose the least $m_s$ with

$$
4^{m_s}\ge\frac{5\cdot 2^k k(k+1)}{4\epsilon}.
$$

There are $2^k$ even starts in the block. The series of $1/[k(k+1)]$ sums to one. The receiver attains the deadline with the stated risk. All comparisons use local time and local records. The construction permits growing storage and computation. Over an unbounded run private probes are an unbounded resource, even though only the first $m_n$ private pairs can affect these comparisons by the deadline in a particular length-$n$ world.

## Lower bounds for any causal observer

Use independent fair layers as a test distribution. A guarantee for every fixed exterior with independent private probes must also hold under this distribution. Under the fictitious independent-pair law, include the same private randomness and let the observer react normally. The controller obtains its raw samples by adding back its earlier drives. Conditional on its private inputs this is a causal bijection. In the real world, after the initial $n$ pairs the replies follow deterministically from the emitted signals. Relative to the fictitious law the likelihood ratio through tick $n+m_n$ is bounded by

$$
c_g 4^{m_n+1},\qquad c_{\rm arms}=16,\quad c_{\rm through}=4.
$$

Before the final two samples of the initial word, the real and fictitious distributions coincide exactly. These facts continue to apply to an adaptive controller. Extend a stopped policy by idle drives.

**Geometry and length.** Under the fictitious law the probability of any finite declaration is at most $\epsilon$. For any finite cutoff and bounded set of guesses choose a still longer world whose prefix has the same law, making all those guesses wrong. Increase both bounds. Correct claims by the respective deadlines are disjoint across the different true answers. Each requires fictitious probability at least $(1-\epsilon)/(c_g4^{m_n+1})$. Hence

$$
\frac{5(1-\epsilon)}{64}\sum_{n\ge4,\ n\ {\rm even}}4^{-m_n}\le\epsilon .
$$

**Just the binary connection.** A start time need never be reported. Under the fictitious law write $p_t$ for the probability of a first through declaration at $t$. Taking arbitrarily long arms shows $\sum_t p_t\le\epsilon$. On a real through path, declarations up to tick $n-3$ have exactly the fictitious law. At least $1-2\epsilon$ probability of a correct answer must therefore come from $[n-2,n+m_n]$. At tick $n-2$ the density ratio is at most two because one parity equality is visible. From $n-1$ on it is at most $16\cdot4^{t-n}$. Multiply each requirement by $4^{-m_n}$ and sum. Each $p_t$ contributes at most $2p_t$ from the special tick and at most

$$
16p_t\sum_{n:\ t\le n+m_n}4^{t-(n+m_n)}
\le\frac{256}{15}p_t
$$

from the other ticks, since deadlines are at least two apart. Thus $(1-2\epsilon)\sum_n4^{-m_n}\le(2+256/15)\epsilon$. The same convergence requirement survives removal of the length question for fixed risk below one half.

**Implication.** For fixed positive risk below one half, the leading extra delay is one tick per quadrupling of length. Monotonicity and the partial sum up to $H$ force $m_H\ge\log_4 H-O(1)$. Even $\lceil\log_4 n\rceil$ plus any fixed constant fails for an unrestricted horizon because the series diverges. The exhibited upper bound is $\log_4 n+2\log_4\log_2 n+O_\epsilon(1)$. More generally any nondecreasing integer schedule with a convergent series suffices up to an additive constant depending on its sum and the allowed risk.

## A finite lottery can be exposed

Suppose the observer chooses among countably many deterministic strategies, with an arbitrary probability distribution. Give the exterior arbitrary independent initial layers, meaning the constructor can choose any one starting state without learning which strategy was drawn. For the joint answer, fix a finite roster of strategies covering nearly all probability. Starting with an empty incoming prefix, extend it for each strategy in turn to make it stop, if any finite extension can do so. Otherwise it will remain silent on every extension. Preserve earlier commitments. Choose a world of length greater than every guessed length and sufficiently large to realize the common prefix. Every strategy in the roster fails on that world. The worst-case failure probability has supremum one. For just geometry, choose the less frequently declared geometry by probability weight among that roster. The worst-case failure has supremum at least one half.

This separates a lottery over finitely described deterministic policies from a source with an unrestricted independent tape. **A hidden tape sampled in advance with the same product distribution works exactly as fresh probes do.** A typical infinite sequence under that law is outside any specified countable roster. Every finite transcript has identical probabilities in the two descriptions. The test addresses independence and resources. It cannot certify native indeterminacy, a quantum mechanism, volition or a subjective experience.
