# Why reversal can erase the ability to identify a feedback law

[Experiment](README.md) · [Checks and challenge](checks.md)

## 1. What one write can do

Let $0<a<1/2$, $b=1-a$, $\delta=b-a$, $x=a/b$. The signed count $s$ adds $+1$ for each positive message and $-1$ otherwise. The updating law has

$$
z(s)=\frac{1}{1+x^s},\qquad q(s)=a+\delta z(s).
$$

The probability of a positive output is $q(s)$. Given ordinary returns, Bayes' formula makes the law of *every* subsequent word a mixture of the high and low Bernoulli product laws with high weight $z(s)$. In particular

$$
q(s)z(s+1)+(1-q(s))z(s-1)=z(s).
$$

Thus ordinary writes preserve the posterior **in expectation**. The fixed emitter uses one type sampled at birth. With ordinary return the two devices agree on the joint law of all records. This is the [earlier mixture identity](../exchange.md). The general problem of separating reinforcement and heterogeneity is well established, for example in [Gelastopoulos et al.](https://doi.org/10.1073/pnas.2408163122).

Align positive with the first majority $M$ by symmetry. A slot accepting the opposite sign with probability $r$ changes the chance of stepping up to $(1-r)q(s)$. Expected $z$ can only decrease. Let $d_j$ be the total variation distance of the two product laws on $j$ reports. For odd $j$ it is twice the high type's majority success minus one. The aligned initial expectation of $2z-1$ is $d_n$. Let $h$ be its expectation after the intervention. For a suffix of length $m$ the equal-prior decision accuracy is

$$
P=\tfrac12+\tfrac14(d_n-h)d_m.
$$

This follows by subtracting the two agreement probabilities $(1+d_n d_m)/2$ and $(1+h d_m)/2$. Conditional on **each** prefix, moving the weight away from its majority gives the same sign of likelihood difference for any suffix with the same majority. Thus the majority reader attains the full two-block optimum for this intervention. It does not see intervening emissions or selectors. By reflection either block on its own has the ordinary mixture law. Supplying the same innovations in advance preserves these tests by the [sealed-tape theorem](../../../uncertainty/sealed.md).

## 2. A clock with a hidden phase

For $L$ labels choose a uniform phase once, independently of the devices. Only slots bearing its label accept the proposed sign. Write $N_j(t)$ for the number of such slots through time $t$ in phase $j$. For any output path the aligned balance at that time is at most $n+t-2N_j(t)$.

Give phases consecutive bursts of lengths $D,2D,\ldots,2^{L-1}D$. At the end of its burst each has $2N_j(t)-t=D$. For $D=2n$, the balance then lies at or below $-n$. The expectation identity in Section 1 and further opposing writes imply $h\le 2z(-n)-1$. With $m=n$ growing, $d_n$ tends to one and $z(-n)$ tends to zero. The simple reader therefore succeeds with probability tending to one.

**Cost of a worst-case guarantee.** Sort the first times reaching excess $D$ as $t_1,\ldots,t_L$. These are distinct. At time $t_j$ the first $j$ phases already require at least $\sum_{i\le j}(t_i+D)/2$ distinct slots. Hence $t_j\ge jD+\sum_{i<j}t_i$, giving $t_j\ge(2^j-1)D$ by induction. The last phase needs at least $2^{L-1}D$ acceptances. Equal total loads therefore require at least $L2^{L-1}D$ slots. Padding after the bursts attains this. This minimum concerns the pathwise excess guarantee for a partition, not expected decision accuracy.

For the longer four-phase schedule, construct the **reverse** order as follows. Repeat the 33-symbol word made from eight copies of 012, two of 013, then 033, exactly $D$ times. Append labels 3, 2, 1, 0 for $8D,4D,2D,D$ slots. Each label occurs $12D$ times. Reversing this sequence gives the forward experiment. Every prefix during the padding satisfies $N_j(t)\le t/3+1$ by counting the word. Later $N_j(t)\le12D$ and $t\ge33D$. Thus throughout the reverse run $N_j(t)\le(4/11)t+1$. The [short version](reverse-plan.md) uses the bound $(7/17)t+1$ by the same count.

For any phase indicator $v_i$, reversal preserves the gap multiset, lengths of runs, and $\sum_i v_i v_{i+k}$ at every lag $k$ by reindexing. These are averages over time origins up to normalization. Reversal need not preserve which *particular* pairs of positions are jointly open. A rule using only the rate and those lag summaries would erase a distinction these devices can use.

## 3. Why even an adaptive reader loses in reverse

Couple the two experiments to report exactly the same ordinary prefix. Condition on the fixed type being high. The low case follows by reversing signs. Use the same independent uniform variates for subsequent emissions. While histories agree, share the observer's private randomness too. At balance $s$ the discrepancy probability on the next output is $b-q(s)$.

For an upper bound give the observer the entire future schedule, all reports and receipts and freedom to propose either sign after each emission. At any acceptance the smallest possible write is $-1$. Along agreement, a lower comparison count $W_t$ therefore starts at the fixed high prefix sum, adds the fixed output on each bypass and adds $-1$ on every acceptance. It is defined on the fixed history even if the coupling later breaks. For any $x\le u<1$,

$$
b-q(s)\le \delta u^s,\qquad
\mathbb E[u^{W_t}]=V^{n+t-N_j(t)}u^{-N_j(t)},\qquad V=bu+a/u .
$$

If $N_j(t)\le\alpha t+1$ and $x<u<1$, the moment is bounded by

$$
V^n (uV)^{-1}\left(V^{1-\alpha}u^{-\alpha}\right)^t .
$$

Indeed $uV<1$. Continue the bound through arbitrarily many ordinary observations. Sum over the possible first discrepancies. For $a=1/8$ take $u=3/4$ at $\alpha=4/11$ and $u=9/10$ at $\alpha=7/17$. In both cases $V<1$ and the geometric ratio is strictly below one. The discrepancy probability is $O(V^n)$ uniformly in the reader, even if it adapts and stops early. Total variation cannot exceed that probability, so best success tends to $1/2$. This uses a protected initial block growing with the intervention. It does not say a fixed prefix becomes less informative when more observations are available.

**Finite ceiling.** The coupled process loses mass on disagreement. For a slot of delivery probability $r$, the worst matched kernel at balance $s$ has weights

$$
K(s,s+1)=(1-r)q(s),\qquad K(s,s-1)=a+r q(s).
$$

For a known schedule use $r=0$ or $1$. As long as this worst process matches, a process with any other command also matches and has at least as large a count. This follows step by step using the common uniforms and monotonicity of $q$. At the end of the intervention, an ordinary continuation of the updating device has high component $z(s)$. Couple this component to the fixed high continuation forever. Starting from the high prefix distribution, propagate $K$ and sum terminal masses multiplied by $z(s)$. Call this common mass $U$. By sign reflection the same bound applies for the low type. Accuracy is at most $1-U/2$. Averaging over phases is valid even when we reveal them. The table gives bounds, not asserted optima.

## 4. Independent acceptance and regular spacing

Suppose first that substitutions work independently with common probability $r$. Under the opposing policy an upward step has probability at most $p=b(1-r)$. For $p\le1/2$ the aligned count is dominated by a walk with that constant up probability starting at $n$. This walk reaches any fixed negative level almost surely. For a deadline $k$ and target $-l$, let $F$ be its probability of missing the target. Stopping the nonnegative supermartingale $z$ on reaching that level or the deadline gives

$$
\mathbb E[z(S_k)]\le F+(1-F)z(-l).
$$

First choose large odd $n,m$ and large $l$, then a sufficiently large $k$. The decision formula in Section 1 gives arbitrarily high accuracy. The [calculation](limit.py) counts surviving paths from $d=n+l$ to positive endpoints by reflection. For $d+2i-k>0$, there are $\binom{k}{i}-\binom{k}{i+d}$ surviving words with $i$ upward steps. Weight these by $p^i(1-p)^{k-i}$. See the [random walk lecture notes](https://prob.math.leidenuniv.nl/lecturenotes/RandomWalks.pdf) for the reflection argument.

**The converse must start at zero.** A decaying first-discrepancy bound for large initial counts alone would miss early adaptive probes. Take a repeating block of $L$ slots with independent acceptance probabilities $r_i$ (including deterministic schedules) and $p_i=b(1-r_i)$. Suppose $\sum_i(2p_i-1)>0$. For independent constant acceptance this is $r<1-1/(2b)$. For one regular slot in $L$ it is $(L-1)\delta>1$.

Choose $x<u<1$ sufficiently close to one that $G=\prod_i(p_i u+(1-p_i)/u)<1$. This follows from the positive derivative at one. Use $f(s)=\max(0,1-u^{s-R})$. Choose a nonnegative integer $R$ large enough that

$$
L\delta x^{R+2-L}\le u(1-G).
$$

From $s>R$ the chance of a mismatch in one period is at most $L\delta x^{s-L+1}$ because the count can fall by at most one per step. On the fixed high comparison walk the expected untruncated terminal value is $1-u^{s-R}G$. Truncation only increases this, and losing mismatched paths costs at most their probability. As $x<u$, the displayed inequality proves $K_1\cdots K_L f\ge f$ for every $s$, including $s\le R$ where the right side is zero.

Iterate from zero. The resulting expectations are nondecreasing and bounded above by the probability of agreement to the corresponding time. Some finite iteration is positive, since a period with more bypasses than acceptances and all matched high outputs has positive probability. Hence the probability of indefinite agreement is positive. Even arbitrary adaptive decisions have a nonzero error floor. The [numerical certificates](limit.json) use downward rounding at each iteration, so a rounded positive value remains a valid lower bound on common mass.

At independent acceptance $3/7$ for the example rates the first-passage argument includes equality. A selector fixed open or shut for the entire life violates independence. When shut there is no distinction at all, so overall accuracy cannot exceed $(1+r)/2$. Allowing new preparations, a new port or side effects beyond the specified reports changes the problem.
