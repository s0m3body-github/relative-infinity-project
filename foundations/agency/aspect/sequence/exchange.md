# Can you tell whether a device uses its own reports?

**Exchange its two counters once.** In this model, all ordinary sequences have exactly the same probabilities under two different mechanisms. Even after the intervention, either block of reports viewed alone gives a 50% chance of identifying the mechanism. Comparing just the two majorities gets **94.24%** with eight reports at the example rates.

This is an experiment on two finite controllers. The [human data](README.md) motivate the question. We did not estimate the controller parameters from those people.

[What if we cannot touch either counter?](port/README.md) A sequence of ordinary messages can expose feedback. Reversing the same delivery opportunities can make identification approach chance.

## The same record from two different causes

A probe elicits a bit. Both devices increment a zero or a one counter on each emission. At a given horizon each counter is bounded by the number of probes. Both devices use the same known constants $a<b$ and $0<w<1$.

* **Fixed.** Draw a type once at preparation, high with probability $w$. Emit independent bits at rate $b$ if high, otherwise $a$. The counters have no return connection to the emitter.
* **Updating.** Start without a type. With $r$ ones in $k$ reports, compute $z$ below from the two local counts. Use $a+(b-a)z$ as the probability of one on the next probe.

$$
L_p(k,r)=p^r(1-p)^{k-r},\qquad
z=\frac{wL_b}{(1-w)L_a+wL_b}.
$$

In the fixed device $z$ is the analyst's posterior. In the updating device it is a physical control variable calculated on demand. This second device never sees a hidden type. Repeated multiplication of its conditional probabilities telescopes to $(1-w)L_a+wL_b$ for every particular word. Thus the two devices agree for every ordinary stopping rule using these records. This is a finite mixture version of the established confounding between individual differences and reinforcement. See [Gelastopoulos et al.](https://doi.org/10.1073/pnas.2408163122).

## One device and a one-bit reader

Set $w=1/2$ and $b=1-a$. After $n$ probes exchange the contents of the zero and one counters. Their total stays fixed in every run. Take $m$ more readings. No other physical state is changed. The reader latches the first majority before exchange, counts the second block separately and declares **fixed** if the two majority signs agree. Break either tie toward zero. A fair prior on mechanisms is assumed throughout.

The fixed emitter ignores the exchange. For the updating emitter it changes $z$ to $1-z$. Symmetry preserves the distribution of counter values and the complete distribution of each block separately. Only the relationship between the blocks changes.

Let $H_k,L_k$ denote the laws of a block of $k$ reports under the high and low rates, and $d_k=\mathrm{TV}(H_k,L_k)$. Subtract the crossed updating law from the fixed law on prefix and suffix. The signed difference factors as

$$
\frac12(H_n-L_n)\otimes(H_m-L_m).
$$

Its positive entries occur exactly at agreeing strict majorities. Ties have zero weight in the difference. Hence the reader attains the best possible equal-prior accuracy

$$
P_{\rm correct}=\frac{1+d_n d_m}{2}.
$$

**Optimality of the exchange.** Allow any independent randomized rewrite of the count at the cut, preserving its distribution and the total, without touching other state. Write $Z$ and $Z'$ for the before and after posterior values. Conditional on the actual prefix, the two suffix mixtures differ in weight by $Z-\mathbb E[Z'\mid\text{prefix}]$. Thus their average distance is bounded by

$$
d_m\,\mathbb E|Z-Z'|
\le 2d_m\,\mathbb E|Z-1/2|=d_m d_n .
$$

The last equality follows by multiplying the posterior deviation by the prefix mixture mass. The exchange attains equality. This bound concerns one count rewrite with no side channel to the reader.

| Total probes | One optimal split | Success at rates 1/8 and 7/8 | Equal halves |
|---:|---:|---:|---:|
| 2 | 1 + 1 | 78.125% | 78.125% |
| 4 | 1 + 3 | 84.28% | 78.125% |
| 6 | 3 + 3 | 91.78% | 91.78% |
| 8 | 3 + 5 | 94.24% | 91.78% |
| 16 | 7 + 9 | 99.13% | 98.76% |

For complementary rates the two binomial likelihoods are equal at a tie. Adding one probe to an odd block leaves the optimal error unchanged. Going from $2j$ to $2j+1$ increases $d$ by $(b-a)\binom{2j}{j}(ab)^j$, the tie probability times the gain. This follows by conditioning on the old majority under the high rate, where $d$ equals the expected sign with ties scored zero. The opposite single-vote margins cancel on the odd-to-even step by their likelihood ratio. The positive increments decrease since $4ab\le1$. For a budget of at least two, use two odd lengths as close together as possible with the largest even total available. An extra probe may go on either block. Moving a pair from a longer odd block to a shorter one improves or preserves the product by diminishing increments.

**Limits.** With rates .49 and .51 even the best of 64 probes gives only 50.41%. With identical rates no intervention here helps. Unequal prior weights or noncomplementary rates can reveal the change even in the suffix alone. [Checks and adverse cases](mirror.json) include all deterministic count maps preserving the input law for prefixes through seven probes, plus full paths at eight probes.

## Why exchanging records between devices was weaker

We first took two independently prepared devices of the same kind, exchanged their counters after $n$ probes, then read $m$ more from each. Each device first uses its own actual reports. Each continues from the received counts. The reader has the two labelled prefixes and continuations. If the reader loses the association between devices and continuations, the **entire unordered pair** of continuations has identical conditional law. This includes all subsequent totals.

For general $a,b,w$ set $D_k=\mathrm{TV}(H_k\otimes L_k,L_k\otimes H_k)$. The cases with both types equal cancel. The two remaining terms give the signed difference

$$
w(1-w)(H_n\otimes L_n-L_n\otimes H_n)
\otimes(H_m\otimes L_m-L_m\otimes H_m).
$$

Thus optimal accuracy is $1/2+w(1-w)D_n D_m$. Comparing the two devices' rankings before and after suffices, with ties arbitrary. Even perfect separation of types gives at most **75%** across all pairs. At the example rates and six probes per device, a 3 + 3 split gives 73.42%.

**Why halfway works here.** Under high/low ordering the difference in cumulative counts is a walk with step probabilities $u=b(1-a)$ upward, $v=a(1-b)$ downward and $c=1-u-v$ to stay. $D_k$ is its expected sign. Contributions from positions $1$ and $-1$ to the next change cancel since $vP(1)=uP(-1)$ by exchanging the two counts. Therefore

$$
D_{k+1}-D_k=(b-a)P_k(0),\qquad
P_k(0)=\frac{1}{2\pi}\int_0^{2\pi}(c+2\sqrt{uv}\cos x)^k\,dx .
$$

The return probability is the constant coefficient of the step polynomial raised to power $k$. Rescaling the two opposite steps to $\sqrt{uv}$ preserves it. The integrand base lies in $[0,1]$ since $c\ge2\sqrt{uv}$ by arithmetic–geometric mean, and $2\sqrt{uv}\le u+v$. This includes the deterministic endpoints by continuity. The increments decrease. For fixed $n+m$, balancing the two lengths maximizes the product. [Exact enumeration and timing checks](swap.json) cover 12,864 allocations.

## What the experiment can establish

The two counters, routing pulse, local arithmetic, independent innovations, clock and externally supplied test objective are assumptions. Only one reader bit crosses the boundary between blocks. Working counts, comparison logic, and the intervention are additional resources. This is a discrete apparatus model without a calibrated energy or timing law.

The result identifies which **specified** connection affects decisions. A more elaborate fixed program could respond to rewiring too. An inaccessible supply of prearranged random inputs driving the same update equations preserves every result under the [sealed-tape assumptions](../../uncertainty/sealed.md). The distinction between cause and record remains separate from the origin of randomness, selfhood and experience.

[First design](swap-plan.md) · [Single-device design](mirror-plan.md) · [Reproduction](counts.md) · [Assumptions](inventory.json)
