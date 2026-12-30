# How many readers can one measurement serve?

**Every reader can reach the ideal Bell score if all are asked the same question.** A device can measure once, send the same classical sign to each reader and let each perform its own operation. With two independent fair questions the best mean falls to 2.414214, even when both requests reach the device before it measures. The difference tells us about the questions and the permitted connections. Counting successful readers would be a poor way to count individuals.

[Single receiver](README.md) · [Plan](sharing-plan.md) · [What survives the first answer?](delay.md) · [Numbers](sharing.json) · [Checks](reproduce.md)

## The physical permissions

A source supplies a joint state to an instrument and a distant station. The instrument receives a word of binary requests $x_1,\ldots,x_n$. The distant station gets one independent fair bit $Y$ and produces one sign $W$ shared by all comparisons. No current setting or result may pass between the two sites until the answers commit. Both inputs are independent of the preparation. The word and its bitwise complement have equal probability. For the examples below the positions are also exchangeable.

Write $R_i$ for the sign of the later action of reader $i$ with the known local interventions undone in scoring. The collector can undo the independent right wire flip in $W$ as well. The response itself must be produced locally. The [learner](README.md) can implement such a response with its correction, input wire and latch. For the ceiling allow arbitrary local operations, including the use of every request on the instrument side. The score for reader $i$ is

$$
S_i=4\,\mathbb E[(-1)^{x_i Y}R_i W].
$$

Keep every launch and average the scores equally. There is one common right result. A separate pair and separate right answer per reader would change the problem. The [2.5 benchmark](proof.md) comes from a particular single-reader test of input use. Here it is a useful reference value. The shared instrument has more inputs, so its score alone does not establish that earlier conclusion.

## A sharp bound for the whole word

For a word with $a$ zeros and $b$ ones, the best quantum mean, averaged over the word law, is

$$
\overline S_{\max}=2\,\mathbb E\sqrt{1+((a-b)/n)^2}.
$$

Represent the two right measurements by reflections $B_0,B_1$ on a common enlarged space. A binary observable $B$ of norm at most one admits the block reflection with diagonal blocks $B,-B$ and off-diagonal blocks $\sqrt{I-B^2}$, using the first block for the state. Write $P=(B_0+B_1)/2$ and $Q=(B_0-B_1)/2$. Then $PQ+QP=0$ and $P^2+Q^2=I$.

Fix the word and condition on an instrument output. Sum its signs over zero and one requests separately to obtain $U,V$. Averaging over the right setting gives $4/n$ times the conditional expectation of $UP+VQ$. Its square as an operator is at most $a^2P^2+b^2Q^2$. Apply Cauchy–Schwarz and average over outputs. The unconditional right state $\rho$ is the same at every word, so $t=\mathrm{tr}(\rho P^2)$ is fixed. This bounds the mean at that word by

$$
\frac4n\sqrt{a^2t+b^2(1-t)}.
$$

The average is concave in $t$ and invariant under $t\mapsto1-t$. Its maximum is at $1/2$. This argument allows arbitrary state dimension, mixed preparations and different actions at the readers.

For equality, supply the Bell state $(|00\rangle+|11\rangle)/\sqrt2$ and use $(Z+X)/\sqrt2,(Z-X)/\sqrt2$ at the distant site. Measure $(aZ+bX)/\sqrt{a^2+b^2}$ once at the instrument and distribute that classical result. With perfect corrections each action gives the same decoded sign. This works at every word and gives identical marginal scores to exchangeable readers. No quantum state is copied.

| Questions | Best mean with a common instrument |
|---|---:|
| All agree, any number of readers | $2\sqrt2$ |
| Exactly balanced, either orientation | 2 |
| Two independent fair requests | $1+\sqrt2$ |
| Two requests agreeing with probability $q$ | $2(1-q+q\sqrt2)$ |

## What changes with isolation?

Require separate readers unable to exchange requests or results. Assume no signalling for all subsets and independent fair requests. For any two readers, their marginal scores with the distant station are unchanged if we consider just opposite requests. This follows from the absence of the other request's influence and the unchanged uniform marginals. At opposite requests both parities can win together only for equal reader signs at $Y=0$ and different signs at $Y=1$. The reader pair's joint sign distribution is independent of $Y$. At most three wins out of four are possible on average across the two readers and two settings. Their score sum is at most four. Averaging over pairs bounds the mean by two, attained by constant signs. This is the CHSH monogamy constraint. See [Toner](https://arxiv.org/abs/quant-ph/0601172) and [Toner and Verstraete](https://arxiv.org/abs/quant-ph/0611001).

The [code](sharing.py) also checks 576 pairs of extremal binary correlation tables. For each pair of requests and right output it intersects the possible joint reader probabilities after summing over that output, requiring the same reader marginal at both right settings. Only 64 pairs are compatible. Their largest sum is four. The proof covers mixed tables too.

With only no signalling between the whole instrument and the distant station, the word bound becomes $4\max(a,b)/n$. For fixed left signs use $|U+V|+|U-V|=2\max(|U|,|V|)$. A perfect parity box for the majority request attains it by giving zero mean contribution to the other request. If the instrument instead learns $Y$, it can use a shared prewritten right sign to score four on every request.

## A trap for comparisons that look at three readers at a time

Consider two generators with the same probabilities for every specified triple of **requests**. Their answer distributions need not match. Draw a minority count, choose its positions uniformly and randomize which bit is the minority. For a tie use a uniformly balanced word.

| Readers | First generator | Second generator | Ideal means | Means with learner errors |
|---|---|---|---|---|
| 8 | All agree with probability 7/12, otherwise 4–4 | All agree with probability 1/21, otherwise 7–1 | 2.483249 and 2.515639 | 2.368518 and 2.399412 |
| 4 | All agree with probability 93/125, otherwise 2–2 | All agree with probability 247/375, otherwise 3–1 | 2.616350 and 2.626235 | **2.495469 and 2.504898** |

The [eight-reader prediction](sharing-plan.md) works with perfect signs and loses the crossing with errors. The four-reader example came from a subsequent search. In it each specified unanimous three-bit pattern has probability 93/250 and each mixed pattern has probability 16/375 under either generator. At eight readers those probabilities are 9/28 and 5/84. Four is the smallest possible number for a difference with all triples matched, since at three the triple is the whole word.

For exchangeable, complement-symmetric bits all odd products of the associated signs have mean zero. The common pair product is fixed by the mean of $m=((a-b)/n)^2$, by expanding the square. These moments fix the full three-sign probabilities by expanding the product of their three indicator functions. Yet $2\sqrt{1+m}$ is strictly concave. At fixed mean $m$, mixing the extreme available values minimizes the score and mixing the two bracketing values maximizes it. The lower chord and the upper piecewise linear interpolation prove these claims. The search tries 999 target means on a thousandth grid for each size from 3 to 64, skipping impossible means. The [independent check](certificate.py) counts completions of triples and encloses square roots by integer arithmetic.

For the last column each reader uses the earlier 32-link calibration with four reversals and eight rechecks. Its residual sign error with probability $e$ acts after the ideal measurement and is independent of the word and measurement outcomes. This scales each expected score by $1-2e$. The instrument receives no additional fault indicator. Correlations between readers' errors can affect trial variance. Setting-dependent or heralded faults would require a new calculation.

**Operational lesson.** Even perfect agreement on the distribution of any three questions can hide a change in what one common apparatus can do for four readers. Keep the whole request word and record when each bit could first reach the apparatus. [Delaying one question](delay.md) tests what still has to be present after the first answer.
