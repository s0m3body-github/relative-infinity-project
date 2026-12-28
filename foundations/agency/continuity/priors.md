# How much does the assumed population of channels supply?

[Study](README.md) · [Prediction before execution](prior-plan.md) · [Exact arithmetic](priors.py) · [Results](priors.json)

This experiment retains the [earlier optional diagnostic](../surprise/learning.md) at $(3,8)$ with certain successor arrival. Both actions send a successor. A fixed channel parameter b copies a bit faithfully with probability b and substitutes a fair bit otherwise. Each local reference comparison independently matches with probability $p=(1+b)/2$ conditional on b. The controller sees only which comparisons matched. Relative to skipping and sending an uninformed successor, testing and sending has expected gain

$$
\frac{49\,{\mathbb E}[b\mid\text{record}]-48}{256}.
$$

## Six matches or 96?

In the equally weighted endpoint model, n matches give posterior mean $2^n/(1+2^n)$. With a uniform prior on $[0,1]$ for b, integrate over p at density two on $[1/2,1]$. The probability of n matches in succession is $U_n=2(1-2^{-(n+1)})/(n+1)$. Thus

$$
{\mathbb E}[b\mid n\text{ matches}]
=2U_{n+1}/U_n-1
=\frac n{n+2}+\frac{n+1}{(n+2)(2^{n+1}-1)}.
$$

Replacing any hit by a miss tilts the posterior by the non-increasing factor $(1-p)/p$, so the perfect streak attains the largest mean. First strict purchase after the following number of matches depends on the mixture weight given to the equally likely endpoints. The rest of the prior is uniform. Every prior in the table has mean $1/2$ before calibration.

| Weight on endpoint law | 0 | 1/1000 | 1/100 | 1/10 | 1/2 | 9/10 | 1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| First strict purchase | 96 | 94 | 80 | 43 | 17 | 7 | 6 |

With the uniform law and 96 free comparisons, only an unbroken streak calls for purchasing. The expected advantage **before observing anything** is $(98U_{97}-97U_{96})/256=2^{-105}$. This is a payoff difference, distinct from the streak probability.

The [stopping experiment](prior_study.py) prices every sample by independent death probability d. For one ordered n-record with k hits, write $W_{n,k}=E[p^k(1-p)^{n-k}]$. The all-match values determine the rest by subtraction from the prefix mass. In units of $1/256$ the joint value above skipping immediately is the maximum of zero, $98W_{n+1,k+1}-97W_{n,k}$ and, if a comparison remains,

$$
(1-d)(V_{n+1,k}+V_{n+1,k+1})-112dW_{n,k}.
$$

The last term charges for losing the baseline $7/16$ as well. At each free budget the result equals separately summing all beneficial terminal choices with binomial multiplicities. Across 49 prior and budget pairs the tests check normalization, streak maximality and five hazards using integer comparisons. With the uniform prior at 96, risk $2^{-110}$ still allows a gain while $2^{-105}$ eliminates it. One more free observation changes the margin sharply. Risk $2^{-105}$ allows a gain at 97.

## The same calibration law can support opposite decisions

For **each finite budget n**, construct two priors for a single fixed b. Every ordered success and failure history up to n has the same probability under both. After n matches one strictly favours purchase and the other strictly favours skipping. This result is an application of the finite-moment limitation for binomial mixtures described by [Wood](https://doi.org/10.1214/aos/1017939148). No priority claim is made.

Let $d=n+1$, $b_j=j/(2d)$ and $p_j=(2d+j)/(4d)$ for $0\le j\le d$. Split a fair binomial distribution of order d by parity of j, normalizing the two halves separately. Each half has weights $\binom dj/2^{d-1}$ on its support. Their expectations agree on any polynomial of p through degree n, since the alternating sum is a d-th finite difference. For $p^d$ the absolute difference is

$$
\Delta=\frac{d!}{2^{d-1}(4d)^d}>0.
$$

For either half let $L=E[p^n(98p-97)]$ and let $\bar L$ be the average of the two L values. Each L is negative because $p_j\le3/4$. Mix the same atom at $b=1$ into each half with probability $t=-\bar L/(1-\bar L)$. All calibration probabilities through n still agree. The unnormalized gains on the streak now average to zero and differ by $98(1-t)\Delta/256$. Their signs are opposite. After any mismatch the perfect atom disappears, so neither buys. One further test separates the **laws**, without guaranteeing identification on one sample.

For n=6 the shared perfect-channel weight is $2406326373/3507789925$. The two streak probabilities both equal $2477693477/3507789925$. The streak contributes signed advantage $\pm63/179598844160$ per birth. The sign matters for an exact decision even though the benefit is extremely small. Direct sums check 17 budgets through 128, including 6 and 96, against the factorial difference. Matching every length-n outcome implies matching every prefix, including any stopping rule using only those comparisons and common private inputs.

The construction changes with the budget. It does not give a single pair that hides the difference forever. The organizational lesson is to publish the calibration interface, assumed prior, held-out rates, decision margin and cost of observing together.
