# Two checks motivated by the scores

**Exploratory extension.** We already knew the whole-block totals, timing stresses and the exact millisecond overlaps before choosing these checks. Neither changes the original thresholds or restores the stopped primary test.

## Why did so few reports match exactly?

The first-attempt reconstruction yielded 3,120 valid press triples. Rounding each exported interval to the nearest millisecond gave 992 exact matches to the earlier MEG table and 35 to the later one. Check how many can be paired one to one with the same scale and rank permutation at half, one, two, five, ten and twenty milliseconds in **each** interval. Compare opposite rank codes at the same scale. Repeat with the three intervals measured between button releases. Use maximum bipartite matching without identities. Even a very high overlap would establish consistency of the records only at that resolution.

## Does the beginning of a block tell a different story?

A two-state decoder with a perfect history can average over 33% jointly correct over 18 trials even though it starts at 2/18. The observed 800/3,312 joint successes are below that mean ceiling. Easy late answers may obscure evidence from the early ones. Fix a single balanced split before examining trial-position scores. Compare **first nine** against **last nine** first presentations in each block. No change to the response code, failure rules or earlier tests. Repeat the first half at 20 ms. Give away no current scale or order. Show the bounds for one and two distinguishable states. This is a separate diagnostic, with no confirmatory rejection claim.

For a listener with eight blocks let `B` sum independent Bernoulli variables with probabilities `min(K,r)/r` for each remaining count in this half, repeated eight times. The actual count `X` is stochastically dominated by `B` under the stipulated shuffle. For the upper tail of the mean count across people, no independence across people is necessary. For each fixed `a < x`,

    P(mean X ≥ x) ≤ E[(B − a)₊] / (x − a).

On that event the mean of the positive parts is at least `x − a`. The inequality follows by taking expectations. Take the smallest bound over integer `a` below the fixed evaluation point `x`, capped at one. This bounds the tail of the **mean**, even for perfectly correlated subjects. It does not repair nonuniform stimulus generation or a leak to the observer.
