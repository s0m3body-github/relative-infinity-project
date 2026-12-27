# How many perfect returns would a 1% test need?

[Experiment](README.md) · [Prediction](scope-plan.md) · [Known loss tradeoff](../courier/reference.md) · [Exact count brackets](trials.json)

This is a trial design for the *seven-setting* comparison. The four moving bodies used elsewhere here supply one spin per flight. Prepare seven separate flights per round, each with a protected reference. Allow correlated attacks, even across flights. Commit the suggested seven-sign answer and end interaction before the test selection. A trusted choice with conditional probability $\tau$ measures all seven Bell projectors. Otherwise read the seven X signs. Keep every scheduled round. Loss must be scored or ruled out. Assume perfect comparisons, no side information about the test and a prespecified horizon.

Let $p_i$ be the conditional probability of guessing the complete returned X word in round $i$ if tested for agreement. Use the same state to define $d_i$ as the conditional probability of at least one Bell miss. These are probabilities given the actual earlier history. Each round permits only one of the two measurements.

## Zero recorded failures

The [earlier upper bound](../courier/reference.md#sharp-bound) is an infimum of affine functions of the failure budget. Apply a **common** affine bound to every round, average, then optimize. Thus if the mean of the $p_i$ exceeds 0.01, the mean of the $d_i$ must exceed $d_*$, between 0.00013603288340 and 0.00013603288341. Even blind guessing succeeds with probability $1/128$.

For independent identical preparations the chance of no detected failure is $(1-\tau d)^n$. There is also an adaptive statement. Divide the indicator that all checks so far passed by the product of their conditional survival probabilities $\prod_i(1-\tau d_i)$, counting unchecked rounds as surviving. The ratio has conditional mean equal to its previous value, or zero when survival is impossible. On any surviving history with mean $d_i>d_*$, the denominator is at most $(1-\tau d_*)^n$ by arithmetic and geometric means. Consequently

$$
\Pr\{\text{no detected failure and } n^{-1}\textstyle\sum_i p_i>0.01\}
\le (1-\tau d_*)^n .
$$

This bounds the probability of issuing a false certificate over the entire experiment. It does not bound postselected success conditional on acceptance, each realized answer, untested rounds alone or later trials. No optional stopping rule is used.

| Private test probability | Rounds at 5% risk | Prepared pairs | Rounds using only the sum budget |
|---:|---:|---:|---:|
| 1 | 22,021 | 154,147 | 52,694 |
| 1/2 | 44,043 | 308,301 | 105,389 |
| 1/8 | 176,176 | 1,233,232 | 421,558 |
| 1/64 | 1,409,415 | 9,865,905 | 3,372,468 |

At $\tau=1$ all rounds are checks and agreement is entirely counterfactual. The final column uses the alternative loss, the sum of seven marginal miss probabilities. It has critical value near 0.00039795410230. Each detected failure can spend seven units at once, attained by flipping all pairs together only on a common fault. Divide that threshold by seven to give a conservative sufficient budget for this method. Its larger count is a cost of using a weaker implication. Observing the full test permits the stronger any-miss comparison.

[Integer interval multiplication](trials.py) checks both neighbouring trial counts at each of four risk levels and six sampling rates. At one eighth the upper bound is below 0.04999954 at the stated count and above 0.05000038 one round earlier. A separate 24-round adaptive tree lets the previous two sampling choices determine the next loss and checks every attainable cumulative threshold by rational arithmetic.

## Test the trust assumption

An X copy of each returned sign into a third body allows perfect prediction at all seven positions. The probability of seven perfect Bell returns is then $1/128$. If the apparatus learns the test type in time, it can leave checked rounds alone and copy only on scored rounds. Both apparent success rates become one. The two performances no longer refer to the same state.

A hidden generator that already knows the testing schedule invalidates this guarantee. The comparison cannot supply its own independent test choices. None of the counts in this table are observed frequencies.
