# Assignment audit and response tests

[Question and results](distance.md) · [Data, arm definitions and missing ratings](README.md) · [OSF sources](sources.py)

## The initial swap test failed an assumption

The [methods on page 4](https://www.lucs.lu.se/fileadmin/user_upload/lucs/2018/08/Strandberg-Siv%C3%A9n-Hall-Johansson-P%C3%A4rnamets-False-Beliefs-and-Confabulation-Can-Lead-to-Lasting-Changes-in-Political-Attitudes-2018.pdf#page=4) describe opposite sides of a 0–100 scale and randomized positions in two bands. For a displayed mark $d$ define its depth $z=|d-50|$. Experiment 2 has five observed depths on each side.

| Left | Right |
|---|---|
| 17, 19, 21, 23, 25 | 15, 17, 19, 21, 23 |

Experiment 1 also has one left 31 and one right 20. Both datasets stay inside the stated bands. Two first-study records with non-midpoint starts have marks on the same side as the starting answer. We do not know why. The [first run](tag.json) keeps that flag. Its pooled minutes comparison implied −9.67 per ten points, nominal p = .00125. **Do not use that p-value.** Swapping the two depths within a person can put a value on a side where it never appears. Restricting to same-side pairs of displays gives −4.64, p = .207, with fewer informative pairs.

## Match the assignment unit

Keep two opposite-side displays per person, omitting missing starts, ties at 50, missing displays and incomplete pairs for the outcome. Sort by statement ID. Form blocks of people matched on experiment, instruction, both IDs and both original sides. Exchange both depths together between people inside a block. This preserves within-person dependence and the observed side grids. It requires exchangeable depth pairs within blocks, including after selection for recorded answers. We lack the allocation log, so this is conditional. Matching does not resolve systematic recording errors.

Write $x$ for an initial mark and $y$ for a later one. With $D=(x-y)\operatorname{sign}(x-50)$ the movement toward the other side, form $X=z_1-z_2$ and $Y=D_1-D_2$. With tildes denoting deviations from block means, report

$$
8\hat\beta=8\frac{\sum \tilde X_i\tilde Y_i}{\sum\tilde X_i^2}.
$$

Eight is the ordinary within-side span. This is a linear contrast. Individuals need not have observed the two endpoints. Sums replace both minus signs with plus. Equal-depth differences carry information when other people in the block have unequal differences. The pooled minutes and week contrasts each have 342 eligible people and 333 in varying blocks. Only 332 contribute to the direct time comparison. The [alternative matches](exchange.json) give pooled minutes slopes −7.55 without item matching and −5.64 without instruction matching, with respective nominal p-values .0093 and .0612.

**Interval inversion.** For a sharp slope $\beta$, hold $Y-\beta X$ fixed across assignments. Compare its covariance with observed and permuted depths using inclusive tails, [including the observation](https://arxiv.org/abs/1603.05766). For a permutation $P$ within blocks the difference of the two statistics is

$$
(X-PX)^\top Y-\frac{\beta}{2}\|X-PX\|^2.
$$

Each nontied permutation changes its ordering once as the slope increases. Sort the crossing slopes to invert the two 2.5% tails, counting ties in both. The [implementation](exchange.py) uses 20,000 random permutations. For the [time comparison](gain.py) use 49,999, restrict to common cases and replace $Y$ with week minus minutes. These intervals depend on a constant additive response for the contrast. They do not quantify arbitrary person-specific effects.

## Corrections without a rating model

Use all eligible pairs at the initial display, even if a later rating is unavailable. For total corrections exchange total depth within blocks. For the other-item check add the target depth to the block and vary only the partner's depth. One correction per person enters each direction. This follows the logic of [conditioning on the exposure of a focal unit](https://arxiv.org/abs/1506.02084). It allows the target depth to affect the target response.

For fixed depths $v_i$ and observed counts of labels 1 and 2, the distribution of $\sum_i v_i C_i$ under exchange is given by the coefficients in $t$ of

$$
[u^{n_1}w^{n_2}]\prod_i(1+ut^{v_i}+wt^{2v_i}).
$$

For a single correction $n_2=0$. Multiply the block polynomials. Block means are fixed, so centering changes every statistic by the same constant. The [integer implementation](partner.py) checks multinomial totals and small direct enumerations. Inclusive upper tails are exact conditional on exchangeability.

| Pooled contrast per eight points | Slope range | Largest one-sided p |
|---|---:|---:|
| Total corrections vs total depth | +0.261 to +0.272 | .00133 |
| Lower ID correction vs higher ID depth | +0.069 | .25733 |
| Higher ID correction vs lower ID depth | +0.205 to +0.218 | .02527 |

For the first row the observed-only sample has 340 complete people and 327 in varying blocks, p = .00149. The table covers all eight assignments of the three missing labels on eligible pairs. The other-item test doubles the smaller worst-case p, giving .05052. Dropping item matching gives .177 for the higher ID on the observed labels. These contrasts were prompted by the earlier sum result. There is no independent confirmation.

## Bounding a continuum of controller settings

For each item let $a$ be 1 if uncorrected and 0 if corrected, and $b=|x-50|$. Subtract $ga(b+z)$ from $D$, using the gain for that instruction. Take differences within people. The sharp null holds the residual difference fixed under reassignment. The correction may respond to either mark. Under the null we can permute the residual comparison without specifying the unobserved correction responses. This assumption is stronger than predicting a group mean. A constant gain per arm, no other response to depth and an additive background are substantive restrictions.

For each of 49,999 blocked permutations the observed minus permuted residual statistic is affine in the two gains. At the centre of a rectangle write its value as $d$ and its gain coefficients as $u,v$. For half-width $h$, every gap lies in $[d-h(|u|+|v|),d+h(|u|+|v|)]$. Count all intervals that could enter each tail. Twice the smaller inclusive tail, capped at one, bounds the two-sided p everywhere in the rectangle. Check the centre and corners for attained values. Discard boxes unable to improve the bound. Split the rest down to width $1/128$ and retain their upper bounds. Integer arithmetic suffices for experiment 2. The bound is over **all gains for each fixed Monte Carlo sample**, not over the entire permutation group.

There are 220 eligible people in experiment 2 at each delay, with one missing correction among their paired items. Run both completions and two permutation seeds. At minutes the [unrestricted gains](gain.json) have a maximum p no larger than .01076 for full precision. With zero direct contribution after correction and a fixed 25 in place of $z$, unit gains can reach .18072.

For the transfer comparison fit each endpoint on experiment 1 as in the [original controller](README.md), rounding gains to five decimals. Interpolate the two predicted shifts with separate weights for the two instructions. The same affine bound applies to those weights. Compute group errors on the original transfer sample, which allows single available altered items. The permutation test needs both. The [results](mix.json) keep the two sample definitions separate.

| Controller at minutes | Group mean absolute error | Upper p over mixtures with the calibrated full model |
|---|---:|---:|
| Calibrated full mark alone | 0.551 | .00328 at this endpoint |
| Fixed depth 25 | 0.520 | .02452 |
| Fixed depth 20 | 0.552 | .03008 |
| Left 21, right 19 | 0.527 | .02920 |

Each last-column entry is the maximum upper bound across seeds and completions for that family. The centre is the same prescription in both arms. We did not search arbitrary nonlinear rules or fit each person's gain. No inference here separates stored updating from reconstruction, or fresh from predetermined uncertainty.

## Reproduce

From the repository root with Python and NumPy, use the [original data instructions](README.md#reproduce-from-the-two-public-files). Jobs print their probe values. The linked JSON files also contain the reduction checks and regression counts.

~~~sh
python3 -m foundations.agency.aspect.choice.sources
cd_module=foundations.agency.aspect.choice
for probe in tag exchange partner gain mix
do
    python3 -m unittest "$cd_module.test_$probe"
    python3 -m "$cd_module.$probe"
done
~~~

| Stage | Plan | Implementation | Results |
|---|---|---|---|
| Assignment audit | [First comparison](tag-plan.md) | [Paired contrast](tag.py) | [Flagged](tag.json) |
| Matched contrasts | [Block choice](exchange-plan.md) | [Inversion](exchange.py) | [Slopes](exchange.json) |
| Corrections | [One target at a time](partner-plan.md) | [Enumeration](partner.py) | [Counts](partner.json) |
| Free gains and delay | [Search region](gain-plan.md) | [Subdivision](gain.py) | [Bounds](gain.json) |
| Calibrated mixtures | [Coarsening](mix-plan.md) | [Transfer](mix.py) | [Checks](mix.json) |
