# What the order of the reports contributes

[Main result](README.md) · [Device intervention](exchange.md) · [Assumptions](inventory.json)

## An exact control for stable differences

For person $i$ and manipulated position $t$, write $Y_{it}=1$ for a concurrent report. The control assigns independent reports given $\operatorname{logit}p_{it}=\alpha_i+\beta_t$. Trial number absorbs variation common to everyone in the group. Person effects allow arbitrary stable propensities. They need no fitted distribution. At fixed row totals $r_i$ and column totals $c_t$ every binary matrix has the same probability because the only outcome-dependent factor is

$$
\exp\left(\sum_i\alpha_i r_i+\sum_t\beta_t c_t\right).
$$

This is a conditional Rasch model test. See [Ponocny](https://www.cambridge.org/core/journals/psychometrika/article/abs/nonparametric-goodnessoffit-tests-for-the-rasch-model/29D810F1E01BE0D512473CB4041ED4D9) and the counting approach of [Miller and Harrison](https://arxiv.org/abs/1301.6635). We make no priority claim for these methods.

Let $K$ be the number of reports, $M$ the number of people with a report, $N$ the number of people and $T$ the number of positions. If $U_j$ is the number who have reported by position $j$, the number of cells preceded by a report is $A=\sum_{j=1}^{T-1} U_j$. The contrast

$$
\Delta(A)=\frac{K-M}{A}-\frac{M}{NT-A}
$$

decreases with $A$ where the rates are defined. A person with $r_i$ reports must already have made at least $r_i-(T-j)$ by position $j$. All but their first use up positions without increasing $U_j$. Hence

$$
U_j\le\min\left(M,\sum_{t\le j}c_t-\sum_i\max(0,r_i-(T-j)-1)\right).
$$

In the [original figure](https://doi.org/10.1371/journal.pone.0108515.g002) the position totals are 2, 6, 4, 6 and 8. The four bounds are 2, 7, 10 and 11. The observed paths attain each, so $A=30$ is maximal. This proves the minimum contrast without enumerating any alternative table.

**Another invariant.** If $H_{it}=\sum_{s<t}Y_{is}$, then $\sum HY=\sum_i\binom{r_i}{2}$ counts pairs, whatever their order. Also $\sum_i H_{it}=\sum_{s<t}c_s$. Even after subtracting position means, the regression cross product is fixed by the margins. The denominator can change. This does not reproduce the authors' fitted regression or control their additional covariates.

## Independent counts and failed controls

[Row recursion](order.py) assigns each person's allowed binary words to the remaining column capacities. [Column recursion](paths.py) instead removes the last column. With $j$ positions left, group people by the $k$ reports they still need. Choose $x_k$ of the $h_k$ people in each group to report now, giving $\prod_k\binom{h_k}{x_k}$ labelled possibilities. Move those people down one group. The number needing any remaining reports is the contribution to $A$ at this step. Both recursions give the identical distribution on the figure. For independent groups we convolve distributions of $A$ and evaluate the contrast with the summed numerators and denominators. We average the contrast itself, including ties in the tails.

* If we let only positions differ, the probability of at most 12 ever reporting, conditional on the position counts, is $5183510441/467052556080384$. People are far more heterogeneous or dependent than this simpler control allows.
* With both margins fixed, 15,120 of 535,344 tables attain the minimum. The opposite tail .0282 was not the main direction. The 11 adjacent pairs of hits have upper tail .259 and the summed first-to-last span of 18 has lower tail .281. Adding one hit moves the adjacency tail between .032 and .649. The primary tail stays at least .8837 even restricting to the 34 additions preserving $M$.
* The follow-up studies' reversed comparison uses 264/409 versus 95/457. The forward upper tail varies from .472 to .978 across the four report codings. None gives a larger-than-expected contrast at a conventional 5% threshold. All calculations are conditional on the different totals each coding induces.

## An image before or after a report

For the two [photograph tasks](https://doi.org/10.3389/fpsyg.2025.1598254), set $D_{it}=1$ when the archive similarity code is zero. This is the less similar category under the authors' coding convention. The signed interpretation uses that convention. Let $L=\sum Y_{it}D_{i,t-1}$ and $F=\sum Y_{it}D_{i,t+1}$, with out-of-range values zero. The primary lag test groups positions 1–4 and 5–8 separately. In each group and current similarity category condition on the person and position counts. Keep the actual schedule of categories for each person. The current-pair control omits the current-category grouping so its coefficient can vary. The second grouping uses odd and even positions.

[Masked row counting](carry.py) assigns reports only within the allowed positions. For a common log odds increment $\theta$ for exposure to the preceding category, multiply the count at score $l$ by $\exp(\theta l)$ and normalize. Match the mean to the observation to estimate the odds ratio and invert the two inclusive 2.5% tails for the interval. Counts are integers. The tilt and inversion use floating point. The direct neighbouring-score difference uses only the six interior positions.

[Joint counting](joint.py) carries both scores and reproduces both marginal distributions. Fixing $F$ eliminates a possible additive coefficient of that score. It does not randomize either image. In the main grouping the null score correlation is −.713. At $F=120$ the only possible $L$ values are 137, 138 and 139 with respective weights 60, 100 and 40. Even the largest value would give upper tail .20. This comparison has **no power to reject at .05** at that fixed score using the specified nonrandomized test.

| Grouping and definition | Previous upper tail | Following lower tail | Previous upper tail given following | Following lower tail given previous |
|---|---:|---:|---:|---:|
| Halves, definite | .111 | .022 | .700 | .167 |
| Halves, inclusive | .0145 | .00059 | .636 | .0218 |
| Alternating, definite | .578 | .025 | .903 | .0146 |
| Alternating, inclusive | .451 | .0060 | .788 | .0070 |

Some timing failures remain. Selection of image pairs, personal changes within blocks, confidence, the small conditional support and many exploratory tests all limit interpretation. Testing immediate repetition of a report with all neighbouring positions frozen gives upper tails .500 and .111 in the two definite-report comparisons.

## Inputs and reproduction

* Taya, Gupta, Farber and Mullette-Gillman (2014), [Figure 2A](https://doi.org/10.1371/journal.pone.0108515.g002), [CC BY](https://creativecommons.org/licenses/by/4.0/). We transcribed and grouped the five-bit paths. Both image formats encode the same pixels. Three redness thresholds and two radii per format reproduce the grouped transcription. This checks reading, not the underlying experiment. The [article](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0108515) gives 27 overall, 12 first and 14 subsequent reports. The unresolved difference remains in the output.
* [Marchant et al.](https://doi.org/10.1016/j.concog.2025.103887), [OSF archive](https://osf.io/ht769/), experiments 1 and 2. Use the other-choice response on trials 7, 10, 14. The archived indicator in experiment 2 agrees with that rule. Reports on other trials were 22/924 and 8/492. Keep those out of the switched-choice counts.
* [Grassi et al.](https://doi.org/10.3389/fpsyg.2025.1598254), [OSF archive](https://osf.io/q4ch6/), experiments 1 and 2. Use detection_raw equal to 1 in manipulation order. The paper lists five possible detections in colour. The file has four code 2 and one code 3, which initially failed validation. Its exact meaning is unresolved. Test all four combinations of including these codes. The faces file has six code 2 reports. The strict totals reproduce 185/328 and 110/184. We analysed no pupil traces.

From repository root, with standard Python 3.10 or later, the first two commands need no participant downloads. The third downloads only the four specified archives and writes the verified projections under build. Keep those files local. The last command checks all six tables, including the first two simulations.

~~~sh
module=foundations.agency.aspect.sequence
python3 -m unittest "$module.test_order" "$module.test_paths" "$module.test_carry" "$module.test_joint" "$module.test_swap" "$module.test_mirror"
python3 -m "$module.verify" order swap mirror
python3 -m "$module.sources"
python3 -m "$module.verify"
~~~

The [reader](sources.py) pins original and projected digests. The [replay](verify.py) compares integer counts exactly and allows rounding of reported floats. For a separate raw image check, use [large PNG](https://journals.plos.org/plosone/article/figure/image?size=large&id=10.1371/journal.pone.0108515.g002) and [original TIFF](https://journals.plos.org/plosone/article/figure/image?size=original&id=10.1371/journal.pone.0108515.g002). Convert each to binary PPM with Netpbm and gzip it. Run the [pixel reader](panel.py) on each compressed path. The earlier decoder required an unavailable image library. The final pixel reader needs only the standard library.

| Question | Plan | Returned evidence |
|---|---|---|
| Figure and missing report | [Order](plan.md) | [Tables and marks](order.json) |
| Four more experiments | [Transfer](paths-plan.md) | [Conditional distributions](paths.json) |
| Neighbouring images | [Timing](carry-plan.md) | [Marginals](carry.json), [joint](joint.json) |
| Two counters across devices | [Crossing](swap-plan.md) | [Paired histories](swap.json) |
| Two counters in one device | [Exchange](mirror-plan.md) | [Single histories](mirror.json) |
