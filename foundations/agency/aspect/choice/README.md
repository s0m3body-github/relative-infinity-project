# Does explaining a false answer change what you say later?

[Analysis plan](plan.md) · [Returned estimates](results.json) · [Missing data and selection checks](audit.json) · [Mechanisms](study.py) · [Assumptions](inventory.json) · [Report experiments](../reports.md)

**A week later the group asked to give reasons showed a larger shift toward the false feedback in both experiments.** The estimated differences were 3.25 and 5.51 points on a 0–100 scale after subtracting the change on untouched items. Only the second experiment individually excludes zero at the nominal 95% level. The same later answers can arise with the original mark still intact.

[Does a bigger discrepancy persuade more or provoke a correction?](distance.md) A model of movement toward the display can fit the group means closely yet fail when tested against the size of the false mark. The [assignment audit](distance-checks.md) explains why the first attempt to use this perturbation was unreliable.

## What was changed?

[Nisbett and Wilson](https://doi.org/10.1037/0033-295X.84.3.231) questioned how much a verbal explanation reveals about the process that produced a judgment. In [Johansson et al.'s face choices](https://www.lucs.lu.se/fileadmin/user_upload/lucs/2011/01/Johansson-et-al.-2005-Failure-to-Detect-Mismatches-Between-Intention-and-Outcome-in-a-Simple-Decision-Task.pdf#page=3), participants detected 46 of 354 swaps during the task. People could give reasons for a face they had passed over. [Their follow-up](https://www.lucs.lu.se/fileadmin/user_upload/lucs/2011/01/Johansson-et-al.-2006-How-Something-Can-Be-Said-About-Telling-More-Than-We-Can-Know.pdf) takes up what such accounts tell us. Failure to correct a display does not establish that the earlier choice was forgotten. [A separate recall experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC4033137/#s5) recovered some original ratings even after undetected changes.

We need a comparison that varies the request for reasons. In two [experiments by Strandberg et al.](https://doi.org/10.1037/xge0000489), people rated 12 political statements. The experimenter showed four ratings again, two covertly moved to the other side of the midpoint. Our analysis uses those four targets. Both randomized groups acknowledged the displayed answers. One group also had to explain. Both rated the statements again minutes later and roughly a week later, before debriefing. The archive's “No talk” group still acknowledged the answer. This tests the **additional request for reasons**. People were asked for their current attitudes, a different task from recalling an original mark.

This is a post hoc reanalysis of [released data](https://osf.io/x5cmq/). We read the paper and inspected sample rows in both files before fixing the contrast. The [paper](https://www.lucs.lu.se/fileadmin/user_upload/lucs/2018/08/Strandberg-Siv%C3%A9n-Hall-Johansson-P%C3%A4rnamets-False-Beliefs-and-Confabulation-Can-Lead-to-Lasting-Changes-in-Political-Attitudes-2018.pdf#page=4) reports 150 and 264 recruited. The files retain 140 and 232 participants respectively. We cannot recover the missing participants' ratings.

## Compare people as assigned, including those who corrected the display

For initial rating $x$ and later $y$, score $x-y$ if $x\ge50$ and $y-x$ otherwise. Positive values mean movement toward or through the midpoint. The score agrees with the negative of the released signed change to within $10^{-13}$ wherever comparable. For each person subtract the mean on untouched items from the mean on altered items, using available pairs on each side. Compare the person means in the explanation and acknowledgment arms. This lets ordinary drift and regression toward the midpoint occur in both groups.

| Delay | Experiment | People, acknowledge / explain | Explain minus acknowledge | 95% bootstrap interval | Permutation p |
|---|---|---|---:|---|---:|
| Week | 1 | 70 / 70 | +3.245 | [−2.458, 8.880] | .267 |
| Week | 2 | 117 / 114 | +5.512 | [0.760, 10.378] | .027 |
| Minutes | 1 | 70 / 70 | +2.792 | [−3.379, 8.961] | .379 |
| Minutes | 2 | 117 / 115 | +3.324 | [−0.962, 7.740] | .136 |

The week was the primary delay. Dropping initial midpoint marks gives +3.68 and +5.86 there. For each comparison we resample people within arms and separately shuffle whole people's assignments within experiment, 20,000 draws each. Intervals are percentiles, tests two-sided and unadjusted. The permutation reference assumes exchangeability in the available sample. Assignment does not protect against differential dropout.

**Exploratory pooling.** Weighting the two contrasts by retained cohort sizes 140 and 232 gives +4.66 [0.98, 8.37] at a week and +3.12 [−0.40, 6.69] at minutes. Allow every absent rating among retained participants to vary across the scale, restoring two items on each side per person. The conservative range of possible pooled week estimates is +3.76 to +5.99. That is a missing-cell sensitivity range, separate from sampling uncertainty. None of these comparisons establishes an increase with time.

## A tempting comparison is sensitive to selection

The request for reasons also went with about ten percentage points more corrections in each sample. Looking **only** at altered trials without a recorded correction changes who is compared. The raw week differences there are +7.32 and +11.55. Those use items, omit the untouched subtraction and answer a different question.

Consider the items that would go uncorrected under either instruction. Let $q_i$ be the observed fraction uncorrected among usable altered trials in arm $i$, with explanation arm 1. Suppose at most $\epsilon$ of all such trials would go uncorrected **only** with explanation. The common fraction is at least

$$\pi=\max(0,q_0+q_1-1,q_1-\epsilon).$$

Within each uncorrected group that population must occupy at least $\pi/q_i$ of the observations. Retain that much from the low and high tails in turn, fractionally at ties. Subtract opposite extrema across arms. This extends the [trimming argument of Lee](https://academic.oup.com/restud/article-abstract/76/3/1071/1590707) to an explicit allowance for exceptions.

| Week, empirical margins | Experiment 1 | Experiment 2 |
|---|---:|---:|
| Explanation can only increase correction | [1.77, 13.44] | [5.55, 18.85] |
| Allow five percentage points of exceptions | [−4.73, 19.11] | [−1.97, 26.90] |
| Smallest exception share admitting zero | 1.25% | 3.59% |

These are sensitivity calculations treating observed item distributions as population margins with comparable availability across assignments. They have no sampling adjustment. We cannot see how a particular item would fare under both instructions.

**Archive discrepancy retained.** Experiment 1 has 134 recorded corrections among 277 explicit labels on 280 altered trials. Experiment 2 has the published 234 corrections and 464 altered trials, but only 462 explicit labels. Two acknowledgment entries are missing. We leave the denominator check flagged. Across every completion of the three and two missing labels respectively, the exception thresholds range from 1.04–1.66% and 3.46–3.73%. Our primary comparison never uses the correction label.

## Where could the change happen?

Give a controller its first mark $x$, displayed value $d$ and its own response $a$ (1 if left uncorrected, 0 if corrected). For a specified delay consider a single gain $0\le g\le1$.

* **Write during explanation.** Retain $x+ag(d-x)$ and later emit it.
* **Reconstruct when queried.** Keep $x$ intact, retain the display and response separately and perform the same combination when asked.

They agree trial by trial. The toy controller only models a component of the displacement above ordinary drift. For each delay fit the ratio of mean excess shift to mean directed uncorrected display displacement in experiment 1, clipped to [0,1]. Fit this once across both arms with equal arm weight or once per arm. Supply actual display distances and correction actions in experiment 2, omitting altered items missing these fields. This is a conditional transfer check. It does not predict who corrects.

| Mean absolute error across the two experiment 2 arm means | Minutes | Week |
|---|---:|---:|
| No shift | 11.96 | 7.31 |
| Copy every uncorrected display | 7.78 | 12.51 |
| Shared gain | 2.89 | 3.23 |
| Separate gains | 0.55 | 2.90 |

The separate gains still underpredict both week means. They give 2.69 and 6.12 against 4.46 and 10.15 on the eligible subset. Fitting each delay separately supplies no model of decay.

**What would separate the mechanisms?** In the simulator disconnect the saved display after encoding and before the next question. The first device keeps the shift, the second returns $x$. This is an intervention on distinct physical registers. The human studies did not perform it. A useful next human comparison would separately elicit the original mark and the current attitude, randomizing which question comes first. Preserved recall alongside changed endorsement would challenge a single overwritten register. Neither answer independently identifies the origin of the uncertainty under the [sealed-tape theorem](../../uncertainty/sealed.md).

## Reproduce from the two public files

From the repository root with Python and NumPy, fetch the [first](https://osf.io/download/zc3bj/) and [second](https://osf.io/download/ra24p/) tables. The [importer](sources.py) checks both original and selected-column digests. Alternatively give it a directory containing zc3bj.txt and ra24p.txt. Only aggregate outputs are published here.

~~~sh
python3 -m foundations.agency.aspect.choice.sources
python3 -m unittest foundations.agency.aspect.choice.test_study foundations.agency.aspect.choice.test_challenge
python3 -m foundations.agency.aspect.choice.study
python3 -m foundations.agency.aspect.choice.challenge
~~~
