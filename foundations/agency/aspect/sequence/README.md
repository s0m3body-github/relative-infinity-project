# Does catching one switched choice help you catch the next?

A person chooses a picture. The experimenter sometimes shows the other picture as their choice. After a person first objects, they object much more often. Did they learn to distrust the display?

Across **four experiments with 182 people**, the reporting rate rose from **18.1% to 77.4%** when we compared trials with no earlier report to trials with at least one. A calculation allowing stable individual differences and a different difficulty at each position expected almost the entire gap. People who often object have more chances to appear in the second group.

This is a retrospective analysis of concurrent reports. Silence can mean many things. Separately, a [simulator experiment](exchange.md) shows how a physical intervention can reveal a feedback mechanism even when its ordinary reports agree exactly with a fixed disposition.

[A test using only returned messages](port/README.md) removes the need to open the device. It also shows how a downstream display can imitate learning.

[Finite memory](finite/README.md) tests how long a change persists after the sender disconnects. Matching every pair of wire errors can still conceal a device that reverses on command.

## A striking example

In [Taya et al. (2014)](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0108515), 32 participants encountered five switched choices. In [Figure 2A](https://doi.org/10.1371/journal.pone.0108515.g002), 12 people made at least one report. They reported 14 of the 30 subsequent switches. Against 12 reports in the other 130 opportunities, that gives a **37.44 percentage point gap**.

We kept each person's total and the number reporting at each position. There are exactly **535,344** ways to arrange those reports. **Every arrangement gives a gap at least as large as the published figure.** The expected gap under the conditional model is 43.73 points. The figure sits at the minimum with 15,119 other tables.

Why? After fixing those totals, exactly 12 reports have to be first reports and the remaining 14 have to be repeats. What can change is how many chances people have to repeat. The figure gives them the maximum possible number. [A short proof and two counting methods](counts.md) establish the result.

The article counts 27 detections including a verbal report. The plotted marks give 26, consistent with the separate follow-up counts in the text. We cannot locate the difference. Adding one report in any of the 134 remaining cells leaves the directional tail probability at least 0.8837.

## Does this transfer to other people?

We then used two experiments each from [Marchant et al. (2025)](https://doi.org/10.1016/j.concog.2025.103887) and [Grassi et al. (2025)](https://doi.org/10.3389/fpsyg.2025.1598254). We knew the papers and inspected their data formats before this analysis. Each study used its own schedule. We preserved position totals separately in each experimental group in the social cue studies. The picture studies use definite concurrent reports. For each experiment the last column counts the fraction of equally weighted rearrangements with at least the observed gap.

| Experiment | People | No previous report | Previously reported | Gap in points | Expected | Upper tail |
|---|---:|---:|---:|---:|---:|---:|
| Social cues 1 | 77 | 32/196 | 15/35 | 26.53 | 27.72 | .919 |
| Social cues 2 | 41 | 10/111 | 7/12 | 49.32 | 45.90 | .250 |
| Colour photographs | 41 | 31/154 | 154/174 | 68.38 | 67.80 | .434 |
| Monochrome faces | 23 | 22/64 | 88/120 | 38.96 | 38.97 | .575 |
| **Four combined** | **182** | **95/525** | **264/341** | **59.32** | **59.13** | **.472** |

These expected values **use each person's final total**. They measure how much the *order* adds once those totals are known. They cannot establish that stable differences generated the totals. A genuine change after a first report could itself alter a person's total and disappear in this comparison.

There is evidence the model misses some timing structure. Read all four experiments backwards and the gap is 43.76 points against 42.51 expected, with upper tail .0128. A future report cannot teach someone about an earlier display. This secondary result cautions against interpreting an association as a mechanism. We made several exploratory comparisons.

## Does an earlier discrepancy matter?

In the two picture experiments, the authors classified pairs by the difference in their appeal ratings. We asked whether a larger difference on one manipulated trial predicted a report on the **next manipulated trial**. Ordinary intervening trials were possible.

* **Current pair.** Reports were more frequent on pairs with less similar ratings. Under our conditional model the common odds ratio was 5.10, with a 95% interval of 2.23 to 13.34. The association was strongest for faces.
* **Preceding pair.** Holding the current category fixed, the estimated ratio was 2.99, with an interval of 0.66 to 60.98. Changing how we grouped positions gave 1.03. Counting uncertain responses as reports gave a tempting upper tail of .0145 in the first grouping.
* **Following pair.** The timing control also produced an association, in the opposite direction. At fixed totals the two scores are strongly anticorrelated. Conditioning on the observed following score leaves just 200 of 9,000 tables for definite reports. The previous score is 138 against 137.9 expected, upper tail .700. With uncertain responses included the corresponding tail is .636.

There is little independent evidence here for a lasting change triggered by the preceding pair. The wide intervals leave substantial effects possible. [Counting details](counts.md) describe what the tests hold fixed and why the timing control cannot identify cause.

## What would settle more?

Randomize whether the first discrepancy is easy or hard to detect. Use an independently assigned, identical-in-distribution second test, including unchanged displays. Record the original choice privately before feedback and allow a separate correction. Compare **all** second responses by first assignment, including people who stayed silent. This separates the effect of the assigned discrepancy from selection on who reports it. Randomizing a later replay would address the separate role of the report itself.

[One device, two counters](exchange.md) · [Calculations and reproduction](counts.md) · [Assumptions](inventory.json) · [Earlier false marks](../choice/distance.md) · [Agency](../../README.md)
