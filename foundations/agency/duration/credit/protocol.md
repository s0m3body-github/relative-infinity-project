# Can two states carry the information in a near miss?

This plan follows the [earlier scores](../sequence/README.md), including the early-block advantage and its loss under a 20 ms timestamp stress. We know those results and the completed-table summaries for both other experiments. This is a retrospective test. We fix the statistic before computing it. Do not select a listener, position, scoring width or block after seeing the results.

## Question

A listener hears three intervals. At the end of retention allow the responding system the whole past and the schedule of trial types, including repeated attempts already made. Suppose at most **two distinguishable states** about this particular rhythm reach the presses. Count every available target-dependent path, including traces outside the listener, total elapsed time, motor preparation, or a helpful reference. Computation, shared independent noise and knowledge of the remaining list are free. The analyst knows the target for scoring. The listener has no access to the analyst's labels.

For the main comparison there are 18 possible rhythms at the start of each block. Neither the order nor the total is given away. A good answer can preserve some information even when it gets the closest two intervals in the wrong order. Give partial credit without choosing a tolerance for success.

## Scoring and decision

For each remaining profile `x` form the three-vector of nominal intervals in seconds. Use the [deposited stimulus sets](../sequence/sources.json), the original unrounded item durations in the two behavioral tables and the 2:3:4 proportions at the three nominal totals for the recording markers. Let `m` be the grand mean interval of the 18 templates in that experiment. For a press-interval triple `y` define

    center(x) = m + c (x − m)
    q(x | y) ∝ exp(−‖y − center(x)‖² / (2 (s m)²)).

Normalize over all remaining profiles in the current comparison. Only then read off the credit of the actual profile. Use all nine combinations of `c` in {0.4, 0.7, 1} and `s` in {0.1, 0.2, 0.4}. These are fixed ways of allocating credit, with no Gaussian error assumption about people.

For `r` alternatives left out of `d` initially, a `K`-state record can earn conditional expected credit at most `min(K/r, 1)` under a fresh uniform shuffle. Fix independent noise and prior information. For each of its at most `K` possible outputs, credit sums to one across labels. The encoder can only choose among those outputs. The same argument applies conditionally after every history. Future unseen assignments must remain uniform among those left, given everything granted to the decoder. A predictable list could defeat the test.

For `r > K` use the factor

    w = b (r − K)/(d − K)
    F = 1 − w + w q(actual | y)/(K/r).

Otherwise use one. Use `b` in {0.25, 0.5, 0.75}. Multiply through each person's blocks for each of the 27 rules, then average the 27 products equally. A missing or invalid observation gets zero credit, hence factor `1 − w`. Conditional expected factors are at most one. Iteration and averaging preserve this bound, without independence between trials or people. This nonnegative statistic is an [e-value](https://arxiv.org/abs/1912.06116).

Use **60** as the cohort threshold for the two-state joint test, allocating 0.05 equally over three samples. For each cohort also remove the largest values one at a time, checking the same threshold on the remaining mean. If at most `j` people violate the restriction, the mean of the smallest `n − j` values is bounded by the mean over a fixed subset of `n − j` people who satisfy it. This gives a lower bound on how many exceptions are required. No pooling across experiments. Report medians and the effect of deleting the strongest person. These are conditional reference thresholds given the design and this fixed rule. Previous inspection precludes a prospective error guarantee for the research process.

## Inputs and missing attempts

* Use the [event recovery](../sequence/event-plan.md) unchanged, with all 23 people, 184 runs and 3,312 assignments. Keep first presentations. Give each of the five unusable runs the worst possible product across all 18 slots. Replay the earlier results before interpreting the new ones.
* For [behavioral Experiments 1 and 2](https://doi.org/10.1037/xlm0001449), require 54 distinct completed trial indices per block and all 18 distinct three-interval assignments. Use **only the consecutive prefix from trial 1 before the first index gap**, including other trial types when checking continuity. At a gap, charge one worst-case three-interval factor at the next remaining count and stop that block. This pessimistically pays for a possible first failure before stopping. Keep a second control paying the worst factor for every unused slot. Halt these transfers if the indices are inconsistent. They require that indices record every attempt from one and that first presentations obey the shuffle assumption. Count the participant screened out of Experiment 1 at zero evidence, giving 22 and 14 recruited people in the two experiments.
* Preserve the distinction between the 23 event participants and the stopped analysis of the 20-person behavioral release. Do not add the earlier MEG table as another sample. No claims of independent replications.

## Attempts to break the comparison

Give the decoder the exact total and condition on the interleaving of totals (`d = 6`), with one or two states about order. Separately give the exact order and condition on its interleaving (`d = 3`), with one state about scale. Also compare joint budgets of one, three and four states. Keep these diagnostic. Reverse all target ranks as a negative control by reversing the template ranks assigned to each candidate label. Verify the score against a decoder that always chooses the best of two fixed response templates on a toy schedule.

Stress the joint two-state test separately with press timestamp errors of 5 and 20 ms, an extra conditional credit allowance of 0.02 and 0.05 (add to `K/r` and cap at one), and 20 ms combined with 0.05. Use the worst credit over all 16 corners of the four press-time errors. Negative log credit is convex in the press times since log likelihood ratios are affine, so these corners suffice. Give zero credit if a duration could become nonpositive. Keep eligibility fixed. The allowance can cover an unrestricted path used on at most the stated conditional probability of trials, or that amount of total variation from the uniform assignment. No claim about actual instrument accuracy or shuffle quality.

A crossing challenges only the specified state budget and access restrictions. A lookup table with 18 states can encode every template. A single continuous physical variable could carry many distinctions. Neither subjective experience nor quantum openness is an outcome of this test.
