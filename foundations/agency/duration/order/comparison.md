# Two clocks that disagree about which trial lasted longer

**Follow-up, 29 December 2026.** We saw the [aggregate score](results.json) before designing these diagnostics. The original [plan](protocol.md) and its decision stand. A low average absolute error did not establish superiority and the estimates were sensitive to removing trials. We know the authors reported a positive association with second response time. We want to see what happens when two duration measures predict opposite rankings.

## A comparison that requires no conversion to milliseconds

Within each person, pair switch trials with the same task order, list size and both required answer codes. These conditions hold the required hand sequence fixed under either published key mapping. There is one trial per cell per block. Use every unordered pair across blocks.

Restrict to pairs where the second response took longer in the trial whose **sum of response times was shorter**. The first stimulus to final response interval has a fixed 200 ms gap that cancels. Preparatory list display, ready time and the report itself are outside both clocks. An increasing readout of second response time and an increasing readout of the total therefore predict opposite orderings, regardless of curvature. A clock using only condition labels predicts a tie. Give the second-response clock one point for the correct ranking, zero for the reverse and half for a tied report. Exclude exact ties of objective predictions. Average the fraction across people with eligible pairs. The 20 people are the sampling units.

Check all trials, then restrict both members to correct trials with both total intervals including the gap at most 2 s. This guards against response errors and a reporting scale that ends at 2 s. For each comparison use a two-sided 97.5% paired-person Student interval around the mean fraction. Require both lower endpoints above half for a consistent directional result. Keep the two orders, adjacent blocks only, all correct, the original three-SD rule and every one-person deletion as diagnostics. Report the support in each. Shift all reports by the same nonzero block offset modulo eight inside each person's cells, retaining the original objective pairs. Show all seven shifts as a check on alignment. Drift may break the exchangeability needed for a randomization test.

A group advantage on these pairs can coexist with poor prediction of a list-size effect. Within a pair there is no change in list size. This test cannot determine whether a person timed a stage directly or inferred its length from correlated cues.

## An independent check of exclusions

The source analysis removes trials with at least one error and then outlying times. Our first implementation retained 4,115 trials. It disagreed with the fraction reported and several printed effects. Keep that analysis intact. Test these variations against **all** published timing main effects and F statistics together, including the interaction F values and the fraction removed. Use rounding to the printed precision. No partial match establishes the original pipeline.

* Compare pooled within-person cutoffs, cutoffs stratified by size, switch, their combination, ordered sequence, second task, and ordered sequence with size. Use three standard deviations with both sample and population denominators. Test absolute and upper-tail exclusions.
* Use a simultaneous rule on correct trials, all six sequential orders with limits recomputed after each removal, and a simultaneous rule calibrated before removing errors.
* For each variation, use both pooled participant means in each switch-by-size cell and equal weighting of the two orders making up each cell. Show the range of report contrasts across admissible variants. Preserve the originally frozen predictions.

The variations are diagnostic. We will not replace the original result with a more favorable variant.
