# How sensitive is the result to a few revealing trials?

These checks were chosen after seeing the [main comparison](protocol.md). They reuse its observations. The main score, three samples and threshold stay fixed.

## Let an adversary replace reports

Suppose an ordinary two-state response is available on every trial, conditional on the actual past. Even after seeing the rhythm and that response, an adversary may replace the response on up to `L` trials per listener. The replacement can be perfect. Score the actual later history, including any feedback to the listener. Assume that earlier replacements and potential responses reveal nothing about future draws. The schedule, labels, eligibility and record of missing attempts stay fixed.

For a component of the credit mixture, replacing an observed factor `F` by its minimum `1 − w` divides the product by `F/(1 − w)`. Divide out the largest `L` such ratios before averaging the 27 products. Allow the damaging positions to differ across components. This gives a conservative lower bound on the score of the underlying two-state responses, even though their values on the replaced trials are unknown. That score has expectation at most one by the same conditional argument. If the bound stays high, a few exceptional reports cannot explain it under those assumptions.

Show the first allowance for which the cohort mean falls below 60, the surrounding means, and the number of people required to exceed the cap at 0, 1, 2, 4, 8 and 16 replacements. Repeat at 20 ms, and at 20 ms with the additional 0.05 conditional credit allowance. The smallest cap surviving the comparison is neither a measured frequency nor a construction attaining the observations. These diagnostics do not identify which reports used which states.

## Try to predict the assignments without the reports

Check a vulnerability in the premise. Given the previous three-interval label in a block, try to predict whether the next new one has the same total, same order, same rank at each of the three positions, or same direction of the first comparison. Weight matches by 1/4, 1/2, 2 or 4 and others by one. Normalize each predictor over the remaining labels and divide the mass of the actual label by the uniform probability. Average the 24 products per listener. A prefix gap pays the smallest possible factor there. Give unreadable runs zero. Score a forced cyclic order as a positive control on a known list. This audit could reveal a simple regularity. Low evidence cannot establish randomization, concealment or the absence of other cues.

## Numerical check

Recompute the joint result using raw distances in seconds, a separate implementation of the history and log products, and compare the adverse 20 ms corners. Check the maximum loss calculation against exhaustive subset removal, and the schedule scores against all lists of a small example. Report disagreements before interpreting a crossing.
