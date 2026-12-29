# Can the readout change with the stimulus?

**29 December 2026. Follow-up planned after the [initial analysis](results.json).** Both planned averages are positive. But even with **both** timeline widths frozen inside each stimulus condition, conversion by the recorded trial length gives a small positive average determinant. Each condition has its own ratio of the two frozen widths. This means we need a test that survives a different gain in every condition.

## A prediction for three trials

Take three trials from one person with the same onset delay and stimulus codes as in the [original plan](protocol.md). Draw a point for each trial, with the first response time on the horizontal axis and the second on the vertical. Do the same for the two reports. For points $u_i,u_j,u_k$, let

$$
A(u)=(u_{j1}-u_{i1})(u_{k2}-u_{i2})-(u_{j2}-u_{i2})(u_{k1}-u_{i1}).
$$

This is twice the signed area of their triangle. If the reports track the two times exactly, both triangles turn in the same direction. If two expected reports come from fixed multiples of one varying number plus offsets, the three expected points lie on one line. The line can now change between **every** pair of stimulus conditions and every pair of participants.

Score each triple by $\mathrm{sign}(A(X))\,A(Y)$ in squared milliseconds, where $X$ contains response times and $Y$ contains reports. An exactly flat response triangle contributes zero. The sign limits the weight of extreme response times. Under the one-number hypothesis the expected score is zero. Expanding $A(Y)$ cancels all products of two reports from the same trial. Given the timings, conditions and scalar values, it is enough that errors have zero mean and cross-trial products have zero expectation. Within a trial even correlated errors are allowed. A shared serial error can break this argument.

## What will count

Use **all** triples in each exact stimulus cell, all trials first. Take each person's mean over their triples, then weight people equally. Use direct reports and four milliseconds per pixel for the two main samples. Require a positive lower bound of the two-sided 97.5% Student interval for each sample, as before. Report the individual experiments, the filtered results, signs across people, participant deletions, and the share of triangles with the same orientation (ties count half). The share is descriptive. Zero expected area does not imply 50% orientation agreement.

Repeat using the recorded total, including the two frozen-width controls. With both widths frozen, the score must now be zero even under conversion by the recorded length. Include the supplied markers of 1B and the duplicated single report in the scale study. Repeat with at most one trial from any block per triple where possible, to reduce sensitivity to short-term serial error. Report missing participants.

As an independent check, recover the original determinant using sums of within-cell pair differences, with each pair weighted by the reciprocal of its cell size. For each cell check the area identity $\sum_{i<j<k} A(X) A(Y) = n \det(X_c^\mathsf{T} Y_c)$ for centered coordinates. Check exclusion counts independently and compare both pooled and participant-average rates to the printed percentages. Keep discrepancies.

A single number read through two curved functions can still trace a triangle. This check also allows separate memory of events, post hoc reconstruction, or cues from the apparatus to explain a positive result. No new participants or independent confirmation are involved.
