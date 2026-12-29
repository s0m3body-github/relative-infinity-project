# Does a memory search count when it falls outside the interval people report?

**29 December 2026.** A retrospective test on [Bratzke and Bryce (2022)](https://doi.org/10.3758/s13414-022-02510-6) and their [public data](https://osf.io/ygk96/). The paper already reports effects of switching, memory load and response time. We know those results. We have read the design and codebook. This plan fixes a different comparison before computing it or inspecting the individual duration reports. The experiment has already happened and the data are public.

## One search, two possible positions

Everyone sees two or six consonants, then does two speeded tasks. A letter requires a membership decision (M), a digit requires a parity decision (C). Participants estimate **only the time from the second stimulus to their second key press** on a scale from 0 to 2,000 ms.

Compare CM with MC. Both require a switch, two key presses and exactly one memory search. The memory decision is inside the reported interval in CM and precedes it in MC. Participants can anticipate either second task. The experiment varies timing of a required query. It does not independently set memory retention, decision time or physical key mapping.

For a quantity $Y$, define $D(Y)$ as the six-minus-two change in CM minus the six-minus-two change in MC. Use each participant's mean in each condition. Keep all trials with reports, including mistakes, as the primary sample. Check all 32 design combinations in every block before treating the means as balanced. If trials are missing or fields disagree, disclose them before interpreting results.

## Predictions fixed before scoring

1. A fixed price for the total material presented or the number of searches in the whole trial predicts **zero** for $D$ of the reports. A simple positive cost per extra item used inside the reported interval predicts **+149.96 ms**. This is four times the difference between published slopes 53.93 and 16.44 ms per item in [Fortin et al., Experiment 2](https://openaccess.city.ac.uk/id/eprint/2521/). Moving from ordered recall during interval production to membership decisions during speed estimation is an intentionally strong assumption. A positive duration change alone cannot validate that price.
2. Fit three personal readouts on **repeat tasks only** (CC and MM). Center the report and the predictor within each combination of task, size and the two required answer codes. Fit one least-squares slope through zero after centering, constrained to be nonnegative. Use zero if the predictor has zero variance. The candidate predictors are actual second response time, first plus second response times, and first response time alone as an adverse control. The fixed gap cancels. Predict $D$ by multiplying each slope by that predictor's $D$ on switch trials. Save the predictions before scoring switch reports. These predictions require recorded response times. They cannot forecast a person's reaction time from the stimuli alone.
3. Primary score is mean absolute error of the participant contrasts. Report observed minus predicted bias as well. Require the second-response model to improve on **both** zero and the whole-trial model to favor it. Use 97.5% two-sided paired Student intervals on the two mean loss improvements to give a joint 95% guard under the usual assumptions. If either includes zero or favors the other choice, report the comparison as unresolved or adverse. Show individual deletion ranges and participant bootstrap intervals as sensitivity checks. Keep the two fixed predictions and the first-response control whatever the outcome.

## Controls

* Report both orders separately, both repeated sequences, first and second objective times, error rates and the factors in the original paper. Reconstruct the article's exclusion counts using either response wrong, then three sample standard deviations from that person's correct-trial mean for any of the three times. Preserve all-trial scores. Also score the original forecasts on correct trials alone and after those exclusions, where defined.
* The article's text and figure assign different hands to digit parity. Split CM and MC by equality of the required binary codes, then invert the digit code. Do not select a preferred mapping from the scores. Show both splits and keep their balanced average.
* Recompute the contrast in each of the eight blocks and under each participant deletion. Estimate uncertainty across people. Trials are repeated measurements.
* As a separate diagnostic, within person, switch order and both required responses, pair two-item with six-item trials within 10 ms of second response time. Maximize pair count first, then minimize total absolute mismatch with ties resolved in trial order. Compare signed report shifts at matched response times using participants with both orders represented. Repeat at 5 and 20 ms. Matching on a consequence of the manipulation can select different trials. No causal effect at a fixed response time follows.

These data can test a rule for a report. No claim about elementary subjectivity or the source of uncertainty depends on its score.
