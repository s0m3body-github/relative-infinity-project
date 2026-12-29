# Can two timing judgments come from one remembered number?

People responded to two stimuli and then estimated how long each response had taken. **One remembered number read out in two fixed proportions falls short** under the error assumptions below. When the proportions can vary with the stimulus, the evidence is strongest for direct estimates. The corresponding timeline result becomes inconclusive after removing unusually fast or slow responses.

This is a retrospective test of a particular account of **reports**. It narrows the [duration question](../../README.md) to what information a pair of judgments preserves. The data allow memory for separate events, reconstruction from cues, or nonlinear responses to one signal. They cannot establish that a participant experienced time in two streams, identify a neural clock or distinguish quantum from classical randomness.

## What was measured?

* In [Bratzke & Bryce (2023)](https://doi.org/10.1007/s00426-022-01762-z), 16 people estimated the time from each stimulus to its response on two scales. In a separate half they reported only total time. We duplicated that single answer as a control.
* In [Bryce & Bratzke (2022)](https://doi.org/10.1007/s00426-021-01545-y), people placed stimulus and response markers on a shared timeline. For each task we took the response position minus the stimulus position. We used the same four milliseconds per pixel throughout, a unit choice that leaves the sign of the test unchanged. The five experiments with all four markers placed by participants each contribute 16 people. Experiment 1B supplied the first interval and reused the people from 1A. We kept it separate.

We [specified the comparison](https://github.com/s0m3body-github/relative-infinity-project/commit/e4267530ad07b7d5a61023fcf5a081b5467cba3d) after reading the studies and before fitting these measures. Compare only trials from the same person with the same stimulus onset delay and recorded stimulus codes, including difficulty. Keep trials with errors. Each person's two reports are regressed on both measured response times after subtracting the means for each condition. Call the resulting matrix of four slopes $B$, with times down the rows and reports across the columns.

If both reports track the same number in fixed proportions, the columns of their expected slopes point along one line. The determinant $B_{11}B_{22}-B_{12}B_{21}$ should average to zero. If each tracks its own time perfectly, the determinant is one. Compute it **before** averaging across people. Different people can have different proportions.

| Reports | Trials | Mean own-time slopes | Positive determinants | Mean determinant and 97.5% interval |
|---|---:|---:|---:|---:|
| Separate scales | 2,304 | 0.229, 0.391 | 15/16 | 0.141 [0.028, 0.254] |
| Timelines, five experiments | 17,664 | 0.319, 0.201 | 65/80 | 0.066 [0.029, 0.103] |
| 1A | 3,456 | 0.379, 0.189 | 11/16 | 0.055 [−0.054, 0.163] |
| 1C | 3,456 | 0.298, 0.188 | 13/16 | 0.069 [0.029, 0.109] |
| 2A | 3,840 | 0.426, 0.186 | 16/16 | 0.138 [0.030, 0.247] |
| 2B | 3,456 | 0.252, 0.153 | 10/16 | 0.004 [−0.103, 0.111] |
| 2C | 3,456 | 0.237, 0.286 | 15/16 | 0.064 [0.027, 0.101] |
| 1B, first interval supplied | 3,456 | 1.059, 0.197 | 15/16 | 0.297 [0.140, 0.454] |
| Duplicated total | 2,304 | 0.047, 0.787 | 0/16 | 0 [0, 0] |

The first two rows are the planned tests. Both own-time slopes must be positive and both intervals must exclude zero on the positive side. They do. The other rows are diagnostics. Experiments 1A and 2B individually remain inconclusive. The intervals use variation across people, assuming independent participants and a suitable Student approximation. The timeline result applies to this mix of experiments.

**What happens when the two actual times move in opposite directions?** Across 1,679 comparable pairs on separate scales, average agreement with the first interval was 50.9% and with the second 62.9%. Across 11,519 timeline pairs these figures were 54.3% and 52.7%. Ties count half. Both rankings were strictly right on only 20.8% and 17.1% respectively, both wrong on 8.2% and 10.5%. People receive equal weight. Pairs reuse trials. A positive determinant leaves substantial room for inaccurate judgments.

## How much timing did the conversion supply?

The original timeline analysis converts a width $w$ in pixels to $w\,T/1000$ milliseconds, using the recorded length $T$ of that trial. This is reasonable for locating an event relative to the trial. It brings objective timing into an estimate used to predict objective timing. To see the effect, replace the second width by its mean within each person and stimulus condition. The second marker interval can now convey **no** trial-to-trial variation inside a condition.

| Timeline calculation | Slope of second report on second time, controlling first | Mean determinant |
|---|---:|---:|
| Fixed units | 0.201 | 0.066 |
| Participant's later estimate of total duration | 0.325 | 0.127 |
| Recorded total duration | 0.470 | 0.163 |
| Second width frozen, fixed units | 0 | 0 |
| Second width frozen, recorded total | 0.250 | 0.095 |
| Both widths frozen, recorded total | 0.250 | 0.003 |

With the second width frozen the recorded scale alone produces a slope of 0.250 [0.218, 0.282]. This is a control on the conversion. Subtracting slopes from different conversions would not identify a fraction of subjective time. We reconstructed the participant's estimate assuming the reported 2–6 second scale spans pixels 340–1340 linearly.

Even with **both** widths frozen, the last determinant has interval [0.00036, 0.00571]. The ratio of the two frozen widths varies between stimulus conditions. This prompted the [three-trial test](triangles.md) allowing that ratio to change.

## Can the proportions change with every stimulus?

Take three trials with the same stimulus combination for one person. Plot each trial as a point using its two actual times. Then plot the corresponding pairs of reports. If each expected report is a fixed multiple of one number plus an offset **within just these trials**, the expected points lie on one line. Measure twice the area of the reported triangle, positive when it turns in the same direction as the actual triangle and negative when it turns the other way. Under the same error assumptions the expected score is zero. [Derivation and plan issued after the first comparison](https://github.com/s0m3body-github/relative-infinity-project/blob/76fb6afaa3a6dcf24fb02fe5b63de66670dedacd/foundations/agency/duration/two_reports/triangles.md)

| Sample | Triples | Positive participant means | Mean score in ms² and 97.5% interval | Same direction, ties half |
|---|---:|---:|---:|---:|
| Separate scales | 7,680 | 15/16 | 3,690 [1,295, 6,085] | 53.52% |
| Separate scales after exclusions | 4,376 | 14/16 | 4,386 [1,138, 7,633] | 54.17% |
| Five timelines | 74,496 | 57/80 | 10,011 [3,467, 16,556] | 50.86% |
| Five timelines after exclusions | 46,765 | 49/80 | 7,220 [−351, 14,791] | 50.68% |

Both planned all-trial comparisons pass. **The filtered timeline result is inconclusive.** Only 2B and 2C individually have positive lower endpoints with all trials. Neither retains one after exclusions. The area score weights larger report triangles more heavily. The same-direction share shows how little trial-level agreement this can take. The scale of the area itself depends on the units chosen for the markers. Inference still uses people, with each person weighted equally.

Taking each point from a different recorded block leaves 30,720 timeline triples and a mean of 9,833 [3,102, 16,564]. No three-block combination exists for the separate estimates. This check is unavailable for all 16 people in that study. The duplicated total and both frozen widths each give exactly zero for **every** triple, even when the widths use the recorded total. Freezing only the second width and using the recorded total still yields 19,912 [2,803, 37,020]. The first width can vary independently of the conversion.

The [calculation](triangles.py) also reconstructs each original determinant from pair differences. The largest discrepancy in the reported means is below $5\times10^{-16}$. The [two analyses](triangle-results.json) share participants, source files and decoding. Agreement is a check on the arithmetic.

## Can we reproduce the exclusions?

Two implementations of the [filters](exclusions.py) retained exactly the same rows. We apply the deposited scripts' rules for correct answers, both response times inside three sample standard deviations by participant, onset delay and difficulty, then a response separation above 100 ms. For the scale study, both report tasks enter the thresholds together. This gives 4,608 → 3,909 → 3,783 → 3,748 as in the script. The timeline percentages below use the number reaching each step as the denominator.

| Experiment | Trials through the three cuts | Outliers, pooled / printed | Grouped or reversed, pooled / printed |
|---|---|---:|---:|
| 1A | 3,456 → 3,039 → 2,958 → 2,949 | 2.67 / 2.67% | 0.30 / 0.30% |
| 1B | 3,456 → 3,096 → 3,023 → 3,015 | 2.36 / 2.36% | 0.26 / 0.30% |
| 1C | 3,456 → 2,999 → 2,911 → 2,901 | 2.93 / 2.89% | 0.34 / 0.36% |
| 2A | 3,840 → 3,294 → 3,188 → 3,176 | 3.22 / 3.22% | 0.38 / 0.38% |
| 2B | 3,456 → 2,980 → 2,898 → 2,844 | 2.75 / 2.75% | 1.86 / 1.68% |
| 2C | 3,456 → 3,088 → 2,995 → 2,972 | 3.01 / 3.13% | 0.77 / 0.71% |

All six error rates match. Averaging the percentages of individual participants recovers the differences in 1C and 2B. Neither that average nor pooling recovers all printed percentages in 1B and 2C. We leave those differences unresolved. These are reconstructions from the deposits, with no access to the authors' original analysis environment.

### Which cut changes the result?

The [diagnostic plan](https://github.com/s0m3body-github/relative-infinity-project/blob/72e6f9036d62802ee21ccfbcecd0877f54a7edef/foundations/agency/duration/two_reports/README.md#which-cut-changes-the-result) followed the filtered result. The first loss of a positive lower bound occurs at the response-time cut. Direct estimates keep a positive lower bound throughout.

| Five timelines | Trials | Person and stimulus combinations with three or more trials | Mean score in ms² and 97.5% interval |
|---|---:|---:|---:|
| All | 17,664 | 3,840 | 10,011 [3,467, 16,556] |
| Both answers correct | 15,400 | 3,079 | 12,156 [4,183, 20,128] |
| Also within three standard deviations | 14,950 | 2,950 | 7,375 [−99, 14,849] |
| Also responses separated by over 100 ms in order | 14,842 | 2,898 | 7,220 [−351, 14,791] |

Why can removing 450 trials change so much? A condition with three repetitions loses its only triangle when just one trial goes. More generally, if $m$ trials remain, give the old mean of that condition the new weight $\binom{m}{3}$ in that person's average. This gives the exact expected score under uniform removal within each condition at the observed sizes, since every old triple has the same chance to survive.

At that step the score falls by 4,781 ms². Reweighting the old means accounts for 3,568 of the decrease. Which trials survive **inside** conditions accounts for the remaining 1,213. This is an arithmetic decomposition. Across the entire sequence the paired change is −2,791 [−8,640, 3,057]. We cannot conclude that the complete filter reliably reduces the score. Leaving out each experiment in turn keeps all five all-trial lower bounds positive. After filtering, three of those five intervals include zero. [Calculation](selection.py) · [Results and controls](selection-results.json)

## Assumptions and adverse checks

For one participant write $Y_i=a_{c(i)}+z_i b+e_i$, where $a_c$ is a pair of offsets for each condition, $z_i$ is any scalar and $b$ is a fixed pair of gains. Conditional on the times, conditions and signals, assume errors with zero means and zero cross-trial covariances. Write $B=PY$ for the least-squares map after centering. Its mean is an outer product since $P$ kills offsets. The two noise products in its determinant have the same within-trial covariance term $P_{1i}P_{2i}\,\mathrm{Cov}(e_{i1},e_{i2})$. They cancel. Cross-trial terms vanish by assumption. Arbitrary nonlinear readouts evade this test. For instance, if both the times and the reports are $(z,z^2)$, one varying number can give $B=I$.

* Splitting each person's trials chronologically and crossing the two halves' slope columns gives 0.121 [0.004, 0.238] and 0.069 [0.040, 0.098]. Serial dependence may persist across halves.
* Deleting one person at a time gives means of 0.103–0.150 and 0.060–0.074. Percentile intervals from 20,000 participant resamples are [0.062, 0.252] and [0.030, 0.101]. None of 1,000 within-condition shuffles of the paired reports reached the observed mean in either sample. This checks trial alignment under exchangeability. Shuffling breaks even a single informative signal.
* Reconstructing the authors' filters leaves 1,871 paired direct estimates and 14,842 timelines in the two main samples. The determinants are 0.210 [0.079, 0.341] and 0.068 [0.023, 0.114]. The interval for 2C now includes zero. Some published exclusion percentages differ from the reconstruction.
* All main reports were present. We retained very long recorded times, including a 66.8 second response in 2C, and reversed marker pairs as signed widths. The scale deposit uses order codes 0 and 1 where its dictionary says 1 and 2. We use `IntroTask` directly. No fitted design was singular.

## What should change in the next experiment?

The [previous study](../order/README.md) proposed asking for just one interval chosen at random after both responses. Here people knew which reports to prepare. The randomized question remains open. Use a fixed report scale independent of the trial clock. Balance repeats within each stimulus combination and requested interval, with enough repetitions to survive exclusions. Publish the outcomes on all trials alongside the exclusions. A change of question should reverse the ordering on trials where the two times move in opposite directions if people can selectively retrieve either interval.

The [late-cue follow-up](../after_cue/README.md) found an auditory experiment that asks the question after retention. It shows why remembering which of two known durations came first can suffice and proposes a test that removes that shortcut.

## Reproduce

From the repository root, place [Data.csv](https://osf.io/download/pkbsn/) from [9qmn8](https://osf.io/9qmn8/) and all six `Exp*.RData` files from [kd3r2](https://osf.io/kd3r2/) in `build/reports/` unchanged. [Sources and hashes](sources.json) give direct links. The [reader](data.py) accepts only those file digests and reads the numeric columns of these particular R files. Use Python 3.12 with NumPy and SciPy.

```sh
python3 -m unittest foundations.agency.duration.two_reports.test_data foundations.agency.duration.two_reports.test_analysis foundations.agency.duration.two_reports.test_triangles foundations.agency.duration.two_reports.test_selection
python3 -m foundations.agency.duration.two_reports.analysis build/reports
python3 -m foundations.agency.duration.two_reports.triangles build/reports
python3 -m foundations.agency.duration.two_reports.selection build/reports
```

Compare the three analyses with [results.json](results.json), [triangle-results.json](triangle-results.json) and [selection-results.json](selection-results.json) at absolute tolerance $10^{-8}$. [Initial plan](protocol.md) · [Dependencies](inventory.json) · [Calculation](analysis.py)
