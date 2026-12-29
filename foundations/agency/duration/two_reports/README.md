# Can two timing judgments come from one remembered number?

People responded to two stimuli and then estimated how long each response had taken. **Both sets of reports carry timing differences that a single number read out in two fixed proportions fails to explain** under the error assumptions below. Accuracy on individual trials was modest. The way the experimenter converts a mark into milliseconds also matters.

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

## Assumptions and adverse checks

For one participant write $Y_i=a_{c(i)}+z_i b+e_i$, where $a_c$ is a pair of offsets for each condition, $z_i$ is any scalar and $b$ is a fixed pair of gains. Conditional on the times, conditions and signals, assume errors with zero means and zero cross-trial covariances. Write $B=PY$ for the least-squares map after centering. Its mean is an outer product since $P$ kills offsets. The two noise products in its determinant have the same within-trial covariance term $P_{1i}P_{2i}\,\mathrm{Cov}(e_{i1},e_{i2})$. They cancel. Cross-trial terms vanish by assumption. Arbitrary nonlinear readouts evade this test. For instance, if both the times and the reports are $(z,z^2)$, one varying number can give $B=I$.

* Splitting each person's trials chronologically and crossing the two halves' slope columns gives 0.121 [0.004, 0.238] and 0.069 [0.040, 0.098]. Serial dependence may persist across halves.
* Deleting one person at a time gives means of 0.103–0.150 and 0.060–0.074. Percentile intervals from 20,000 participant resamples are [0.062, 0.252] and [0.030, 0.101]. None of 1,000 within-condition shuffles of the paired reports reached the observed mean in either sample. This checks trial alignment under exchangeability. Shuffling breaks even a single informative signal.
* Reconstructing the authors' filters leaves 1,871 paired direct estimates and 14,842 timelines in the two main samples. The determinants are 0.210 [0.079, 0.341] and 0.068 [0.023, 0.114]. The interval for 2C now includes zero. Some published exclusion percentages differ from the reconstruction.
* All main reports were present. We retained very long recorded times, including a 66.8 second response in 2C, and reversed marker pairs as signed widths. The scale deposit uses order codes 0 and 1 where its dictionary says 1 and 2. We use `IntroTask` directly. No fitted design was singular.

The [previous study](../order/README.md) proposed asking for just one interval chosen at random after both responses. Here people knew which reports to prepare. The randomized question remains open.

## Reproduce

From the repository root, place [Data.csv](https://osf.io/download/pkbsn/) from [9qmn8](https://osf.io/9qmn8/) and all six `Exp*.RData` files from [kd3r2](https://osf.io/kd3r2/) in `build/reports/` unchanged. [Sources and hashes](sources.json) give direct links. The [reader](data.py) accepts only those file digests and reads the numeric columns of these particular R files. Use Python 3.12 with NumPy and SciPy.

```sh
python3 -m unittest foundations.agency.duration.two_reports.test_data foundations.agency.duration.two_reports.test_analysis
python3 -m foundations.agency.duration.two_reports.analysis build/reports
```

Compare the second output with [the aggregate results](results.json) at absolute tolerance $10^{-8}$. [Initial plan](protocol.md) · [Dependencies](inventory.json) · [Calculation](analysis.py)
