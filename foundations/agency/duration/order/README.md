# Can people time just the second of two decisions?

[Plan before scoring](protocol.md) · [Forecast record](forecast.md) · [Scores](results.json) · [Follow-up design](comparison.md)

**A clock that used the second response time made smaller errors on average. The difference was too uncertain to meet the two criteria we set before looking at the reports.** A fixed cost per extra item transferred poorly from a different task.

## The same two jobs in opposite orders

[Daniel Bratzke and Donna Bryce (2022)](https://doi.org/10.3758/s13414-022-02510-6) showed 20 people a list of two or six consonants. On a digit trial the participant judged parity. On a letter trial the participant decided whether the letter was in the list. Each person made two such decisions in succession, then reported how long **only the second response** had taken on a scale from 0 to 2 seconds.

We compared the two orders that require one of each decision. Both include a task switch and two key presses. Only one puts the memory query inside the interval to be reported. The material held and the amount of time needed to prepare a response can also depend on order.

| Order | Change in second response time for six vs two letters | Change in reported duration |
|---|---:|---:|
| Digit then memory | +155.83 ms | +68.60 ms |
| Memory then digit | +54.30 ms | +37.04 ms |

Subtract the second row's report change from the first. The resulting difference is **+31.56 ms**, with a 95% paired-person interval of **−22.91 to +86.03 ms**. All 5,120 trials enter the primary analysis. Each participant contributes one contrast.

## What was predicted?

The paper already described the association of response times with reports. This is a retrospective reanalysis of an open dataset. The [plan](https://github.com/s0m3body-github/relative-infinity-project/commit/cb29be5e1296e63110a20219b1a99f0f750e17ef) and [forecast digest](https://github.com/s0m3body-github/relative-infinity-project/commit/442a4116025a33d8cfa0162084d8e15f9c45fe28) were public before scoring the 2,560 reports from trials with a switch. We fitted one slope per person for each response-time model on the other 2,560 trials, in which the same task occurred twice. Each model needs actual response times for the test trials. Only the reports were withheld.

| Predictor | Mean predicted contrast | Mean absolute error across people |
|---|---:|---:|
| Same memory demand in both orders | 0.00 ms | 79.85 ms |
| Transferred price per item | +149.96 ms | 140.82 ms |
| Second response time | +47.23 ms | 52.96 ms |
| Both response times added | −4.87 ms | 81.92 ms |
| First response time | −14.37 ms | 91.29 ms |

The second-response model improved mean absolute error by 26.89 ms against zero and 28.96 ms against the sum. The two planned 97.5% paired intervals were −22.55 to +76.34 and −8.70 to +66.63 ms. Both include zero. It beat the zero prediction for only nine people. Deleting any one participant preserves both average advantages. Trimming individual trials can reverse both.

The fixed price takes four times the difference between two reported slopes in [Fortin et al. (2007), Experiment 2](https://openaccess.city.ac.uk/id/eprint/2521/). There participants produced an interval and judged a letter's position. Applying the same rate to estimating the duration of a membership decision was an extra hypothesis. This result gives a reason to drop that transfer.

## What can alter the conclusion?

* Holding order and both required answers fixed, we matched six-letter with two-letter trials within 10 ms of second response time. All 20 people contributed to 322 pairs. The report contrast was −24.59 ms, interval −83.73 to +34.55 ms. Conditioning on response time can select different trials. The 5 and 20 ms controls also include zero.
* The article and its figure disagree about the hand used for digit parity. Grouping by equal versus different required answer codes gives +44.96 and +18.17 ms. Reversing the digit convention swaps the labels. The balanced contrast survives either mapping.
* Removing trials with any error leaves 4,274. Our initial three-standard-deviation rule retains 4,115. With the forecasts held fixed, the second-response model's error rises to 90.97 ms against 85.57 ms for zero. We reproduced the error-rate tests. The article reports a 40 ms list effect on reports and a 45 ms switching effect. Our initial reconstruction gives 37.78 and 45.53 ms. Keep that discrepancy when interpreting the [follow-up](comparison.md).

This measures how people report a response interval. It does not isolate a conscious transition or establish how the participants generated their reports.

## Reproduce the comparison

Use Python 3.12 with NumPy and SciPy from the repository root. Download [Data.csv](https://osf.io/download/apcwj/) from the [authors' deposit](https://osf.io/ygk96/) into `build/Data.csv` without modifying it. The [reader](readout.py) verifies the original bytes. The [scorer](score.py) rebuilds the predictions, verifies the digest, then scores the switch reports. It prints only aggregate statistics. Compare with [results.json](results.json) allowing numerical differences below $10^{-8}$.

```sh
python3 -m unittest foundations.agency.duration.order.test_readout foundations.agency.duration.order.test_score
python3 -m foundations.agency.duration.order.score build/Data.csv
```
