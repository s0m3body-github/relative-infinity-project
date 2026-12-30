# Does knowing how confident you were help predict your next answer?

A forecast of people's judgments of control improved when it used their previous confidence in a particular way. **Putting the same number in place of every rating improved the comparison even more.** A second experiment gave no clear gain from the original predictor. A check with the fitted model held fixed found no reliable benefit from seeing the latest rating in either experiment.

[Agency](../../README.md) · [First prediction](plan.md) · [Fit specification](spec.md) · [Constant control](disruption.md) · [Locked predictor](lock.md) · [Reproduction](#reproduction)

## What people did

In [Takada, Wen, Kasahara and Froese (2026)](https://link.springer.com/article/10.1007/s00221-026-07306-w), participants moved a dot with a mouse. The display mixed their movement direction with a recording from someone else. A change could occur halfway through the five seconds. People said whether it happened, then gave their confidence from 1 to 4. The possible direction was announced by block. Experiment 1 used 60% and 90% control. Experiment 2 adjusted the gap after an initial ten trials. The authors found higher sensitivity to losing control. Their metacognitive efficiency analysis asks a different question from the one here.

We read the published results and inspected both headers before fixing this [exploratory comparison](plan.md). We then inspected the coding and trial boundaries. Each of the two [archived main trial files](https://osf.io/u5qv7/) has both complete blocks under 110 identifiers. No demographic data enter. Counts below include everyone, including near-chance performers. Hit and false alarm are the fractions reporting a change in changed and unchanged trials respectively.

| Experiment | Direction | Trials | Changes | Hit | False alarm | Accuracy |
|---|---|---:|---:|---:|---:|---:|
| Fixed | Decrease | 6,600 | 3,296 | .859 | .181 | .839 |
| Fixed | Increase | 6,600 | 3,294 | .583 | .474 | .554 |
| Staircase | Decrease | 12,100 | 6,051 | .699 | .195 | .752 |
| Staircase | Increase | 12,100 | 6,047 | .627 | .440 | .594 |

## The forecast

Fit each person separately on the first half of each block and predict yes or no on every later trial. Coefficients stay fixed. Previous answers and confidence can update the inputs. The external analyst knows the current true stimulus. The prediction tests how well a model describes the answers conditional on that stimulus. The participant need never know the assignment history.

The baseline logistic model uses an intercept, block direction, position, previous response, previous change, and the imbalance expected among the remaining trials from the prescribed schedule. The staircase adds a first-ten flag and the current difficulty. Include a second copy of each regressor multiplied by the current change sign (+1 for change). The main comparison adds previous confidence, scaled as (rating − 2.5)/1.5, first with a common slope and then with a slope that can differ by stimulus. Minimize summed natural log loss with a squared coefficient penalty of 4/2, including intercepts. See [the exact design](judgment.py).

The planned gain is the common model's loss minus the more flexible model's loss. Positive values favour allowing previous confidence to predict discrimination as well as willingness to answer yes. Intervals are paired percentile ranges over 10,000 resampled groups of people within each experiment. They assume independent people and are unadjusted for the exploratory comparisons. All numbers are bits per later judgment.

| Comparison | Fixed control gap, gain [95% interval] | Staircase, gain [95% interval] |
|---|---:|---:|
| **Original interaction gain** | **+.00471 [.00103, .00829]** | **−.00177 [−.00483, .00101]** |
| Flexible model against baseline without confidence | +.00259 [−.00128, .00638] | −.00488 [−.01013, −.00056] |
| Constant rating of 4 throughout, interaction gain | +.00927 [.00656, .01220] | +.00149 [.00045, .00257] |
| Rating centered on the training mean for that direction, interaction gain | −.00031 [−.00207, .00138] | −.00173 [−.00435, .00060] |
| Keep fitted flexible model, compare real rating to training mean at evaluation only | −.00284 [−.00641, .00046] | −.00450 [−.00883, −.00077] |

In the first experiment, 69 people gained on the primary comparison. The mean gain in the decrease block was .00951 and in the increase block −.00008. In the second, 51 gained overall. In 8 of 16 shuffles in the first experiment and 12 of 16 in the second, disrupting the timing of confidence did at least as well. These controls preserve half, person, direction, stimulus and answer. They are diagnostics without an exchangeability claim. [Original results](judgment.json)

## How a constant can help

Set every confidence to 4. The scaled value is one. The new interaction column is then exactly the existing stimulus sign. A total coefficient of size w can be shared equally between the two identical columns. Its penalty drops from w² to w²/2 in units of the original multiplier. Predictions can improve even when the new column carries no information. We checked the equality against rescaling that single regressor by the square root of two. With penalty 1 the original first gain is −.00284. With 16 it is +.01669. [Replacement controls](disrupt.json) · [Implementation](disrupt.py)

This explains one way to produce an apparent gain. It does not allocate every part of the observed gain to that cause. We therefore also changed only the input to the already fitted model. The real rating failed to beat the fixed training mean reliably in the first experiment and did worse in the second. Replacing it by the rating two trials back instead gave intervals spanning zero in both. [Frozen weights](lock.json) · [Implementation](lock.py)

## Discrepancies retained

* Six first-experiment blocks depart from the advertised 30 changes. In experiment 2, eleven post-warmup quartets depart from two changes, plus one initial ten-trial segment departs from five. We used the stated schedule for the baseline feature. Removing people with those deviations, clipping that regressor or dropping the previous assignment and balance features leaves the primary directions unchanged.
* The first file yields seven people using one rating in at least one block. The paper reports eight. Our screen excluding single-level use or accuracy strictly below half in both blocks gives 100 people. Including equality in the latter exclusion gives 99 and reproduces the reported accuracy means to one decimal percent (85.5% and 56.8%). This agreement does not identify the original excluded individuals. The second screen also removes anyone reaching 2.5% control and retains 83. The [first reduction](judgment.json) retains all three mismatch flags.
* The later controls followed inspection. These two archives supplied no new blind sample. A forecast about judgments of control cannot establish that the person used their previous answer to change the next physical connection. The [separate circuit study](../../through/revision/README.md) has such an intervention but no human observations. Neither study measures whether an experience occurred.

## Reproduction

From the repository root with Python 3.12 and NumPy, obtain the authors' two public CSVs. The [reader](judgment.py) checks their SHA-256 digests before use. Keep the files local. The aggregate tables omit individual trial records.

~~~sh
mkdir -p build/agency-revision
curl -fL https://osf.io/download/szxmt/ -o build/agency-revision/first.csv
curl -fL https://osf.io/download/kg5z6/ -o build/agency-revision/second.csv
python3 -m unittest foundations.agency.aspect.control.test_judgment foundations.agency.aspect.control.test_disrupt foundations.agency.aspect.control.test_lock
python3 -m foundations.agency.through.revision.replay --people
~~~

The last command also runs the comparisons on the controller. It requires the original gaps to be present. The data and original experiment belong to the cited authors. This secondary analysis and its conclusions are our own.
