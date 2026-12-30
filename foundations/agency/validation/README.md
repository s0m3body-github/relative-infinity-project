# What could the human recordings have detected?

[Interpretation](../aspect/individual.md) · [Movie comparison](../duration/movie.md) · [Propofol](../through/observations.md) · [N2 sleep](../through/pulses/observations.md) · [Exact calculation](sensitivity.py) · [Results](evidencecheck.json)

**None of these archives identifies whether a quantum alternative was genuinely open.** They can test a specified relationship between physical readings and later reports. None is a new, independently concealed sample. The distinction matters even with an arbitrarily large population.

## What follows from the interpretation?

Consider two mechanisms with the same probability law for the full accessible record $R$, including outcomes of any allowed adaptive interventions. For any test with probability of rejection $\phi(R)$, its rejection probability is $\int\phi\,dP_R$ under either mechanism. Thus **power equals size** for distinguishing that pair. The conclusion persists with repeated observations when the *joint* record laws agree. Mere agreement of individual frequencies would be insufficient.

There are two different reasons this can happen here. [Attributing experience](../aspect/README.md) to an existing physical history changes no readings in these equations. Separately, the [sealed-tape theorem](../uncertainty/sealed.md) covers every allowed policy at the specified ports. An observer with access to a previously hidden register would pose a different problem. First-person experience is a premise in Hajduch’s interpretation. A statistic computed from a report is not a measurement of that premise.

**How different would the records have to be?** Suppose an additional claim assigns opposite binary labels to two mechanisms. Let $d$ be the total variation distance of their *complete* accessible record laws $P_0,P_1$ under the same protocol. If a report rule returns one with probability $f(R)$, its two error rates satisfy

$$
e_0+e_1=1-(\mathbb E_1 f-\mathbb E_0 f)\ge 1-d.
$$

Equality holds for the event where the record is more likely under mechanism one. Claiming 90% accuracy in each mechanism requires $d\ge0.8$. For identical records at least one error is at least 50%. More generally, if numerical assignments differ by $h$, integrate the triangle inequality over the common mass $1-d$. The larger mean absolute error is at least $h(1-d)/2$. For the [trial weight](../aspect/README.md#identical-behavior-different-assignments) this recovers $3/16$ when $d=0$.

These are requirements on any proposed report rule. The [interpretation](../aspect/individual.md#what-if-two-systems-give-the-same-report) does not predict that an open system necessarily has an experience. A test would need a further prediction and a reason to trust its independent readout on both preparations.

## What does the EEG statistic measure?

Fix a direction. Let $Y$ be the next sign of a bipolar voltage change, $H$ its preceding two signs, and $X$ the most recent other-channel sign. For fixed trained predictors $f(Y|H)$ and $g(Y|H,X)$ let $P$ describe the test samples. Adding and subtracting the logs of the corresponding true conditional probabilities gives, in bits,

$$
\mathbb E_P \log_2 \frac{g(Y|H,X)}{f(Y|H)}
= I_P(Y;X\mid H)
+\mathbb E_H D_{\rm KL}(P_{Y|H}\Vert f)
-\mathbb E_{H,X}D_{\rm KL}(P_{Y|H,X}\Vert g).
$$

This identity applies separately to the shifted comparison using its own predictor and inputs. Only the baseline discrepancy cancels automatically when the scored rows and baseline are identical. The score subtracts the shifted gain and takes the smaller of the two empirical directions. Taking a minimum after sampling introduces another estimation effect. Even ideal predictors would be comparing alignment-dependent information.

The [common input control](../through/observations.md#what-the-score-tests) scores **+0.13605 bits per sign** with deterministic delay lines and no reciprocal coupling. This counterexample rules out deriving a quantity of quantum openness from this score alone. A physical bridge would require identifying a source, its transmission to a specified internal decision and a consequential return, with controls for common input, bypass and replay. Even a causal effect leaves the nature of the source open if the same interventions admit a stored-input model.

## Sensitivity of the paired comparisons

For each contrast let $\theta$ be the probability that a randomly sampled person's difference is positive conditional on being untied. Suppose the $n$ untied signs are independent with a common probability. For the unadjusted two-sided 5% exact sign test choose the least $k>n/2$ with $2P_{1/2}(X\ge k)\le0.05$, for $X\sim\mathrm{Binomial}(n,\theta)$. Reject at $X\ge k$ or $X\le n-k$. If no such $k$ exists the test cannot reject.

The fourth column gives the first probability on a 0.0001 grid with **at least 80% power**. This is a minimum detectable directional consistency under those assumptions. It says nothing about a minimum voltage, a change in felt experience or the chance an individual account is true. Reflect probabilities around one half for the opposite direction.

| Comparison | Untied people | Critical count in either direction | Directional probability for 80% | Power at 65% |
|---|---:|---:|---:|---:|
| Propofol, tentative experience links | 1 or 2 | Impossible | Impossible | 0% |
| Propofol, eyes closed versus pre-awakening and other state contrasts | 20 | 15 | 79.88% | 24.57% |
| N2, comparisons involving experience without recall, paired subsets | 25 | 18 | 76.97% | 30.63% |
| N2, run number after two ties | 35 | 24 | 73.37% | 40.20% |
| N2, adjusted comparisons after one tie | 36 | 25 | 74.13% | 35.63% |
| N2, primary and posterior scalp score | 37 | 25 | 72.35% | 44.53% |
| N2, alternative exclusions | 38 | 26 | 73.10% | 39.92% |
| Original N2 count, independence doubtful | 39 | 27 | 73.82% | 35.54% |

For $\theta\ge 1/2$ the power is nondecreasing. Differentiate the two binomial tails. The derivative is $n$ times the difference of the $n-1$ trial masses at $k-1$ and $n-k$. These indices are reflections, with the larger index at least as likely. This justifies bisection. The [calculation](sensitivity.py) compares exact rational masses to $4/5$ on both sides of each grid boundary. The threshold lies above the previous grid value and at or below the printed one. Sample-size thresholds can jump when the critical count changes.

* In [N2](../through/pulses/observations.md), recall versus no reported experience gave 17 higher against 20 lower. The posterior control reached 24 against 13, two-sided $p=0.099$. It approximates a [published result](https://doi.org/10.1038/nn.4545) with scalp channels in a related population. It does not reproduce the source reconstruction. The observed $p$ alone cannot tell us the power. The overlap exclusions followed the original fit. Run order and reversing the recordings remain adverse controls.
* In [propofol recordings](../through/observations.md), a *state* contrast gave 14 higher out of 20. Tentative within-sedation *report* linkage provided one or two people with both categories. Repeated awakenings cannot substitute for independent people. Preserve the missing-label sensitivity, including the possible reversal. See also the [original study](https://www.nature.com/articles/s41598-025-12695-z).
* The [movie study](../duration/movie.md) tests error on numerical reports, with overlapping training sets. Its deletion interval and synthetic check address different questions. Neither this sign calculation nor the 40 fitted slopes give its minimum detectable error gain. The [temporal check](../through/feedback/sleep.md) tests a repeat model without a paired report endpoint. It also lies outside this table.

These are design calculations made after analysis. They do not correct for choosing among many endpoints or for misclassified reports, dependencies or selection. Individual nominal thresholds are optimistic if multiple positive comparisons would qualify as success.

## What a fresh test requires

**No sample is reserved.** A timestamp before a run establishes sequence. It cannot certify blindness. For a future replication require a custodian independent of model development to identify untouched people and their acquisition provenance, check for overlap and commit the eligibility rules and file manifest before access. If that cannot be established, classify the work as exploratory. Do not select a holdout from any archive whose responses have already informed the rule.

For an N2 replication with independent people, one fixed endpoint and the same two-sided test, a directional probability of 65% first reaches 80% power at 90 untied people. It dips again. From 97 through 160 the exact power remains above 80% on the checked grid. For example, 97 gives 83.38%. These are **untied people with both report categories**, not recordings or enrolments. This is a planning example. A protocol must fix enrolment, treatment of ties and missingness, one primary contrast, exclusions, stopping rule and handling of shortfall before scoring. Preserve adverse controls and all exclusions.

For the movie follow-up, calibration and evaluation require separate people. Select opposing clip predictions from calibration signals alone. Publish the exact clip keys, expected order, tie handling and error criterion before releasing any evaluation answers. A new endpoint needs its own power design. Neither experiment tests the origin of randomness without a separate physical measurement law.

## Reproduction

The original movie fit, archive joins, N2 contrasts and propofol reductions were replayed on the same public archives. Their agreement checks the implementation on those inputs. The [review calculation](check_study.py) compares both public movie aggregates and their input digests. Its [four checks](test_sensitivity.py) include brute-force sign enumeration, the null size at all 160 counts and rejection of missing or changed evidence.

The scheduler study is `agency-evidencecheck`. To verify the design without the source recordings in a reproduction environment, run from the project root with NumPy and SciPy installed.

~~~python
import json
from foundations.agency.validation import check_study as check
rows = {part: check.evaluate(part) for part in check.PARTS}
audit = check.review(rows)
saved = json.loads((check.HERE / "evidencecheck.json").read_text())
assert not saved["flags"] and not audit["flags"]
assert audit == saved["audit"]
~~~
