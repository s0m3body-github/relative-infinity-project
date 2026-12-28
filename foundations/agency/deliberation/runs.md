# Evidence for monitored learning and later control

[Study](README.md) · [Derivation](math.md) · [Control discovery](control.md) · [Inventory](inventory.json)

## Issued studies

28 December 2026 UTC. The public design records precede their calculations. The first is [14df878f](https://github.com/s0m3body-github/relative-infinity-project/commit/14df878f96aaa8716436111386aa4031b73cb34d), the renewal extension is [3f1f57f8](https://github.com/s0m3body-github/relative-infinity-project/commit/3f1f57f81c4d6659305d07285a75c70e4fc49352) and the actuator extension is [1afb8276](https://github.com/s0m3body-github/relative-infinity-project/commit/1afb827629a59ae602f904f2230ecc5295c79150). Computation used pinned source on Brain, D1 and D2. Each linked JSON includes source digests, input records, trials, an audit and flags. The working pins identify the calculation revisions. The public commits record the selected files.

| Study | Working pin | Entries including review | Evidence |
|---|---|---:|---|
| agency-selfread | 0029f76f | 86 | [Learning and first failed gradient check](selfread.json) |
| agency-veto | bacd3845 | 133 | [Corrected gradient and quantum study](veto.json) |
| agency-facets | 282bbb9c | 59 | [Exact supporting planes and constructive mixtures](facets.json) |
| agency-renew | 4e9512c9 | 70 | [Continuous certificate and program comparison](renew.json) |
| agency-actuator | 79ba0373 | 110 | [Discovery and independent training replay](actuator.json) |

All 458 entries completed. Brain handled 66, D1 handled 242 and D2 handled 150. The initial gradient test and its review returned gaps. All other entries were diagnostic. This is a new isolated study. No shared dynamics, measurement routing or laboratory scores changed.

## What was challenged

* The [initial test](issued/gradient-test.txt) divided a symmetric difference by two, omitting the step size. It reported 0.00000104647 against 0.10464676. The model was unchanged. [The repaired test](test_learner.py) divides by twice the step and checks three step sizes. Independent complex-step differentiation checked 32,768 projected components to within $2.23\times10^{-16}$. A separate implementation re-created all 64 training and held streams using complex derivatives throughout. It matched every aggregate training and held hit count per stream. Final weights agreed to within $2.11\times10^{-15}$. These discrepancies describe only the tested inputs.
* Learning uses 2,048 online examples per stream. Independent exhaustive controls give 24,552 paths over both preferences, three cue types and depths 1 through 10. The observer sees the cues, its internal signals and the subsequent label. The evaluator alone sees the paired perturbations and scores. The earlier threshold audit of [sedation reports](../reports.md) remains separate.
* In 2,520 comparisons of projected quantum probabilities with the affine law, the largest residual was below $4.89\times10^{-15}$. Comparing a proper final marginal to the independent source gave at most $6.74\times10^{-16}$. The 164 violations count parameter combinations, including controls and repeated laws. At one return m=2 gave 0.4140625 and m=3 gave 0.6689453125. At 4,096 returns the first successful width was 15 with 61,440 private proposals per site. The chance a specific proposal flip changes the terminal action fell from 0.125 at the first successful one-round width to about 0.00002693. The large horizons use exact rational comparisons of the recurrence.
* Of 77,520 seven-point sets, 60,568 had full row rank. Twenty-nine supporting planes survived orientation and deduplication. No additional test improved the positive-bias threshold in the stated family. Independent raw probability reconstruction checked 129 rational mixtures, and 20 cubic sign certificates extend the comparison to all biases. Keep the four-setting restriction.
* Exhausting all 16,777,216 triples of local programs on one earlier and two private bits per site gave 1,736 with absolute statistic above one half. None violated the private bound. All 64 fixed later maps were tested, including the 56 triples with an override. The eight perfect triples retain dependence everywhere. Correlated and private masks were checked at 17 horizons through 256.
* The final study exhausted local diagnosis tables on 100 combinations of proposal width, read error and changes of wiring. The review also ran all 18 current tests. Equal answers on two ports can conceal which one actually controls the next action. Both ports were supplied by design.

## Reproduction

Use the five named scheduler studies with their dependent reductions on project nodes. To reproduce the first failure use its working pin or substitute the issued test text for the current learner test in an isolated copy. The initial test and its digest are the only intentional source discrepancy for that batch. The classifier and stream generator are unchanged.

For independent checks outside the project queue use the [locked Python environment](../../../rip_queue/requirements.lock) from the project root. The following runs the five suites.

~~~sh
python3 -m unittest discover -s foundations/agency/deliberation -t .
~~~

The following runs the study evaluations directly in memory. It uses no private queue, archived operating configuration or service. The final two studies use the preceding public evidence files. To independently rebuild those inputs, substitute the new results and audit into copies of the corresponding evidence objects. Compare flags and numeric fields with the listed qualifications. Trial identifiers and digests belong to the issued jobs.

~~~python
import importlib
import json
from pathlib import Path

for short, module in (("selfread", "selfread"), ("veto", "veto_study"),
                      ("facets", "facet_study"), ("renew", "renew_study"),
                      ("actuator", "control_study")):
    path = Path("rip_queue/studies") / f"agency-{short}.json"
    parts = json.loads(path.read_text())["stages"][0]["grid"]["part"]
    lab = importlib.import_module("foundations.agency.deliberation." + module)
    rows = {k: lab.evaluate(k) for k in parts}
    audit = lab.review(rows)
    print(short, audit)
    assert not audit["flags"]
~~~

The current tests should pass. Preserve the issued discrepancy when comparing the first review. These reimplementations share the study authorship and assumptions. External replication, physical realization and biological validation remain open.
