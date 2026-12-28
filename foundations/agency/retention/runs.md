# Evidence for delayed receipt

[Overview](README.md) · [Derivation](math.md) · [Dependencies](inventory.json)

## Order of the investigation

28 December 2026 UTC. Recollected the [previous six studies](../continuity/runs.md) and compared their reductions to the archived summaries. All six matched. These are mathematical checks of a classical model. The forward execution and optimization are separate calculations within the project, sharing the specified preparation and action set.

| Public record | Information available before that stage |
|---|---|
| [Initial protocol](https://github.com/s0m3body-github/relative-infinity-project/commit/17644601d56090eb91071761ce72038ad3801ed9) | Earlier order result. Try borrowing space and returning to a physical trace |
| [Switching](https://github.com/s0m3body-github/relative-infinity-project/commit/6464836b0efd3f9de05536551f650c4c753f0689) | After the first static grid. Challenge the best fixed storage schedule |
| [Continuous test](https://github.com/s0m3body-github/relative-infinity-project/commit/6cbb6cb35062e8cd8b2e0ec0c5099991b1b5c505) | After the 351 short checks. Attempt to prove a four-slot universal tie |
| [Missed settings](https://github.com/s0m3body-github/relative-infinity-project/commit/84824ae1f7c8bbae8e3728c8869aef3238d2e429) | Includes the failed issue. Find the worst static cutoff on the continuous interval |
| [Fifth contact](https://github.com/s0m3body-github/relative-infinity-project/commit/a079521a7b6c94fb3c897eb3710f832505b332fd) | Four contacts and six onward settled. Resolve five by two methods |

## Scheduler evidence

| Study | Working pin | Entries | Checks |
|---|---|---:|---|
| agency-loan | e6c5c0e4 | 41 | [39 calibrations, eight rates, earlier archive and order controls](loan.json) |
| agency-reread | b3eaf5af | 65 | [Seven calibrations with seven waits and two persistence controls, seven designs and a frozen policy](reread.json) |
| agency-wear | 20706d94 | 41 | [Full static noise envelopes and first tie for the 39 calibrations](wear.json) |
| agency-interleave | fde538ed | 119 | [Two through four contacts, flip rates 1/8, 1/16 and 1/32](interleave.json) |
| agency-limit, first issue | 993d826f | 42 | [Failed cutoff and redundant subdivision](issued/limit.json) |
| agency-limit, corrected | 5b71cb83 | 42 | [Full calibration interval, 166 prior endpoint checks including shared boundaries, every four-contact corner](limit.json) |
| agency-latchbound | 3f6127cb | 40 | [21 corners and 455,625 schedules at each outstanding corner](latchbound.json) |

The six final reductions cover 348 scheduler entries. Brain ran 17, D1 ran 171 and D2 ran 160. These include six dependent reviews and six test jobs with 20 unit tests in total. The six final reviews have empty flag lists. The first limit issue is retained separately. An additional 40-entry private execution used an existing courier recipe name accidentally. Restored all three courier definitions byte for byte before publishing, then reran under the distinct name above. Both executions gave identical part results, audits and flags. No shared dynamics, measurement routing or empirical scores changed.

### What failed

The [earlier solver](issued/limit_study.txt) correctly found that the matched cutoff was too low at two interior points. Both the proposed static bound and the four-contact shortcut failed there. The lower rows c32 and c39 and the reduction preserve that result. A [separate test](issued/test_limit.txt) detected a redundant split at 2/9 in a synthetic envelope with a real switch at 2/7. The corrected solver merges adjacent identical lines. It checks every old endpoint value and explicitly tests both missed corners. The old scientific forecast remains false.

### Reading the results

The evidence stores exact probabilities as fraction strings. In the static study each piece gives left and right endpoints, intercept, slope, code, pair maps and final [program indices](../lifetime/mark.py). In the continuous study, the segments are affine in z. Its last eight rows carry the reserved envelope, the cutoff and damage curves at each corner and a separate four-contact comparison. In the fifth study, b0 through b7 check bounds on eighths of the full interval. The thirty d rows use one last matching per prefix representative at each of the two missed corners. Grouping by prefix up to row permutation requires trying all last matchings on each representative. The combined count includes the multiplicities of equivalent histories.

## Portable reproduction

Use the shared scheduler for project runs. For independent reproduction in a separate experiment environment, this standard-library script runs from the repository root. Each summary also lists the source digests at issue.

~~~python
import importlib
import json
from pathlib import Path

root = Path("foundations/agency/retention")
for name, module in (("loan", "loan_study"), ("reread", "return_study"),
                     ("wear", "wear_study"), ("interleave", "switch_study"),
                     ("limit", "limit_study"), ("latchbound", "fifth_study")):
    grid = Path("rip_queue/studies") / f"agency-{name}.json"
    parts = json.loads(grid.read_text())["stages"][0]["grid"]["part"]
    lab = importlib.import_module("foundations.agency.retention." + module)
    expected = json.loads((root / (name + ".json")).read_text())
    rows = {k: lab.evaluate(k) for k in parts}
    audit = lab.review(rows)
    assert not expected["flags"] and not audit["flags"]
    assert json.loads(json.dumps(rows)) == expected["results"]
    assert json.loads(json.dumps(audit)) == expected["audit"]
    print(name, "matched")
~~~

To replay the first failure in a disposable copy, replace limit_study.py and test_limit.py with the matching text under issued/. Run the limit module's tests and evaluate c32 and c39. Compare the failed equality at 15/12614 and its reflection to the original archive. Traceback paths depend on the execution environment.
