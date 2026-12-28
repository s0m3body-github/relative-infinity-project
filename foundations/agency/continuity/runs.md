# Evidence and reproduction for two physical carriers

[Overview](README.md) · [Two bodies](two-bodies.md) · [Matched replacement](replacement.md) · [Calibration](priors.md) · [Dependency inventory](inventory.json)

## Scope and order of evidence

28 December 2026 UTC. Recollected the [previous six successful reductions and the failed first delivery issue](../surprise/runs.md). Each matched its archived summary. The earlier conditional comparison with waiting is preserved, alongside the [stronger survival control](replacement.md).

Martin Hajduch supplied the note *What does the controller protect?* and a Python checker credited to OpenAI ChatGPT for review. The separate, unmodified replay on D1 passed all supplied assertions. That code explored the survival bound, two-body factorization, sensor, actuator reversal and prior examples. The fee-timing prediction was marked unrun. Our implementation uses the project's original transition and forward kernels. The checks are internal mathematical reproductions. They do not establish priority, independent human review or a biological finding.

| Public record before the corresponding test | Scope |
|---|---|
| [Fee protocol](https://github.com/s0m3body-github/relative-infinity-project/commit/90541947d73380b11febe800eccf63d6a32049c0) | Before the contributed replay and any new computation. Three primary scores, disposal and intermediate charges |
| [Replacement](https://github.com/s0m3body-github/relative-infinity-project/commit/2d1d30d6d15e7f57cbbc8cc666db75eb381a817c) | After submitting the fee test. Noisy local sensor, confidence, matched hardware, compression and prior sensitivity |
| [Finite history](https://github.com/s0m3body-github/relative-infinity-project/commit/a68dc5acc5054dd3f3add867e14d663e6b154f90) | Construct two different priors with identical finite calibration laws |
| [Recording order](https://github.com/s0m3body-github/relative-infinity-project/commit/241c943a9dd4747e6bf221a84619f97bd1dd38fa) | After observing four necessary classes at 33 settings. Test the full interval and compression after receipt |

## Computation

| Study | Working pin | Entries | Checks |
|---|---|---:|---|
| agency-toll | 11684c83 | 82 | [All 64 original starts at four relevances, fee execution, additional sensors, 15 budgets](toll.json) |
| agency-sensor | 0329debb | 24 | [Noisy sensor corners and grid](sensor.json) |
| agency-frontier | fcb31550 | 23 | [20 beliefs, two maintenance levels, hidden and known reversals](frontier.json) |
| agency-inherit | 5a789043 | 35 | [33 correlations, 15 receiver codes, replay](inherit.json) |
| agency-priors | ca771048 | 68 | [49 prior and horizon pairs, 17 finite-law constructions](priors.json) |
| agency-order | f2fa8970 | 10 | [Eight local records, all maximizing action sets and all ties](order.json) |

Brain ran 6 entries, D1 ran 125 and D2 ran 111. These 242 entries include 19 unit tests grouped into six test jobs and the six dependent reviews. All final flag lists were empty. The private contributed replay is separate. The primary numerical targets are exact fractions. Historical inputs were replayed or compared as specified in the rows. No shared dynamics, measurement routing or empirical scores changed.

## Reading the archives

The two-body scan uses energy-major ordering. For example, e63 is the full (8,8) state and b10 lists every ten-unit allocation. In the matched study, i16 means independent wiring. Scores condition on the declared matched return. The births field gives their unconditional contributions. In the order study, line entries group program indices with the same intercept and slope. In the prior study, m6 is the pair of laws constructed for six trials. Hazard signs use exact counts.

Retain the negative outcomes. Free disposal defeats the route reversal. Some information improves survival control without improving a transmitted answer. Matched replay removes the receiver advantage. Causal interpretation depends on the internal history and external wiring. The uniform prior's 96th-match gain disappears under tiny positive hazards. None of these trials identifies a native source of randomness.

## Portable reproduction

From the repository root in an experiment environment, use the standard library. In the shared project run through the scheduler using the study names above. Each test job runs its corresponding module. The first includes all four previous delivery tests.

~~~python
import importlib
import json
from pathlib import Path

root = Path("foundations/agency/continuity")
for name, module in (("toll", "toll_study"), ("sensor", "sensor_study"),
                     ("frontier", "frontier_study"), ("inherit", "inherit_study"),
                     ("priors", "prior_study"), ("order", "order_study")):
    grid = Path("rip_queue/studies") / f"agency-{name}.json"
    parts = json.loads(grid.read_text())["stages"][0]["grid"]["part"]
    lab = importlib.import_module("foundations.agency.continuity." + module)
    expected = json.loads((root / (name + ".json")).read_text())
    rows = {k: lab.evaluate(k) for k in parts}
    audit = lab.review(rows)
    assert not expected["flags"] and not audit["flags"]
    assert json.loads(json.dumps(rows)) == expected["results"]
    assert json.loads(json.dumps(audit)) == expected["audit"]
    print(name, "matched")
~~~

The evidence includes a digest per named input and the complete part results. The older failure and its corrective check are available in the [original evidence](../surprise/issued/carry.json) and [corrected record](../surprise/carry.json).
