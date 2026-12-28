# Tests of a continuing receiver

[Findings](README.md) · [Derivation](math.md) · [Dependency inventory](inventory.json)

## Scope and order

28 December 2026 UTC. The [five preceding final summaries](../retrieval/runs.md) matched on recollection. That verifies archived outputs. This study also evaluates the original physical actuator and port again. All tests are theoretical and computational. No shared dynamics, measurement routing or empirical scores changed. Priority and laboratory validation remain open.

| Public record | What preceded the calculations |
|---|---|
| [Repeated rack](https://github.com/s0m3body-github/relative-infinity-project/commit/26a1ea1a0f44604f3bb08f8d8381711b0f96006c) | [Forced, optional and drifting arms](protocol.md) |
| [Biased start](https://github.com/s0m3body-github/relative-infinity-project/commit/2186f812568e0c1d57e58c8fc8878111a700e244) | [Immediate cost and future evidence](edge-plan.md), before optional optimization |
| [Fair challenge](https://github.com/s0m3body-github/relative-infinity-project/commit/4fd6c7910e261dfc7bf60d07d7621713913df5b6) | [Threshold search, local execution and static formula](fair-plan.md), after the first three studies |
| [Calendar challenge](https://github.com/s0m3body-github/relative-infinity-project/commit/afd07cc437cfb3de876c34ea812915a9b960905b) | [Joint records](access-plan.md), after finding the a15 and c15 exceptions |

The three-state rule for the 18-round moving case and the single-date reoptimizations followed inspection of the first v18 trial. The named drift points were chosen specifically to give a difference. They are unsuitable for estimating its prevalence. The analytic static formula was checked after deriving it from the previous sweep.

## Scheduled evidence

| Study | Working pin | Entries | Checks |
|---|---|---:|---|
| agency-portlesson | 0c903dda | 66 | [64 combinations](portlesson.json) of drift and write error, matched replay, full, one-bit, erased and passive controls |
| agency-portfuel | a1a20ad5 | 110 | [108 combinations](portfuel.json), 1,800 horizon comparisons. Exact envelopes and direct recursion at short horizons |
| agency-portcut | 04218228 | 73 | [71 drift settings](portcut.json), continuous prior cuts, tape, swapped calibration and write error |
| agency-portlife | 384056c3 | 36 | [Static checks](portlife.json) through 64 stations, 18 threshold brackets of width $2^{-56}$ |
| agency-portmind, first issue | 0de3b7ac | 47 | 46 trial and test entries completed. [Reduction error](issued/reduction.txt) |
| agency-portmind, corrected | 392b7b5a | 47 | [45 circuits](portmind.json), 9 static controls and 36 drifting cases, replays, fixed three-state alternative and each date retained alone or excluded |
| agency-portvalue | 177ee89f | 38 | [36 classifications](portvalue.json), 168 endpoint solves and independent line crossings at 80 extremal permission sets |

The six final reductions cover **370 entries**, including six reductions and six test entries with 20 tests. Brain completed 21, D1 completed 146 and D2 completed 203. No final flags. Count the failed issue separately. A transient submission retry used the same pinned request and produced one corrected study.

The first [issued module](issued/machine_study.txt) compared the rounded display string for a calibration change to an integer. The [original v18 trial](issued/v18.json) survives. The corrected reduction compares the exact rational difference and adds a serialization regression and new physical controls. No value from the failed reduction is counted.

## Reading the files

* In portfuel, f8 is the static 72-fuel setting. The score columns are full, erased, fixed, passive and informed. A fixed strategy chooses how many consecutive flagged trips to make in one convention before coasting. A strategy using only current port records under a fresh fair sign belief always waits. The informed benchmark receives the current relative sign before each round.
* portcut c0 is the biased two-round example. The replay holds the actuation fixed before replacing its memory input. A known inversion is correctable when designing the decoder.
* portlife eH and jH store rational failing and passing sides of the drift thresholds. In portmind, sH is static, vH is a simple dyadic strictly between the certified cuts, and aH, bH and cH subdivide that interior at one quarter, half and three quarters. At H=18 the separation extends at least from 0.024166085302411 to 0.024166317529673. Increasing drift by 0.0001 made the frozen controller lose against waiting at every drifting test point.
* Each circuit starts in cell zero. At each date a row gives the chosen rule and the next cells for closed, live miss and live hit. Rule −1 skips using the first destination. Rules 0 and 1 choose the corresponding steering sense on open. The replay interval uses outward error accounting. The displayed per-date damage is rounded for reading. The classification of a strict loss uses the interval. Probe entries report the [alternative simple controller](gate.py), a single independent inversion of its retained signal on date H−3, and its score with a 1% inversion rate. Default live probabilities and optimal comparisons are exact.
* portvalue records minimal winning sets and maximal losing sets. [Proof](math.md#which-dates-can-matter) gives the classification without enumerating each mask. The calendar refers only to the right to retain J. The number of controller cells, clock positions and other retained records are separate resources.

## Reproduction

The following combined replay is for a scheduled job or an independent checkout at this revision. It uses standard Python from the project root. Compare outputs and audits independently of scheduler receipt IDs. For the historical failing issue, substitute the issued module in a disposable copy. The old summary comparison raises the recorded type error.

~~~python
import importlib
import json
from pathlib import Path

root = Path("foundations/agency/reliance")
for name, module in (("portlesson", "mark_study"), ("portfuel", "fuel_study"),
                     ("portcut", "edge_study"), ("portlife", "fair_study"),
                     ("portmind", "machine_study"), ("portvalue", "calendar_study")):
    lab = importlib.import_module("foundations.agency.reliance." + module)
    expected = json.loads((root / (name + ".json")).read_text())
    rows = {k: lab.evaluate(k) for k in ["tests", *lab.PARTS]}
    audit = lab.review(rows)
    assert not expected["flags"] and not audit["flags"]
    assert json.loads(json.dumps(rows)) == expected["results"]
    assert json.loads(json.dumps(audit)) == expected["audit"]
    print(name, "matched")
~~~
