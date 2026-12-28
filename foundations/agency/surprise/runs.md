# Evidence and reproduction for delivery and learning

[Study](README.md) · [Task mathematics](math.md) · [Delivery](delivery.md) · [Calibration](learning.md) · [Dependency inventory](inventory.json)

## Scope and order

28 December 2026 UTC. The [preceding single-lifetime checkpoint](https://github.com/s0m3body-github/relative-infinity-project/commit/e5f36b28617bc2a5456965a553121b15e39b8b1f) has seven successful reductions. All seven were collected again and matched their records. Martin Hajduch provided *When is self-investigation worth the risk?* and its Python checker, credited to OpenAI ChatGPT for review. The hidden-origin construction, deadline bound and surprise-task thresholds were explored in that contribution. The original/successor switch was an untested prediction. A separate replay of the supplied checker on D2 completed all checks. The present code implements the tests independently of that checker, reusing the project's two earlier reserve kernels. These are internal mathematical checks. Independent specialist review, physical validation and priority remain open.

| Design committed before its corresponding tests | Scope |
|---|---|
| [First protocol](https://github.com/s0m3body-github/relative-infinity-project/commit/60639e57226e05f2454fe81b4f63ef35fe294542) | Causal masks, timing, task scores, first delivery and movement routing |
| [Acquisition](https://github.com/s0m3body-github/relative-infinity-project/commit/f5236f118d03284fb975889eba4eb082c01186d1) | Optional first payment and two kinds of calibration |
| [Compression](https://github.com/s0m3body-github/relative-infinity-project/commit/b5f6a1d4830a31c7ec7a43ad67adabc99717b3cd) | After the uniform scan, challenge first-record simplification under unequal timing and explicit prices |
| [Continuity](https://github.com/s0m3body-github/relative-infinity-project/commit/61ae68a35785070cfb84b839d3ea99149b8dc511) | After calibration, require a further physical return with the answer locked |
| [Orientation](https://github.com/s0m3body-github/relative-infinity-project/commit/e0b250bb705a7f2cdfdf58c74cef7f7b1ecbd900) | After the failed equal-wiring check, try a zero command and relabel using the existing report |

## Scheduler evidence

The pins below identify working sources at submission. The portable archives include digests of the input files, results for each part, dependence on earlier inputs and the final reduction. Use the actual issued sources when checking the original failure.

| Study | Working pin | Entries | Results |
|---|---|---:|---|
| agency-relay | 8f7c9527 | 80 | [36 mask settings and 42 transfer settings](relay.json) |
| agency-demand | 193d8632 | 50 | [Six gate rates, eight horizons, all relevance values](demand.json) |
| agency-entry | 50ca2087 | 38 | [23,544 deadline inequalities and 4,480 delivery comparisons](entry.json) |
| agency-shapes | a862fbf8 | 35 | [160 unequal and uniform timing tests plus a two-round second method](shapes.json) |
| agency-learning | 1e23a1b7 | 22 | [180 budgets and frozen transfers](learning.json) |
| agency-carry, first issue | a30a7540 | 66 | [Failure on the focused start](issued/carry.json) |
| agency-carry, corrected | 25320f77 | 66 | [64 starts and four relevances, balance and population checks](carry.json) |

Six accepted studies include 291 entries on Brain (14), D1 (127) and D2 (150), counting trial jobs, tests and dependent reviews. All final flag lists are empty. The calibration suite runs the first 16 tests. The corrected delivery suite adds four. The separate contributed replay and the 66 entries of the first delivery run are additional. Shared laws, measurement routing and empirical scores are unchanged.

## Failed polarity check

The [issued test](issued/test_carry.txt) expected a mean of 307/512 for each wiring in the [first controller](issued/carry.txt). Its [review](issued/carry_study.txt) compared each conditional score against a population optimum. The test job, a39 and reduction flagged this. The mathematical optimizer and the released first command remain unchanged. The corrective study compares all 256 sets of optimizer results against the original archive. It retains the old first-wiring execution, reconstructs the second, weights the miss subgroup by its own occurrence probabilities, and tests a distinct balanced policy against the original population means. The first run's per-wiring forecast remains false. See the [causal explanation](delivery.md).

## Portable replay

From the repository root use standard-library Python. The following commands describe the checks to run in an experiment environment. Within the shared project use the scheduler recipes in the table. The learning study reads the verified two-round lines from demand.json and the corrected delivery study reads the original reduction.

~~~sh
python3 -S -m unittest discover -s foundations/agency/surprise -t .
~~~

~~~python
import importlib
import json
from pathlib import Path

root = Path("foundations/agency/surprise")
for short, module in (("relay", "route_study"), ("demand", "call_study"),
                      ("entry", "entry_study"), ("shapes", "shape_study"),
                      ("learning", "learn_study"), ("carry", "carry_study")):
    grid = Path("rip_queue/studies") / f"agency-{short}.json"
    parts = json.loads(grid.read_text())["stages"][0]["grid"]["part"]
    lab = importlib.import_module("foundations.agency.surprise." + module)
    archive = json.loads((root / (short + ".json")).read_text())
    rows = {k: lab.evaluate(k) for k in parts}
    audit = lab.review(rows)
    assert not archive["flags"] and not audit["flags"]
    assert json.loads(json.dumps(rows)) == archive["results"]
    assert json.loads(json.dumps(audit)) == archive["audit"]
    print(short, "matched")
~~~

To reproduce the first failure in a disposable copy, replace carry.py, carry_study.py and test_carry.py with the matching text under issued/. Run the delivery tests and evaluate a39 in carry_study. Expect 1263/2048 on the first polarity against the incorrectly assigned 307/512. The stored review keeps the failed test traceback. Counts in the scan are model comparisons with shared inputs, never independent experimental replications.
