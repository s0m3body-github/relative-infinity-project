# Reproducing the laboratory, receiver and recoil tests

[Study](README.md) · [Assumptions](inventory.json) · [Earlier hidden choices](../witness/runs.md) · [Earlier carrier comparisons](../../../../quantum/energy_exchange/assembly/memory/transfer/repair/bath/runs.md) · [Scheduled studies](../../../../rip_queue/studies/)

## Provenance

Martin Hajduch supplied a three-page technical contribution marked OpenAI ChatGPT and a separate NumPy calculation after the source and carrier results. It supplied the local 75% and 87.5% bounds, the one-flight crossing, the fourth-flight scores and the two-setting witness. These were known targets when project work began. The project reimplemented the comparisons on its own circuits. Neither implementation is independent human peer review. The private checker ran unchanged in an isolated Python process and reported all checks passed. Its output never enters the project scorer. Source files remain private. SHA-256 identifiers are provided for attribution and comparison.

| Input | SHA-256 |
|---|---|
| RI_quantum_note.pdf | `f10b81a65aadf5783ac22badc4787b5d5a6714e1c3f4e44857eaddded6b56dce` |
| RI_quantum_checks.py | `b91c8b17cee2befb6be091b25e90d4d5b8d927abff5e49f12b85c438c068f54e` |

The previous agency-extra and bath-drift summaries matched their archives. Each dated plan below preceded its own project trials and could use all previous results. Working pins refer to the research checkout. The receipts identify public main commits on 27 December 2026 UTC. This page and its linked files form the public reproduction set.

| Plan and receipt | Study | Working pin | Scheduled | Evidence |
|---|---|---|---:|---|
| [Protocol](protocol.md) · [16:25:00](plan-push.json) | agency-originals | `62b8e481` | 164 | [Prior controls](replay.json) |
| Same | architecture-review | `62b8e481` | 11 | [Shared regression](../witness/regression.json) |
| Same | agency-labs | `3f318aaa` | 25 | [Partition and meter checks](meter.json) |
| Same | agency-likelihood | `703ad3b7` | 52 | [Exact likelihoods](decision.json) |
| [Receiver](receiver-plan.md) · [16:28:59](receiver-plan-push.json) | agency-striker | `3315f28e` | 59 | [Target, delays and damage](receiver.json) |
| Same | agency-twosettings | `3f36350a` | 131 | [First pointer comparison](carrier-first.json) |
| Refinement | agency-margins | `15a106b6` | 47 | [Rational signs](exact.json) |
| [Motion](motion-plan.md) · [16:35:01](motion-plan-push.json) | agency-kinetic | `f8b928a9` | 102 | [Path and amplitude comparisons](motion.json) |
| [Calibration](training-plan.md) · [16:39:33](training-plan-push.json) | agency-policy | `9c162aa3` | 39 | [Partial results including failure](policy-first.json) |
| Timing correction | agency-requests | `56cb6187` | 18 | [Return routes](feedback.json) |
| [Coherent storage](cut-plan.md) · [16:43:14](cut-plan-push.json) | agency-collective | `393c7b7f` | 30 | [First transpose comparison](cut-first.json) |
| Refinement | agency-certifycuts | `9f58b17a` | 18 | [Exact supporting vectors](optimal.json) |
| Midpoint correction | agency-risks | `46edad86` | 23 | [Corrected sample counts](risk.json) |

All 719 scheduled entries in this table were inspected at attempt one. Brain executed 105, D1 executed 310 and D2 executed 303. One dependent review was blocked before assignment. Of 713 completed entries, 702 returned diagnostic verdicts, one passed and ten reported gaps. Five more trials failed before producing results. The separate private checker adds one completed diagnostic on D2. No research jobs are pending here.

## What failed and what was checked

* The nine original replays include two earlier failed six-period claims, `test_changed_delay` and `test_return`. The comparison explicitly requires their presence. Maximum numerical change below $2.19\times10^{-14}$. Preserving them is a successful replay.
* Five shared gaps belong to the two measurement runs, the two priority comparisons and their review. The shared reduction matched the linked JSON after key sorting. It kept 1,070 simulator and 140 linked tests, 42 archive verifications, three fresh calculations and eight open flags. Both preparations retain 261 cases and 9,284 observations with 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. Both match 258 historical digests. Preserve [the three arithmetic differences](../../../../simulator/lab/arithmetic.md). No shared routing change.
* Two more gaps arose from demanding exact floating equality to one. The zero-coherence pointer returned 0.9999999999999999. [Use the signed rational margin](exact.py) and compare the numerical pointer separately. Keep the 129 successful original rows. The [first test](boundary.patch) and [initial sample code](sample.patch) recover the issued version. The latter alone applies to agency-margins and agency-kinetic. The [risk check](risk_study.py) compares all 21 precision rows and changes only the initial three-setting sample budget for `e0`, from 591 to **2,361**. No pointer changes.
* The calibration timing assertion failed in one test and stopped `b0,b2,b3,b8,b12`, blocking the parent review. The [partial archive](policy-first.json) groups the 33 returned trial records by part with their common source pins. [The timing patch](timing.patch) reconstructs the error. The [replacement](feedback_retry_study.py) retests all 256 routes at both deadlines, checks the eleven completed route blocks against their previous values and reuses the 21 calibration, flip and bracket rows. A two-tick hop still fits. The separate three-tick long control loses the added evidence.
* The last two gaps came from predicting the wrong extremum of the partial transpose. The forecast entry $-1/4$ exists. The least value is $-1/2$. [Initial assertions](cut.patch) reproduce the stronger, incorrect claim. The [new test](test_optimal.py) checks both entries. The exact bounds are separately derived from integer signs. The common-error quantum storage calculation was exploratory.

## Independent reproduction

On project nodes use the named scheduled studies. Elsewhere use the [project environment](../../../../rip_queue/requirements.lock) from this revision's root. This command uses the corrected implementations. The names of historical reductions differ from module names, for example `agency-requests` uses `feedback_retry_study`. The [shared review](../../../../simulator/lab/README.md) has its own instructions.

```sh
python3 - <<'PY'
from importlib import import_module
import json
from pathlib import Path
base = "foundations.agency.uncertainty.integrate."
for name in ("replay", "meter", "decision", "receiver", "carrier", "exact", "motion",
             "feedback", "feedback_retry", "cut", "optimal", "risk"):
    m = import_module(base + name + "_study")
    rows = json.loads(json.dumps({part:m.evaluate(part) for part in m.PARTS}))
    report = m.review(rows)
    assert not report["flags"] and all(not row["flags"] for row in rows.values())
    print(name, report.get("tests"), report.get("flags"))
PY
```

Every saved result lists the input file digests under `sources`. To reconstruct a historical failure in a disposable copy of this revision apply the corresponding patch or patches with `git apply --unidiff-zero` from the repository root. Check the digests before reproducing that comparison. For example, for the first pointer run use both `boundary.patch` and `sample.patch`. On the corrected tree the first failure records remain inputs to the subsequent comparisons. A solver may choose a different supporting vector. The invariant is the [integer sign check](cuts.md) at each horizon. The growth of the search and the cost of keeping a quantum memory remain separate from its attainable accuracy.
