# Evidence for the regulated uncertainty tests

[Study](README.md) · [Inventory](inventory.json) · [Earlier cap and risk tests](../boundaries/port/runs.md)

On 27 December 2026 the following plans reached the public main branch before their corresponding trials.

| UTC | Plan | What was already known |
|---|---|---|
| [05:44:02](forecast-push.json) | [Access, controllers and four sites](protocol.md) | The supplied review proposed the single-bit minimax formula, overlap threshold and five kinds of controller. The previous pilot and contact computations were available. |
| [05:47:02](control-push.json) | [Gate recurrence and selection](control.md) | Followed the first access calculation. The reserved periods are internal transfer tests on known schedules. |
| [05:54:35](split-push.json) | [Split record and transmission](split.md) | Followed the controller and access results. |
| [06:04:29](setting-push.json) | [Isolated settings](setting-plan.md) | Followed the split experiment and earlier two-station benchmark. |

The receipts identify GitHub push events. They establish the order of the plans and runs. They do not establish independent replication or scientific priority.

| Scheduled study | Working pin | Scheduled jobs | Evidence |
|---|---|---:|---|
| agency-record | `47c0debb` | 172 | [Disclosures and pilot errors](access.json) |
| agency-regulator (first) | `cb59001f` | 74 | [Blocked, test output only](issued/choice.json) |
| agency-regulator | `3b13b613` | 74 | [Action records and controls](choices.json) |
| agency-cycle | `0162c394` | 66 | [Timed interventions](cycles.json) |
| agency-split (first) | `118de655` | 34 | [Rejected test](issued/split.json) |
| architecture-review | `118de655` | 11 | [Shared comparison](regression.json) |
| agency-split | `01259df3` | 34 | [Release and persistence](split.json) |
| agency-setting | `15460004` | 38 | [Measurement settings](settings.json) |

## What passed and what failed

* The access study repeated 66 older computations exactly, including the dense false matches, parity and quiet controls. The 104 new adverse preparations cover 11 bit positions, XOR and balanced labels at both orientations. The 25 tests include the earlier terminal and receiver suites. The 24 optimal quantum reads used the actual class counts. Compare both exact threshold decisions and the suboptimal fixed basis.
* In the first controller study the path sum retained only reachable action prefixes. Reading the final probability of an unreachable word raised a key error. The test job recorded two failures, 72 trial jobs failed and the review was blocked. The [first implementation](issued/choice.py.txt) and [tests](issued/test_choice.py.txt) are retained. The corrected law initializes all final probabilities to zero before filling the supported entries and tests a closed first gate. The new study ran seven tests, 12 action cases and 60 phase cases, then combined them. Preserve the deterministic winner on the reserved schedules, failure on rapid switches, and the zero change in marginal law after cutting the right enable.
* The four-site study ran eight tests including the previous contact suite. It retained every schedule, horizon, partition and ordered return mask. An empty flag set means the predicted law agreed, including the many failures of coincidence between the partitions.
* The [first split test](issued/test_split.py.txt) requested eleven later actions after action two. There are ten later actions and eleven contributions including the current error. The corrected assertion checks both and every remaining length. No score or physics changed. The 32 trial rows agree across runs apart from two overlaps differing by at most $2.3\times10^{-16}$ in floating arithmetic. The audit rows are identical. Eleven tests passed in the correction. The largest absolute deviation of the returned gate scores from the handoff formula was below $5\times10^{-17}$.
* Eight tests and 36 groups checked the setting study. Each group uses 12 latches and both orders of the first measurement axes. Keep all priors, perfect and noisy copies, late copies, half disclosures, equally weighted second settings and timely communication. The coherent calculation has additional physical inputs. The stage scores are synthetic.
* The five accepted research reductions have empty flags. Each summarizes its inputs, source digests, individual results and review. All numerical jobs, tests and dependent reviews used the shared scheduler on Brain, D1 and D2. Issued evidence files stay fixed even if software or arithmetic changes later.

## Shared checks

The shared simulator review ran at the first split pin. Subsequent changes were local to this research, study definitions and documentation. No shared evolution or measurement routing was changed. The review ran 1,070 simulator tests and 140 associated study tests. Of 45 versioned comparisons 42 verified archived records and three ran fresh calculations. Eight retained adverse flags.

Both fresh preparations matched all 261 archived case digests over 9,284 observations per preparation. Both kept 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only cases. The measurement and priority jobs retained their four gap verdicts and 52 open targets per preparation. The [previous agency review](../regression.json) retains three ideal arithmetic differences, in the Stanford narrow arm, three-cloud and tungsten-source cases. See [arithmetic controls](../../../simulator/lab/arithmetic.md). The [current extract](regression.json) uses the same fields. Its only changes are the ideal digest comparison and associated list. No new empirical credit follows from these checks.

## Reproduce

Use the [scheduler definitions](../../../rip_queue/studies/) on project nodes. Independent reproduction in the [project environment](../../../rip_queue/requirements.lock) can use the following from the repository root. The study drivers execute predecessor tests as well as local checks. The code below compares each returned number with its issued value, allowing only absolute tolerance for floating arithmetic. Keep exact strings, integers, flags and pass decisions fixed.

```sh
python3 - <<'PY'
from importlib import import_module
from pathlib import Path
import json
import math

def compare(a, b):
    if isinstance(b, dict):
        assert a.keys() == b.keys()
        for k in b:
            compare(a[k], b[k])
    elif isinstance(b, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            compare(x, y)
    elif isinstance(b, float):
        assert math.isclose(a, b, rel_tol=0, abs_tol=1e-12), (a, b)
    else:
        assert a == b, (a, b)

root = Path("foundations/agency/regulation")
for name, record in (("record", "access"), ("choice", "choices"), ("cycle", "cycles"),
                     ("split", "split"), ("setting", "settings")):
    module = import_module("foundations.agency.regulation." + name + "_study")
    saved = json.loads((root / (record + ".json")).read_bytes())
    rows = {k: module.evaluate(k) for k in module.PARTS}
    audit = module.review(rows)
    assert not audit["flags"] and all(not row["flags"] for row in rows.values())
    compare(json.loads(json.dumps(rows)), saved["results"])
    compare(json.loads(json.dumps(audit)), saved["audit"])
    print(name, audit["tests"])
PY
```

The blocked controller is reproducible at [its public revision](https://github.com/s0m3body-github/relative-infinity-project/commit/f243fa129ef0185a5e82f9a5f64a1f9e88f575bb). The rejected split test is at [its public revision](https://github.com/s0m3body-github/relative-infinity-project/commit/a7b7c3a59cb6c514fd536bb0e5e701478ea93443). For offline use substitute the corresponding issued source snapshots at their original names in a disposable copy. The first run should raise the missing-word error and the second should report the length mismatch. Verify issued input digests against these snapshots. The archived reports are inputs to later studies.
