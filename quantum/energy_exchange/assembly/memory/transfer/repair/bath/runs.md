# Evidence and reproduction

[Study](README.md) · [Earlier local repair](../runs.md) · [Inventory](inventory.json) · [Evidence levels](../../../../../../../simulator/programme.md#keep-two-assessments)

The first physical conjecture failed. The revised recurrence, motion, pair, probe, detector and drift reviews have empty flags. These calculations are mathematical tests on a chosen orbit. Shared dynamics, measurement routing and historical scores are unchanged.

| Study | Working pin | Jobs with review | Evidence |
|---|---|---:|---|
| bath-cycle | f9d47009 | 50 | [Plan](protocol.md) · [push](plan-push.json) · [refuted tests](test_cycle.py) · [record](cycle.json) |
| bath-order | 177bf491 | 52 | [Revised plan](order-plan.md) · [push](order-push.json) · [tests](test_order.py) · [record](order.json) |
| bath-motion | 86ee74c7 | 82 | [Same revised plan](order-plan.md) · [trajectory tests](test_motion.py) · [speed tests](test_speed.py) · [record](motion.json) |
| bath-pair, issued | 5072ce61 | 47 | [Two failed trials](https://github.com/s0m3body-github/relative-infinity-project/commit/7a13d9bbb283c1b9e82f0006dab19a3c00b21698) |
| bath-pair | eba429c8 | 47 | [Plan](pair-plan.md) · [push](pair-push.json) · [tests](test_pair.py) · [record](pair.json) |
| bath-probe | 01affc40 | 62 | [Same carrier plan](pair-plan.md) · [tests](test_probe.py) · [record](probe.json) |
| bath-detector | 60efa61c | 68 | [Plan](detector-plan.md) · [push](detector-push.json) · [tests](test_detector.py) · [record](detector.json) |
| bath-drift | 0c3e3689 | 27 | [Plan](drift-plan.md) · [push](drift-push.json) · [tests](test_drift.py) · [record](drift.json) |

Push receipts date the plans before the indicated comparisons. The working pins differ from the public revisions. The detector pairs were selected after the speed sweep. The drift calculation followed inspection of the ideal readout.

## Two different failures

* The cycle archive deliberately retains both false assertions about period six and the amplitude rejection. The original signed history suffices to refute them. The [replacement](return.md) compares the new binary prediction on all 256 errors per block to dense operators, retains the original paired examples and resolves the discrepancy. Maximum numerical residual below 6.3 × 10⁻¹³.
* In the first pair run, trials 35 and 44 failed a within-interval consistency assertion and the review was blocked. A passing Z was labeled by its position among all ordinary gates. A gate on disjoint bodies can move across that Z as the launch varies. The replacement assigns each insertion to the next ordinary contact on its own body. All physical products are unchanged by this commutation. The repeat includes an explicit within-interval regression. It checks both orders of grouping, integrates 69,140 rectangles and verifies samples of every occurring joint sign with independent matrices.

The five-spin and detector checks have discrepancies below 1.2 × 10⁻¹³. Exact rational calculations cover launch lengths, detector sums at ideal gates and speed extrema. Floating-point tolerances verify implementations. They do not model experimental uncertainty.

## Replay

Use the [study definitions](../../../../../../../rip_queue/studies/) with the [pinned packages](../../../../../../../rip_queue/requirements.lock) through the shared scheduler. Keep earlier archives frozen as inputs. Use the issued revision for the first pair attempt. For an independent compute environment the body of a replay starts in the repository root. Compare complete readings by trial name, exact fractions literally and dense matrices up to roundoff. The first study is expected to report a scientific gap even on a correct replay.

```python
from hashlib import sha256
from importlib import import_module
from pathlib import Path
import json

root = Path("quantum/energy_exchange/assembly/memory/transfer/repair/bath")
for name in ("cycle", "order", "motion", "pair", "probe", "detector", "drift"):
    saved = json.loads((root / (name + ".json")).read_text())
    for path, digest in saved["sources"].items():
        assert sha256(Path(path).read_bytes()).hexdigest() == digest
    mod = import_module(".".join((*root.parts, name + "_study")))
    rows = {k: json.loads(json.dumps(mod.evaluate(k), allow_nan=False)) for k in mod.PARTS}
    audit = mod.review(rows)
    assert rows.keys() == saved["results"].keys()
    assert {k for k, r in rows.items() if r["flags"]} == ({"tests"} if name == "cycle" else set())
    assert audit["flags"] == saved["audit"]["flags"]
    print(name, "new", audit, "archived", saved["audit"])
```
