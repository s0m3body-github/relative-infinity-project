# Evidence and reproduction

[Study](README.md) · [Earlier tests](../runs.md) · [Dependencies](inventory.json) · [Evidence levels](../../../../../../simulator/programme.md#keep-two-assessments)

The results are mathematical tests on the selected ring. They earn no empirical credit, verified removal in the common simulator or change of shared measurement routing. All new code, queue entries and tests are specific to this experiment.

| Study | Working pin | Jobs including review | Evidence |
|---|---|---:|---|
| repair-block | 3a21654a | 37 | [Plan](protocol.md) · [push](plan-push.json) · [checks](test_block.py) · [results](block.json) |
| repair-flight | 423af3de | 41 | [Same plan](protocol.md) · [checks](test_flight.py) · [results](flight.json) |
| repair-segment | 4da6888f | 38 | [Plan](schedule-plan.md) · [push](schedule-push.json) · [checks](test_segment.py) · [results](segment.json) |
| repair-schedule | 56d937e9 | 20 | [Same timing plan](schedule-plan.md) · [checks](test_schedule.py) · [results](schedule.json) |
| repair-store | 4970ab41 | 26 | [Plan](store-plan.md) · [push](store-push.json) · [checks](test_store.py) · [results](store.json) |
| repair-witness | 5b58c0b1 | 12 | Exploratory diagnosis after timing results · [checks](test_witness.py) · [results](witness.json) |

Working and public revisions differ. The push receipts date the plans before their respective tests. The later plans knew the preceding results. The archives retain the input digests, individual readings and review. All six completed reductions have empty flags.

## Failed attempts

* [First block attempt](https://github.com/s0m3body-github/relative-infinity-project/commit/10a8c05bf91cdf377d35b88d45d82eb34cf20aef), working pin 95b7dc4a. The completeness check retained an index for each local record instead of summing over it. All ten angle jobs returned an array where the serializer needed a scalar. Twenty-six trials completed and the dependent review was blocked. The repeat sums the Kraus effects, checks normalization and exercises serialization.
* [First flight attempt](https://github.com/s0m3body-github/relative-infinity-project/commit/bcc16a5ca8548cb4fbb3639484b2268f0cc03e45), working pin d0aab704. All forty trials ran. Review compared a JSON list directly with a tuple. The repeat checks both components exactly after conversion and tests that a perturbed value is rejected. Both studies were reissued with their full original grids.

## What was checked

The block calculation enumerates the binary spaces, checks the signed gate by amplitudes and reverses the extraction. The full flight repeats the [13 cuts and previous noise range](../dependence.json), the contact order from independently computed rational winding times, and the 1/56 launch margin. It counts every single Pauli location and compares the dense reduced dynamics to the signed Pauli calculation. The archive's 11-period output labeled bell in the terminal table is a channel statistic on that interval. Only its parity entry scores the specified shorter preparation.

The two integer polynomial expansions agree for all 234 intervals and axes. The timing study uses exact integers for choosing and comparing masks. The two-column witnesses match the leading coefficients and check the logical Pauli corrections by amplitude cancellation. The storage study checks 481,480 local state and working-register combinations through depth five, all input histories through that depth and round trips at depth 108 for every capacity. The largest discrepancy against the binomial and unrestricted score checks was below 1.8 × 10⁻¹⁴. Floating discrepancies are validation diagnostics. The proofs of the finite bounds are in [the storage calculation](store.md).

## Replay

Use the [scheduler definitions](../../../../../../rip_queue/studies/) with the [pinned packages](../../../../../../rip_queue/requirements.lock). In this project run scientific work through the shared queue. Follow the table in order for affected studies. Each includes its own tests and dependent review. Compare the signed scores, adverse cases and integer coefficients as well as flags. Earlier archives are inputs to later studies. Keep those frozen when checking the original calculations.

For an independent compute environment the body of the replay below starts from the repository root and reproduces the JSON boundary between trials and review.

```python
import json
from importlib import import_module
from pathlib import Path
from hashlib import sha256

root = Path("quantum/energy_exchange/assembly/memory/transfer/repair")
for name in ("block", "flight", "segment", "schedule", "store", "witness"):
    saved = json.loads((root / (name + ".json")).read_text())
    for path, digest in saved["sources"].items():
        assert sha256(Path(path).read_bytes()).hexdigest() == digest
    module = import_module(".".join((*root.parts, name + "_study")))
    rows = {p: json.loads(json.dumps(module.evaluate(p), allow_nan=False)) for p in module.PARTS}
    audit = module.review(rows)
    assert rows.keys() == saved["results"].keys()
    assert not audit["flags"] and all(not row["flags"] for row in rows.values())
    print(name, "new", audit, "archived", saved["audit"])
```

Compare dictionaries by trial name or size. Worker completion order can vary and the last digits of floating-point results can differ across platforms.
