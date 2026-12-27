# Evidence and reproduction

[Study](README.md) · [Assumptions](inventory.json) · [Previous experiments](../runs.md) · [Shared checks](../../../../../simulator/lab/README.md)

## Status

These are mathematical constructions in the [simulator programme](../../../../../simulator/programme.md#keep-two-assessments). There is no new empirical level, score, shared assumption removal or independently measured transfer. Free trajectories and internal gates are prescribed. The [measured walks](../../walks.md) do not calibrate this model. Research code, tests and queue definitions are local to the study. The earlier architecture regression and measured gaps remain unchanged.

| Study | Working pin | Jobs with review | Evidence |
|---|---|---:|---|
| memory-passage | 1bd7ddec | 45 | [Plan](protocol.md) · [push](plan-push.json) · [record](passage.json) |
| memory-channel | 65535e9a | 33 | [Plan](protocol.md) · [push](plan-push.json) · [record](channel.json) |
| memory-geometry (issued) | 61d21bb4 | 42 | [Plan](geometry-plan.md) · [push](geometry-push.json) · [record](geometry-first.json) |
| memory-geometry | 12ffd510 | 42 | [Plan](geometry-plan.md) · [push](geometry-push.json) · [record](geometry.json) |
| memory-return | 923a9f57 | 74 | [Plan](return-plan.md) · [push](return-push.json) · [record](ring.json) |
| memory-handoff | dcfa4e2e | 44 | [Plan](handoff-plan.md) · [push](handoff-push.json) · [record](handoff.json) |
| memory-dependence | cd0e5a35 | 24 | [Plan](dependence-plan.md) · [push](dependence-push.json) · [record](dependence.json) |

The two first studies share the same protocol. The geometry calculation follows the single staged example on the integer grid. The returning orbit and its interventions are progressively more selected. Keep the population denominators alongside it. Push events date the plans before the corresponding runs. Public and working revisions differ.

The first geometry review reported a test error. The calibration loop supplied the dictionary keys to the gate calculation. The trial and reduction paths used the matrices. Keep the [issued revision](https://github.com/s0m3body-github/relative-infinity-project/commit/1df7b46c47d75efde785b5c66e59522af70a491e) and [full failed record](geometry-first.json). The correction iterates over the values. The repeat also checks reflection and every uncorrelated success with dense spin operators. Both tables of position and gate volumes matched the first calculation exactly.

## What was challenged

* [Passage](test_passage.py) preserves the preceding [order](../order.json) and [timing](../timing.json) studies. It rechecks the normal, flipped, independent and reversed cases, both orders with shared and independent timing errors, and adds reversible trajectories, detector interventions, classical alphabets and Clifford actions.
* [Channel](test_channel.py) checks all signed Pauli images, the six triangular orders, the local detector, entangled and independent receivers, reversal and unread copies. The angle grid has nine settings per axis. The maximum numerical diagnostic was below 4.1 × 10⁻¹⁵.
* [Geometry](test_geometry.py) verifies the partition, the analytic 1/32 case, all four candidate gate actions and a reflected example. The exact [volume argument](geometry.md) assumes the stated gap distribution. It does not extrapolate a rare grid frequency.
* [Ring](test_ring.py) checks integer steps versus rational crossing times, volumes, a disconnected receiver, and reversal of the signed record over its orbit. Each speed assignment has a complete volume certificate. Dense checks and classical input sweeps use selected representatives. The maximum recorded discrepancy in these checks was below 2.7 × 10⁻¹⁴.
* [Handoff](test_handoff.py) checks all three axes for twelve periods, a full spin reference, the launch region and both uniform and single-contact errors. The choice of orbit preceded this computation and followed the broad sweep.
* [Dependence](test_dependence.py) checks each body and all subsets through period 12. It uses an independently assembled five-spin matrix and compares with the product-operator calculation, including repeated independent phase errors. Keep the tests with no locally visible component, the damaged Bell pair with a correct X record and the initially irrelevant receiver.

## Reproduce

Use the [scheduler definitions](../../../../../rip_queue/studies/) and [dependencies](../../../../../rip_queue/requirements.lock). Each study runs the test part, its controls, sweep and dependent reduction. The archives contain all result rows, inputs, source hashes and flags. In this project use the shared scheduler for scientific execution. The body of a replay in an independent compute environment is below. Use the repository root, retain the archived dependencies, compare exact fractions literally, and allow numerical roundoff for dense matrices. The first geometry attempt requires its issued code.

```python
from importlib import import_module
from pathlib import Path
import json

root = Path("quantum/energy_exchange/assembly/memory/transfer")
for name in ("passage", "channel", "geometry", "ring", "handoff", "dependence"):
    module = import_module("quantum.energy_exchange.assembly.memory.transfer." + name + "_study")
    saved = json.loads((root / (name + ".json")).read_text())
    rows = {k: module.evaluate(k) for k in module.PARTS}
    audit = module.review(rows)
    assert rows.keys() == saved["results"].keys()
    assert not audit["flags"] and all(not row["flags"] for row in rows.values())
    print(name, "new", audit, "archived", saved["audit"])
```
