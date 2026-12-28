# Evidence for the objective present tests

[Programme](README.md) · [Dependencies and claims](inventory.json) · [Registered designs](protocol.md) · [Shared checks](../../simulator/lab/README.md)

## Order of the investigation

Collected the prior [observer comparison](../agency/uncertainty/tandem/runs.md) first. Its five latest science reductions matched byte for byte and its shared regression matched with the same public fields. The train and acceleration predictions came from the research exchange. The plans below precede the corresponding calculations. The receiver correction follows inspection of a failure.

| Receipt on 28 December 2026 UTC | Study | Working pin | Entries | Inputs and results |
|---|---|---|---:|---|
| [11:03:41](plan-push.json) | present-train | `aa61238e` | 43 | [Train](train_study.py) · [Readings](train.json) |
| Same | present-order | `6d67054d` | 38 | [Orders](order_study.py) · [Cuts](order.json) |
| Same | present-capacity | `60a45bac` | 35 | [Allocation](capacity_study.py) · [Bounds](capacity.json) |
| [11:11:09](field-push.json) | present-field | `86e23adb` | 90 | [Design](field-plan.md) · [Evolution](field_study.py) · [Original local errors](field.json) |
| [11:13:55](receiver-push.json) | present-receiver | `dc62abc7` | 82 | [Correction](receiver-plan.md) · [Detector](receiver_study.py) · [Both records](receiver.json) |
| [11:13:24](access-push.json) | present-access | `aad9a05d` | 40 | [Design](access-plan.md) · [Laboratory](access_study.py) · [Controls](access.json) |
| Same | architecture-review | `aad9a05d` | 11 | [Common regression](regression.json) |
| [11:17:53](stencil-push.json) | present-stencil | `45bb981e` | 67 | [Design](stencil-plan.md) · [Cones](stencil_study.py) · [Reconstruction](stencil.json) |

The working pins identify scheduled revisions. Public copies use the source digests in each report. All 406 entries completed, including dependent reviews. Brain ran 28, D1 ran 188 and D2 ran 190. There were 400 diagnostics, one pass and five gaps. A diagnostic means the calculation completed under its stated checks. The first field review checked interpolated crossings. Its local probe accepted **26 wrong edges**. The correction reran every input and retained all 54 good readings. The overwrite and unequal-speed failures are intentional controls.

The final study ran 34 tests, including earlier instrument and candidate controls. It checked the displayed train samples, frame times, inspection readings and associations between the offline controls and their data. It did not test a browser rendering engine.

## Shared regression

The [reduction](regression.json) matches the [previous public reduction](../agency/uncertainty/tandem/regression.json) after key sorting. The two measurement runs, two priority checks and their shared review retained their five gaps. The suite ran 1,070 simulator and 140 linked tests, 42 archive verifications and three fresh calculations. Eight portable cases still carry flags. Both preparations retained 261 cases and 9,284 observations with 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. All 261 stage-survival digests and 258 ideal digests matched their original records. The [known ideal arithmetic differences](../../simulator/lab/arithmetic.md) remain in the narrow Stanford ring, three-cloud gravity and tungsten source cases. No measurement routing or scoring changed. The later stencil study reuses the same shared code.

## Independent reproduction

From the repository root, the first five examples need only the Python standard library. The field, receiver, stencil and their full studies also use NumPy. The two train commands separate changing coordinates from inspecting a nominated instant.

```sh
python3 -S -m simulator.present train --frame -0.6
python3 -S -m simulator.present train --now 0.25
python3 -S -m simulator.present orders --hold 2 0.125
python3 -S -m simulator.present capacity
python3 -S -m simulator.present lab --boost 0.6 --speed 0.6
python3 -m simulator.present field --speed -0.6 --pitch 64
```

The [study definitions](../../rip_queue/studies/) call the same evaluation functions. For independent reproduction outside the shared installation, use Python 3.12 with NumPy. The following checks use no scheduler service. The complete numerical archive includes all signs and finite grid errors. Expect floating-point differences between platforms.

```sh
python3 - <<'PY'
from importlib import import_module
from pathlib import Path
from hashlib import sha256
import json
base = "foundations.present."
for name in ("train", "order", "capacity", "field", "receiver", "access", "stencil"):
    m = import_module(base + name + "_study")
    saved = json.loads((m.D/(name + ".json")).read_text())
    for path, digest in saved["sources"].items():
        assert sha256(Path(path).read_bytes()).hexdigest() == digest, path
    rows = json.loads(json.dumps({key:m.evaluate(key) for key in m.PARTS}))
    review = m.review(rows)
    assert not review["flags"] and not any(r["flags"] for r in rows.values())
    if name == "receiver":
        assert review["wrong"] == {"old":26, "new":0}
    print(name, review["tests"], review.get("worst"))
PY
```

The public forecasts and measurements establish neither independent experimental confirmation nor priority for a new law. The [continuum derivation](field.md) and [ordering argument](order.md) state which conclusions extend beyond the samples.
