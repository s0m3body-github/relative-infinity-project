# Reproducing the moving-observer tests

[Study](README.md) · [Assumptions](inventory.json) · [Earlier settings](../swap/runs.md) · [Named studies](../../../../rip_queue/studies/)

The most recent [settings](../swap/wheels.json) and [moving-record](../../../../quantum/energy_exchange/assembly/memory/transfer/dependence.json) reductions matched their issued summaries before this work. The six records below are GitHub push times on 27 December 2026 UTC. Each registration could build on completed earlier work. Working pins identify the research checkout. The public tree carries the sources and evidence separately from runtime records.

| Registration and receipt | Scheduled study | Working pin | Jobs | Returned evidence |
|---|---|---|---:|---|
| [Visits](protocol.md) · [10:21:03](plan-push.json) | agency-visits | `2c497262` | 73 | [Span and perturbations](access.json) |
| Same | agency-visitors | `3b51afca` | 42 | [Physical probes](meter.json) |
| [Together](joint-plan.md) · [10:23:31](joint-plan-push.json) | agency-together | `46ac1bfe` | 47 | [All groups](joint.json) |
| [Fifth body and delivery](ballistic-plan.md) · [10:26:36](ballistic-plan-push.json) | agency-fifth | `de75fca4` | 43 | [Speed scan](ballistic.json) |
| Same | agency-agreement | `97bb11ce` | 8 | [Communication](agreement.json) |
| [Shared verification](../../../../simulator/lab/README.md) | architecture-review | `de75fca4` | 11 | [Regression](../../regression.json) |
| [Integer tails](speed-plan.md) · [10:32:04](speed-plan-push.json) | agency-inflight | `fdd3edf8` | 43 | [Local replacement](replace.json) |
| Same | agency-speeds | `223613a9` | 115 | [All integer speeds](speed.json) |
| [Noisy settings](return-plan.md) · [10:35:02](return-plan-push.json) | agency-returning | `99ddf3b2` | 43 | [Guessing two quantities](returning.json) |
| Integer tails | agency-copies | `06599220` | 41 | [Missing terms](copies-first.json) |
| Same | agency-copies | `e6845e3e` | 41 | [Inverted return](copies-second.json) |
| Same | agency-copies | `89f0fc0b` | 41 | [Verified copies](copies.json) |
| [Reference bound](reference-plan.md) · [10:40:06](reference-plan-push.json) | agency-reference | `a8c3f3a4` | 44 | [Numerical misses](reference-first.json) |
| Same | agency-reference | `9f53dd59` | 44 | [Verified bound](reference.json) |

All 636 jobs completed on the first scheduler attempt. Brain ran 146, D1 ran 242 and D2 ran 248. The scheduler recorded 597 diagnostics, one pass and 38 gaps, including dependent reviews. All ten current study reductions have empty flags. Nothing here changes experimental credit.

## What failed and how to reproduce it

* The first amplitude audit lost one of two different Pauli products each time they occupied exactly the same bodies. For example, backup 0 at lap 2 had two five-body terms. The incorrect one-term matrix comparison missed by $1/\sqrt{32}$. This affected 26 trajectories, one unit test and the reduction. Retain all signed products per subset. The scan used individual terms throughout.
* The second audit assumed every simultaneous record had the same positive polarity at home. Inverting the initial fifth spin to +Z at −140 returns **−X** at home. Dephasing plus reversal has uncorrected Bell overlap zero. Keep the negative reading. Only the expected overlap and its regression test changed. This gave two more gap verdicts. The largest discrepancy in the corrected audit was below $2.7\times 10^{-13}$.
* In the reference check, direct inversion at shift $10^{-4}$ missed the absolute $10^{-9}$ target for two pairs with the joint test and four pairs with the sum test. The largest miss was $1.73\times10^{-9}$ rounded up. Both runs and their review remain recorded. With $P$ the all-perfect projector, invert $L+aI+P$ and add $[1/a-1/(1+a)]P$. The two expressions agree since $LP=0$. The new check includes the residual of the original inverse. Worst residual or spectral discrepancy was below $2.6\times10^{-12}$. The rational brackets were unchanged.

For a historical replay in a disposable copy of the public tree, apply `git apply --unidiff-zero foundations/agency/uncertainty/courier/second.patch` to reconstruct the second audit, then [first.patch](first.patch) the same way to get the first. [Second audit patch](second.patch) · [Original inverse patch](inverse.patch) (apply separately to the current source). The reconstructed files match the respective archived input digests. Select the corresponding saved file and expect the flags above. The separate scientific correction runs used the original inputs and controls.

## Scope of verification

The visits study replayed all 22 earlier rows, the original orbital ordering, open launch tolerance, signed axes, subset and loss controls. The shared regression matched the [published summary](../../regression.json) with 1,070 simulator and 140 linked tests. Of 45 registered comparisons, 42 were archive checks and three fresh calculations. Eight retained flags. On both preparations, 261 cases and 9,284 observations still gave 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. Stage survival matched all 261 historical digests and ideal matched 258. [Stanford narrow, three-cloud and tungsten-source phase](../../../../simulator/lab/arithmetic.md) remain open. Five gap verdicts belong to these measurement, priority and shared reviews. Subsequent extensions are study-local.

## Current independent replay

Use the scheduled studies listed above on project nodes. From the root of an independent checkout with the [project environment](../../../../rip_queue/requirements.lock), the following runs the equivalent trials, including the dependent reductions. Preserve the issued JSON files as inputs. Run with a single numerical library thread for small matrices. The discrete decisions and rational thresholds are compared exactly. The float tolerance allows different numerical libraries. The studies enforce their separate internal thresholds.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 - <<'PY'
from importlib import import_module
from pathlib import Path
import hashlib
import json
import math

def compare(x,y):
    if isinstance(y,dict):
        assert x.keys()==y.keys()
        for k in y:
            compare(x[k],y[k])
    elif isinstance(y,list):
        assert len(x)==len(y)
        for a,b in zip(x,y):
            compare(a,b)
    elif isinstance(y,float):
        assert math.isclose(x,y,abs_tol=1e-9,rel_tol=0), (x,y)
    else:
        assert x==y, (x,y)

base = Path("foundations/agency/uncertainty/courier")
for name in ("access","meter","joint","ballistic","agreement","replace","speed",
             "returning","copies","reference"):
    saved = json.loads((base/(name+".json")).read_bytes())
    for path,digest in saved["sources"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==digest, path
    mod = import_module("foundations.agency.uncertainty.courier."+name+"_study")
    rows = json.loads(json.dumps({k:mod.evaluate(k) for k in mod.PARTS}))
    audit = json.loads(json.dumps(mod.review(rows)))
    assert not audit["flags"] and all(not row["flags"] for row in rows.values())
    compare(rows,saved["results"])
    compare(audit,saved["audit"])
    print(name,audit["tests"])
PY
```
