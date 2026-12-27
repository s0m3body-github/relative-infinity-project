# Evidence for the hidden route experiments

[Question](README.md) · [Assumptions](inventory.json) · [Previous experiment](../runs.md) · [Study definitions](../../../../rip_queue/studies/)

The earlier 81-job tagging reduction matched [the saved record](../mark.json) before this series. The new studies change the observer's access and the competing mechanisms. They give conditional predictions, mathematical checks and a retrospective comparison to published data. The separate [shared regression](../../regression.json) checks for damage to the existing simulator.

## Sequence and provenance

The first five plans have public push receipts on 27 December 2026 UTC. Each successive question could use earlier findings. The last sensitivity analysis was fixed locally before its run at working commit `6fd9e764` and made public together with the results. Times refer to registration, not to independent review. Working revisions identify the issued code in the research checkout. The public tree carries the inputs, tests, calculations and reductions separately from private scheduling records.

| Scheduled study | Working revision | Jobs including reduction | Plan and public receipt | Returned record |
|---|---|---:|---|---|
| agency-search | `16ac53e0` | 75 | [Exclusion](protocol.md) · [08:52:55](plan-push.json) | [search](search.json) |
| agency-naming | `9dad982f` | 50 | [Identification](identify-plan.md) · [08:55:15](identify-plan-push.json) | [identify](identify.json) |
| agency-carrier | `12e74af2` | 62 | [Local contact](carrier-plan.md) · [08:58:19](carrier-plan-push.json) | [carrier](carrier.json) |
| agency-budget | `50fd354b` | 65 | [Private supply](capacity-plan.md) · [09:00:56](capacity-plan-push.json) | [capacity](capacity.json) |
| agency-coherent | `7538c3a9` | 69 | [Coherent contact](coherent-plan.md) · [09:04:50](coherent-plan-push.json) | [coherent](coherent.json) |
| architecture-review | `7538c3a9` | 11 | [Verification procedure](../../../../simulator/lab/README.md) | [shared regression](../../regression.json) |
| agency-stability | `7c9e88da` | 51 | [Reliability](stability-plan.md) | [stability](stability.json) |

All 383 jobs finished on the first attempt. Brain returned 74, D1 returned 152 and D2 returned 157. Of these, 377 were diagnostic, one passed and five retained gaps. All six study audits have empty flag lists. The five gaps are the two historical measurement comparisons, two priority comparisons and the shared review. Completion adds no new experimental passes.

## What was checked

* **Exclusion.** Six tests, 79 previous contact trials, 393,216 simulated words and 396 decision trees. The deadline grid spans one to 64 ports and fault allowances 0, 1, 2, 4 and 8. [Derivation](search.md)
* **Identification.** Four tests and 5,071 state and horizon comparisons against exhaustive choice of the next port, with a separate enumeration of sign records through eleven contacts for up to seven ports. Preserve the difference between naming the actual connection and predicting a new bit.
* **Contact.** Eight tests, 73,728 local contact records and 96 withheld forecasts on wider structured inputs. Preserve the tap, write, lost return, address errors, early and late copies, and leaked setting. [Physical timing](switch.md)
* **Private supply.** Four tests, 516 finite games, 183,040 divisions of the private preparations and 684 checks with explicit private tapes. This is a separate worst-case experiment against an adaptive earlier output.
* **Coherent return.** Two tests, 48 rotation cases, 90 copy settings and joint checks of the routing costs. Maximum recorded residual in the spin checks was $2.34\times10^{-15}$ rounded upward. [Two constructions](coherent.md) and [eleven published measurements](stability.md) have different evidential roles.
* **Reliability.** Two tests, 42 error designs and seven comparisons of renewed and persistent mechanisms with all short words through length ten. Keep the ideal, worn and intermittent instruments separate.

The shared review ran 1,070 simulator and 140 linked tests, and compared 45 registered studies, 42 archived and three fresh, with eight open flag sets. Both historical preparations kept 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes over 261 cases and 9,284 observations. Stage survival matched all 261 historical digests. Ideal matched 258 with the [existing arithmetic differences](../../../../simulator/lab/arithmetic.md) for Stanford narrow, three-cloud and tungsten-source phase. The subsequent reliability analysis is local to this study.

## Independent reproduction

The project uses the scheduler with the study names above. In a separate public checkout, the equivalent calculation from the repository root uses the [project environment](../../../../rip_queue/requirements.lock). Keep the archived JSON files in place. The scheduling metadata is separate from the scientific comparison. The only relaxed comparison below is the final bound column of the copy table where a square root at an endpoint amplifies roundoff.

```sh
python3 - <<'PY'
from importlib import import_module
from pathlib import Path
import json
import math

def compare(x, y, path=()):
    if isinstance(y, dict):
        assert x.keys() == y.keys(), path
        for key in y:
            compare(x[key], y[key], path+(key,))
    elif isinstance(y, list):
        assert len(x) == len(y), path
        for i, (a, b) in enumerate(zip(x, y)):
            compare(a, b, path+(i,))
    elif isinstance(y, float):
        edge = (len(path) == 4 and str(path[0]).startswith("copy-")
                and path[1] == "rows" and path[-1] == 3)
        assert math.isclose(x, y, abs_tol=2e-7 if edge else 2e-10,
                            rel_tol=0), (path, x, y)
    else:
        assert x == y, (path, x, y)

base = Path("foundations/agency/uncertainty/routes")
for name in ("search","identify","carrier","capacity","coherent","stability"):
    mod = import_module("foundations.agency.uncertainty.routes."+name+"_study")
    saved = json.loads((base/(name+".json")).read_bytes())
    rows = json.loads(json.dumps({k:mod.evaluate(k) for k in mod.PARTS}))
    audit = json.loads(json.dumps(mod.review(rows)))
    assert not audit["flags"] and all(not row["flags"] for row in rows.values())
    compare(rows,saved["results"])
    compare(audit,saved["audit"])
    print(name,audit["tests"])
PY
```
