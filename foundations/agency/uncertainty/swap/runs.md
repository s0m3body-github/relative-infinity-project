# Crossover evidence and reproduction

[Study](README.md) · [Dependency inventory](inventory.json) · [Previous evidence](../routes/runs.md) · [Scheduler definitions](../../../../rip_queue/studies/)

The previous 51-job reliability reduction matched the [issued results](../routes/stability.json) before these tests. The series advances one question at a time. Later registrations could use earlier findings. The linked event records are public GitHub push times on 27 December 2026 UTC. Short working pins identify the research checkout. The public tree contains the scientific sources, controls and results separately from private runtime records.

| Registration and public receipt | Scheduled name | Working pin | Jobs | Returned evidence |
|---|---|---|---:|---|
| [Two pairs](protocol.md) · [09:34:50](plan-push.json) | agency-cross | `aaf819f8` | 45 | [Fixed wiring](cross.json) |
| [Late switch](late-plan.md) · [09:38:03](late-plan-push.json) | agency-late | `e7d1115a` | 55 | [Adaptive rivals](late.json) |
| [Hardware](cycle-plan.md) · [09:38:03](late-plan-push.json) | agency-cycle, issued in error | `d0d029cb` | 65 | Same rows as replay |
| Same registration | agency-permutation | `9a96d89f` | 65 | [Reassigned and replayed](cycle.json) |
| [General records](beyond-plan.md) · [09:43:52](beyond-plan-push.json) | agency-alignment | `f7ce7eeb` | 42 | [Independent units](alignment.json) |
| Same registration | agency-orbitshift | `47f01aca` | 66 | [Common slip](orbitshift.json) |
| [Private settings](quiz-plan.md) · [09:47:37](quiz-plan-push.json) | agency-orbitquiz | `f5a4d9e0` | 67 | [Damaged and reflected records](quiz.json) |
| [Shared verification](../../../../simulator/lab/README.md) | architecture-review | `f5a4d9e0` | 11 | [Regression](../../regression.json) |
| [Fixed private register](wheels-plan.md) · [09:51:12](wheels-plan-push.json) | agency-wheels, first | `6cd61c77` | 48 | [Failed assertion code](wheels-first.json) |
| Same registration | agency-wheels | `499b6da7` | 48 | [Corrected test](wheels.json) |

All 512 scheduled jobs finished on the first attempt on Brain (107), D1 (210) and D2 (195). There were 504 diagnostic jobs, one pass and seven gap verdicts. The total includes both explicit replays. Five gaps are the two historical measurement checks, two priority checks and the shared review. Two are the original private-register unit test and its dependent review. No new empirical credit.

**Preserved controls and corrections.**

* The [two-mode experiment](cross.md) replayed seven earlier covariance predictions. The late-route study compared 4,704 flight records and 1,768 adaptive choice games. Leaking the setting and planting the complete record both defeat an inference of independent contact.
* The original working submission reused a scheduler name belonging to an older decision study. We restored all three historical definitions byte for byte and verified the corrected name with a new submission. All results, flags and audit fields were identical. Use only `agency-permutation` for this experiment. [Full-word and permutation counts](cycles.md)
* [The ring tests](drift.md) preserve the invisible cyclic translation, uniform words, single exceptions and the loss of a common handedness. [The setting tests](challenge.md) used 36,156 rotation representatives covering all first words at the six sizes, plus 37,352 local readout trials. The final private-register test checked 390,000 seed and menu combinations and 6,912 physical routes.
* The issued test for a permanently empty menu of useful questions subscripted `None`. Its [original source](https://github.com/s0m3body-github/relative-infinity-project/blob/4725f138abb3a9503cd3291e2796f70eb29f7dea/foundations/agency/uncertainty/swap/test_wheels.py) and failure are retained. The corrected assertion checks for `None` directly. All 46 non-test rows matched. The two-block miss with one damaged bit remains 12.00054%.
* The shared review reproduced the [existing summary](../../regression.json) with 1,070 simulator tests and 140 linked tests, 45 registered comparisons including 42 archive verifications and three fresh calculations. Eight comparisons still have flags. Both preparations retained 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes over 261 cases and 9,284 observations. Stage survival matched all 261 historical digests and ideal matched 258. [The three arithmetic differences](../../../../simulator/lab/arithmetic.md) concern Stanford narrow, three-cloud and tungsten-source phase. The subsequent private-register extension is study-local.

## Reproduction

The project uses the named scheduled studies above. For independent reproduction from the root of a separate public checkout use the [project environment](../../../../rip_queue/requirements.lock) and the following equivalent calculation. Keep the saved reductions in place as inputs. Compare numerical records separately from scheduling and host metadata. Floating comparisons accommodate numerical libraries in the spectral check. The combinatorial pass decisions use exact integers or rationals.

```sh
python3 - <<'PY'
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
        assert math.isclose(x,y,abs_tol=2e-12,rel_tol=0), (x,y)
    else:
        assert x==y, (x,y)

base = Path("foundations/agency/uncertainty/swap")
for name in ("cross","late","cycle","alignment","orbitshift","quiz","wheels"):
    saved = json.loads((base/(name+".json")).read_bytes())
    for path,digest in saved["sources"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==digest, path
    mod = import_module("foundations.agency.uncertainty.swap."+name+"_study")
    rows = json.loads(json.dumps({k:mod.evaluate(k) for k in mod.PARTS}))
    audit = json.loads(json.dumps(mod.review(rows)))
    assert not audit["flags"] and all(not row["flags"] for row in rows.values())
    compare(rows,saved["results"])
    compare(audit,saved["audit"])
    print(name,audit["tests"])
PY
```
