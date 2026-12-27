# Reproducing the repair-memory experiment

[Study](README.md) · [Physical assumptions](inventory.json) · [Earlier reference](../courier/reference.md) · [Parallel repair programme](../../../../quantum/energy_exchange/assembly/memory/transfer/repair/runs.md) · [Scheduled studies](../../../../rip_queue/studies/)

The previous agency-reference and repair-witness reductions matched their issued summaries before the experiment. The forecasts below were published on 27 December 2026 UTC. Each successive plan could use earlier evidence. The operation that compresses the memory by QR was a refinement after seeing a precision problem. Working pins refer to the research checkout. The public tree carries the inputs, tests, recipes and summaries separately.

| Prior plan and public receipt | Scheduled study | Working pin | Jobs | Summary |
|---|---|---|---:|---|
| [Protocol](protocol.md) · [10:59:21](plan-push.json) | agency-repairs | `099c1f5d` | 170 | [Prior controls](baseline.json) |
| Same | architecture-review | `099c1f5d` | 11 | [Shared regression](regression.json) |
| Same | agency-addresses | `e3064751` | 59 | [Physical amplitudes](local.json) |
| Same | agency-transcript | `70e14be1` | 66 | [Paths](history.json) |
| [Two partners](pair-plan.md) · [11:04:00](pair-plan-push.json) | agency-parityread | `a03676cb` | 87 | [Dense checks](readout.json) |
| Same | agency-partners | `ea4331d7` | 28 | [First comparison failed](decode-first.json) |
| Same | agency-partners | `e4f8f0d7` | 28 | [Corrected delivery](decode.json) |
| [Weak faults](scope-plan.md) · [11:08:16](scope-plan-push.json) | agency-weakread | `177b2197` | 49 | [Joint measurement](scope.json) |
| Same | agency-samplecost | `74c4dc74` | 21 | [Trial bounds](trials.json) |
| Refinement | agency-fold | `a5351a7d` | 50 | [Sequential memory](compress.json) |
| [Correlated signs](polarity-plan.md) · [11:15:53](polarity-plan-push.json) | agency-polarity | `2921e0b8` | 172 | [Group assignments](polarity.json) |
| [Any subset](access-plan.md) · [11:20:29](access-plan-push.json) | agency-extra | `53a35deb` | 83 | [Exact supply boundary](access.json) |

All 824 jobs completed on scheduler attempt one. Brain ran 168, D1 ran 315 and D2 ran 341. Verdicts comprise 816 diagnostics, one pass and seven gaps including dependent reviews. All ten current study summaries have empty flags. No new empirical credit or shared assumption removal.

## Evidence and retained failures

* Replayed 36 block, 40 flight, 37 segment, 19 schedule, 25 store and 11 witness rows. The largest numerical change was below $1.65\times10^{-15}$. Seven prior courier tests passed. The local experiment checked 42 ordered rail pairs and 15 common rotations. The amplitude reading checked 372 altered or omitted contacts. Largest discrepancy below $9\times10^{-13}$.
* **Two gaps** came from `reverse-copy` and its first review. The early read operated on unloaded receiving slots and used the Z transfer half instead of the full X copy. Bell return therefore stayed one. Load the slots, copy X, restore the slots and independently require unit correlation of the escaped marker with reference X. The corrected Bell return is one half. In a separate copy of the public tree apply `git apply --unidiff-zero foundations/agency/uncertainty/witness/unloaded.patch` to reconstruct the failed inputs. [Historical patch](unloaded.patch). Use the original summary and expect the flags. All 171 original source digests were checked after reconstruction.
* The [weak comparison](weak.md) retained its small spurious signal at zero. The first calculation passed its absolute tolerance but could not resolve effects near $10^{-8}$. The second used amplitude matrices directly and changed the incoming basis order. Its largest residual was below $4.9\times10^{-13}$. No extremely small contrast estimate is treated as an exact impossibility proof.
* All 16 path subsets under ten sign laws were checked by binary elimination. The first five meetings separately used 1,024 explicit branches for each law. The match to a normalized projector included trace, uniform diagonal and purity. For each of five access budgets on every subset the second search enumerated 256 tail products, carried out separate reference and output comparisons, and removed one supply bit. All three nontrivial products at every first exposed size were checked by dense contraction, including dephasing. Both final studies had maximum residual below $7.7\times10^{-13}$.
* **Five gaps** belong to both shared measurement jobs, both priority comparisons and their review. The [shared replay](regression.json) had 1,070 simulator tests and 140 linked tests, 42 archive verifications and three fresh study calculations, with eight open study flags. Both preparations kept 261 cases and 9,284 observations with 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. Both matched 258 historical digests. The stage-survival hash differs from the [previous run](../../regression.json) and matches the [previously diagnosed split arithmetic](../../../../simulator/lab/phase-replay.json). Keep [Stanford narrow, three-cloud and tungsten-source](../../../../simulator/lab/arithmetic.md) visible. No measurement route changed. Later studies extend this laboratory only.

## Replay

On project nodes submit the studies above through the scheduler. For an independent checkout use the [project environment](../../../../rip_queue/requirements.lock) and run from the project root. Keep the saved reductions in place as inputs. This snippet checks the current agency studies. The shared review has its [own procedure](../../../../simulator/lab/README.md). Numerical libraries can differ near a zero eigenvalue. The float allowance below concerns reproduction across installations. Internal comparisons and discrete tests have their own thresholds.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 - <<'PY'
from importlib import import_module
from pathlib import Path
import hashlib, json, math

def check(x,y,tol):
    if isinstance(y,dict):
        assert x.keys()==y.keys()
        for k in y:
            check(x[k],y[k],tol)
    elif isinstance(y,list):
        assert len(x)==len(y)
        for a,b in zip(x,y):
            check(a,b,tol)
    elif isinstance(y,float):
        assert math.isclose(x,y,abs_tol=tol,rel_tol=0), (x,y)
    else:
        assert x==y, (x,y)

base = Path("foundations/agency/uncertainty/witness")
for name in ("baseline","local","history","readout","decode","scope",
             "trials","compress","polarity","access"):
    saved = json.loads((base/(name+".json")).read_bytes())
    for path,digest in saved["sources"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==digest, path
    mod = import_module("foundations.agency.uncertainty.witness."+name+"_study")
    rows = json.loads(json.dumps({k:mod.evaluate(k) for k in mod.PARTS}))
    audit = json.loads(json.dumps(mod.review(rows)))
    assert not audit["flags"] and all(not row["flags"] for row in rows.values())
    for key,value in (("results",rows),("audit",audit)):
        check(value,saved[key],1e-6 if name in ("scope","compress") else 1e-9)
    print(name,audit["tests"])
PY
```
