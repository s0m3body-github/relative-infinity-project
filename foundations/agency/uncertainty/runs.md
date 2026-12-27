# Reproducing the uncertainty experiments

[Study](README.md) · [Assumptions](inventory.json) · [Prior controls](../recognition/runs.md)

27 December 2026 UTC. The [first plan](protocol.md) reached main at [06:44:08](plan-push.json). The [action plan](action-plan.md) followed at [06:47:03](action-plan-push.json), the [Delft comparison](delft-plan.md) at [06:56:43](delft-plan-push.json) and the [one-region experiment](patch-plan.md) at [07:00:40](patch-plan-push.json). Delft is retrospective. The [audit](audit-plan.md), [address](construction-plan.md), [transport](traffic-plan.md) and [tag](mark-plan.md) extensions were recorded in working main before their respective implementations at `3c8da505`, `905d064a`, `cd0e799b` and `3938ed93`. Those four extensions are internal predictions, released with results. The order of plans and trials provides provenance, without independent review.

## Scheduled evidence

| Study | Working revision | Jobs including reduction | Evidence |
|---|---|---:|---|
| agency-recurrence | `5fc150a5` | 49 | [Closed process](recurrence.json) |
| agency-cones | `348a23f2` | 84 | [Imperfect preparations](cone.json) |
| agency-questions, strict | `3b9b8380` | 92 | [Three earlier rows flagged](issued/questions.json) |
| architecture-review | `3b9b8380` | 11 | [Same summary as earlier baseline](../regression.json) |
| agency-questions, audited | `4d123fe1` | 92 | [Feedback and terminal readout](action.json) |
| agency-delft | `45145f6f` | 30 | [Measured selections and ideal comparison](delft.json) |
| agency-patch | `4d3cfd38` | 105 | [One region, exact counts and fitted tables](patch.json) |
| agency-traffic | `64b322a2` | 62 | [Fixed transport and adverse paths](traffic.json) |
| agency-mark | `8a4efc06` | 81 | [Local tagging](mark.json) |

All 606 jobs completed on their first attempt. Brain took 102, D1 took 259 and D2 took 245. There were 596 diagnostic verdicts, one pass and nine gaps. Four gaps belong to the initial strict replay, five to the shared review. Completed jobs include scientific failures. Seven final study reductions have empty flags. Each study archives input digests, pinned source files, returned rows and a separate review. No fresh evidence of native randomness or change in experimental credit follows.

## What was challenged

1. **[One record](record.md).** Four tests. Generate every binary-labelled autonomous transition map through five states, including all reversible maps separately. Compare against all words through length 16 (131,070 words), a suffix recognizer through template length eight, and exact counts and bounds through $K=1024,m=17$. Keep the transient, external clock and single erroneous read.
2. **[Two records](paired.md).** Three tests. Exhaust 1,118,806 discrepancy patterns through width eight. Compare minimum initial differences by subset enumeration, a sorted interval calculation, a moving observer and forward deterministic witnesses. A separate local wave tests incoming boundary differences, unreported inputs and 993 single-site perturbations. Compare exact distributions and bounds through width 128.
3. **[Which questions?](action-plan.md)** The [first scorer](issued/action_study.py.txt) ran 27 tests and required exact JSON equality on older results. It flagged `1-mix1`, `1-mix2` and `2-mix2` in the earlier returns. The [second scorer](audit.py) ran with 29 tests, preserved the previous 58 non-test, non-replay rows on their original fields, and re-evaluated 99 return, 48 tracking, 99 ring and 36 extent rows. The only changes were floating entropy values, at most $2.23\times10^{-16}$ bits apart. The prior protocol permits $10^{-12}$ absolute error there. All 45 mixture rows were compared with a 60-digit evaluation from the exact symmetric binary response. The expected conditional information about the word is zero. Keep both versions. All integer counts and decisions agree. The new comparison covers 4,096 targets, 3,665 small direct patterns and the prior decision controls.
4. **[Delft](delft.md).** Four tests including the existing event-selection and local-table checks. All 18 variants replayed from records, with absolute tolerance $10^{-12}$ for the archived floating results. All trial counts, settings, accepted row identifiers in the new output and transfer comparisons are available. The separate idealized model enumerated 549,920 pairs of short setting and instruction strings. The physical experiment did not measure the model's information cost.
5. **[One region](region.md).** Five tests. Enumerate 1,118,806 small protected histories, intersect compatible rule sets independently and compare local collection. Count across all initial rows and tables through width 16. Check three different deterministic displays, external traffic, read error and one hidden bit. Seven tests in the transport follow-up, including the earlier table suite. Check the same small histories with moving queues. Wider checks through 1,024 use selected inputs with and without exterior signals. Erasing a stored bit and breaking phase progression each lose a later output.
6. **[Intervention](mark.md).** Four tests, 1,118,720 small preloads with four contact laws. Exhaust the independent delivery noise and replay controls through width six. The wide checks use one adverse preparation per size to test delivery and deadline. The statistical claim uses the analytical conditional law.
7. **Shared controls.** 1,070 simulator tests and 140 associated tests. The 45 registered comparisons retain 42 archive verifications, three fresh calculations and eight outstanding flag sets. Both preparations replayed 261 cases and 9,284 observations with 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. Stage survival matched all digests. Ideal matched 258, with the earlier Stanford narrow, three-cloud and tungsten-source [phase variants](../../../simulator/lab/arithmetic.md). The two measurement runs, two priority runs and joint review retain gap verdicts. The shared review preceded the later study-local experiments. No shared implementation or measurement route changed.

## Reproduction

Use the [study definitions](../../../rip_queue/studies/) with the shared scheduler. For independent reproduction in the [project environment](../../../rip_queue/requirements.lock) the following is the equivalent calculation from the root of the public tree. Retain all issued JSON inputs. The action audit preserves floating deltas that can vary across machines. The two action runs originally pinned an empty metadata response from GitHub. Its [zero-byte snapshot](issued/empty-receipt.txt) preserves that digest. The restored [event receipt](action-plan-push.json) was retrieved later for the same public commit. It never entered a calculation.

```sh
python3 - <<'PY'
from importlib import import_module
from pathlib import Path
import json
import math

def compare(x, y):
    if isinstance(y, dict):
        assert x.keys() == y.keys()
        for key in y:
            compare(x[key], y[key])
    elif isinstance(y, list):
        assert len(x) == len(y)
        for a,b in zip(x,y):
            compare(a,b)
    elif isinstance(y, float):
        assert math.isclose(x,y,abs_tol=1e-12,rel_tol=0)
    else:
        assert x == y, (x,y)

base = Path("foundations/agency/uncertainty")
for name in ("recurrence","cone","action","delft","patch","traffic","mark"):
    mod = import_module("foundations.agency.uncertainty."+name+"_study")
    saved = json.loads((base/(name+".json")).read_bytes())
    rows = json.loads(json.dumps({k:mod.evaluate(k) for k in mod.PARTS}))
    audit = json.loads(json.dumps(mod.review(rows)))
    assert not audit["flags"] and all(not row["flags"] for row in rows.values())
    if name == "action":
        for block in (rows,saved["results"]):
            for k,v in block.items():
                if k.startswith("prior-"):
                    v.pop("deltas")
        for result in (audit,saved["audit"]):
            result.pop("deltas")
    compare(rows,saved["results"])
    compare(audit,saved["audit"])
    print(name,audit["tests"])
PY
```

To reproduce the first comparison use the issued source snapshot at `action_study.py` in a disposable copy. The exact set of strict entropy differences can vary with arithmetic. Preserve the failures at the issued revision. The common architecture verification has its own [reproduction guide](../../../simulator/lab/README.md).
