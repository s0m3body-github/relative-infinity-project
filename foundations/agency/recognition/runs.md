# Evidence for recognition and acquired boundaries

[Study](README.md) · [Dependencies](inventory.json) · [Earlier regulation evidence](../regulation/runs.md)

The supplied review proposed the two-terminal counterexample, information identities and whole-word copying predictions. The initial [plan](protocol.md) reached the public repository at [06:13:04 UTC](plan-push.json) on 27 December 2026. The [tracking](tracking-plan.md) and [ring](ring-plan.md) plans followed the first terminal calculations at [06:15:34 UTC](extensions-push.json). The [local size plan](extent-plan.md) followed the formation results at [06:21:41 UTC](extent-push.json). The timestamp receipts record order. The work is a model investigation, without independent empirical calibration.

| Scheduled study | Working revision | Scheduled jobs | Evidence |
|---|---|---:|---|
| agency-recognition | `7391f680` | 101 | [Raw and joint information](returns.json) |
| agency-tracking | `f3104bdb` | 50 | [Tracking and source costs](tracking.json) |
| agency-ring | `0aa6ffdc` | 101 | [Acquired contacts and damage](ring.json) |
| architecture-review | `0aa6ffdc` | 11 | [Shared comparisons](regression.json) |
| agency-extent (first) | `8a964bae` | 38 | [Blocked, example error](issued/extent-error.txt) |
| agency-extent | `9d34e0f8` | 38 | [Local size and periodicity](extent.json) |

## Checks and adverse records

1. **Return.** Eight tests including the existing local wire suite. Nine widths including zero and eleven source laws give 99 trial rows. Integer likelihoods count the two orientations and the fair tie before any entropy calculation. The line uses four to ten ticks and parallel binary lanes. The connected and disconnected cases retain identical ordinary statistics with opposite results for the post-storage intervention.
2. **Tracking.** Seven tests including the previous action checks. Eight caps and six imitation processes. The previous terminal results are checked directly against the reset cases for no, half and complete copying. The comparator and gate run for both prior decisions and both orientations, with a second decomposition of each parity word. Actual schedules are supplied only to the exterior. Keep the known-zero, correlated-pair, previous-word and memory-reset controls.
3. **Formation.** Four tests, exhaustive preparations at sizes 4, 6 and 8, and 96 combinations of size, width and control. Each finite run uses 4096 lanes for 32 epochs, sharing candidate draws across the matched controls. The NumPy generator is initialized by 27122026 and size. Results store counts, component histograms and paired damage comparisons. The generator is a reproducible representation of the stipulated distributions. Rotations, reflections, scalar updates, copied inputs, independent payload propagation and endpoint masks are checked. Permanent survival and eventual stabilization have separate analytical arguments.
4. **Internal readout.** In the [first revision](https://github.com/s0m3body-github/relative-infinity-project/commit/d7b8457a2097af30934a364a03963dad0702891e), the tests and twelve intact-ring jobs completed but the 24 formed-network cases failed when recording a named stage in a list. The reduction was blocked. The [original code](issued/extent.py.txt), [tests](issued/test_extent.py.txt) and [trace](issued/extent-error.txt) preserve this failure. The corrected dictionary and restored-network test leave the physical readout unchanged. The second version passed eight tests, checked all binary launch patterns at lengths 3 to 14 and regenerated the epoch-16 summaries for all 24 selected formation cases before reading the size. It kept periodic counterexamples, short observation failures, counterfeit carriers and complete copying.
5. **Shared review.** At the formation revision, 1070 simulator tests and 140 associated tests ran. The later instrument is study-local. The 45 registered comparisons retain 42 archive verifications, three fresh calculations and eight adverse flag sets. Both preparations retain 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only cases over 9284 observations, with 52 open targets per preparation. Both matched 258 of 261 historical case digests. The three changes in each were Stanford narrow, three-cloud and tungsten-source phase. Both complete report hashes match documented [arithmetic variants](../../../simulator/lab/phase-replay.json) discussed in the [arithmetic investigation](../../../simulator/lab/arithmetic.md). The [preceding run](../regulation/regression.json) matched all 261. Keep the two measurement gaps, two priority gaps and the review gap in this run.

Each accepted recognition study has an empty flag set in its final reduction. The controls deliberately include failures of recognition, growth and identifiability. No shared evolution law, measurement route, historical score or experimental credit changed.

## Reproduction

The project uses the [shared scheduler definitions](../../../rip_queue/studies/) on Brain, D1 and D2. For independent reproduction from the repository root in the [project environment](../../../rip_queue/requirements.lock), the following runs the same parts and reductions. The library version and generator matter for the saved sample counts. Use the fixed issued records as inputs throughout, including when replaying the later studies. Only floating entropy evaluations permit an absolute tolerance. The counts, scores written as fractions and pass decisions must match.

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
        assert math.isclose(a, b, rel_tol=0, abs_tol=1e-12)
    else:
        assert a == b, (a, b)

base = Path("foundations/agency/recognition")
for name in ("return", "tracking", "ring", "extent"):
    mod = import_module("foundations.agency.recognition." + name + "_study")
    saved = json.loads((base / ("returns.json" if name == "return" else name + ".json")).read_bytes())
    rows = {k: mod.evaluate(k) for k in mod.PARTS}
    audit = mod.review(rows)
    assert not audit["flags"] and all(not row["flags"] for row in rows.values())
    compare(json.loads(json.dumps(rows)), saved["results"])
    compare(json.loads(json.dumps(audit)), saved["audit"])
    print(name, audit["tests"])
PY
```

For offline reproduction of the rejected version, substitute the two issued source snapshots at their original filenames in a disposable copy. The first formed-network calculation should fail while writing stage zero.
