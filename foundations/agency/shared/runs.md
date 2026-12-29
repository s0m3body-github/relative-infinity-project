# Reproduce the joint-event and cluster comparisons

29 December 2026 UTC · [Overview](README.md) · [Assumptions](inventory.json) · [Earlier cluster proof](../../present/answers/README.md)

The [law and counting tests](https://github.com/s0m3body-github/relative-infinity-project/commit/b07363b6), [physical probe challenge](https://github.com/s0m3body-github/relative-infinity-project/commit/19d7b117) and [cluster continuation](https://github.com/s0m3body-github/relative-infinity-project/commit/7d4cd5a6) preceded their corresponding runs. These are exact checks of models. They carry no new measurement credit, priority claim or external sign-off.

| Study | Source | Evidence | What to challenge |
|---|---|---|---|
| agency-jointscale | [Pair calculation](budget_study.py) | [34 jobs](jointscale.json) | 47,905 laws, earlier binary controls and the rejected stationary root |
| agency-jointword | [Joint refinements](word_study.py) | [34 jobs](jointword.json) | All nonempty uniform four-bit supports, all orders, ticket and duplicate controls |
| agency-jointarms | [Receiver census](arms_study.py) | [34 jobs](jointarms.json) | All 16,384 aligned gates and the 166 monotone ones |
| agency-jointprobe | [Controller](probe_study.py) | [44 jobs](jointprobe.json) | Every even size from 2 to 12, unused masks, omitted reference, reused bit and corrupted response |
| agency-jointrecords | [Station comparison](../../present/answers/records_study.py) | [34 jobs](../../present/answers/jointrecords.json) | Three mechanisms at two visibilities, all orders, switched trials, alternate coupling and reference disclosure |

The final five reductions had empty flags. Each includes its own tests in the job count. The first pair sweep rejected the proposed maximum. [The counterexample and correction](math.md#sharp-largest-discrepancy-for-any-pair) remain explicit. A first version of the station comparison reproduced the results before consolidation. The consolidated study calls the [original cluster implementation](../../present/answers/cluster.py) for mixture weights, private responses and the target. It preserved all 32 earlier rows apart from the added disclosure and alternate-coupling fields. Its 14 tests include both predecessor suites. The implementations share inputs and code.

## Independent replay

From the repository root use Python 3.11 or later with NumPy and SciPy for the earlier station tests. The other four studies need only the standard library. The following replay verifies the source digests, regenerates every trial and compares the full scientific reductions. Scheduler receipts and machine configuration are excluded. Results in the station table written as pairs $[a,b]$ mean $a+b\sqrt 2$.

~~~sh
python3 - <<'PY'
import hashlib, json
from pathlib import Path
from foundations.agency.shared import budget_study, word_study, arms_study, probe_study
from foundations.present.answers import records_study

for name, study in [
    ("jointscale", budget_study), ("jointword", word_study),
    ("jointarms", arms_study), ("jointprobe", probe_study),
    ("jointrecords", records_study)
]:
    archive = Path(study.__file__).with_name(name + ".json")
    saved = json.loads(archive.read_text())
    for path, digest in saved["sources"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest, path
    rows = {k: study.evaluate(k) for k in ["tests", *study.PARTS]}
    assert json.loads(json.dumps(rows)) == saved["results"], name
    assert json.loads(json.dumps(study.review(rows))) == saved["audit"], name
    assert not saved["flags"]
    print(name, "matched")
PY
~~~

For just the two predecessor checks use the [station commands](../../present/answers/README.md#reproduce). The [separate signal proof](../../../repo/publication/diligence/papers/bancal.md#reproduce-the-comparison) has its own measurement restrictions and solvers.
