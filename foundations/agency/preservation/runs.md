# Evidence and reproduction

[Findings](README.md) · [Derivation](math.md) · [Inventory](inventory.json)

## Order of work

29 December 2026 UTC. First collected the [eight preceding diagnosis reductions](../diagnosis/runs.md) and matched their archived summaries byte for byte. Each of the following public registrations preceded its own test. Later questions and selected examples used the earlier results.

| Registration | Working pin | Archive | Jobs | Scope |
|---|---|---|---:|---|
| [Orientation](https://github.com/s0m3body-github/relative-infinity-project/commit/e442026b3f00ec3c6e5ac9b5a33c4f35427df83c) | 460dd93a | [keepsign](keepsign.json) | 29 | [27 pairs](protocol.md), sign reversal, independent polarity, preset contacts, all first responses |
| [Roles](https://github.com/s0m3body-github/relative-infinity-project/commit/35e205777b7fbe0cadf4a3dda2b5d1565651f280) | dae10d01 | [keeproles](keeproles.json) | 29 | [27 pairs](roles-plan.md), 256 words per controller, identical randomized programs and both individual restrictions |
| [Body](https://github.com/s0m3body-github/relative-infinity-project/commit/35e205777b7fbe0cadf4a3dda2b5d1565651f280) | 23bc8017 | [keepbody](keepbody.json) | 130 | [Two supplies](body-plan.md), all 64 endowments, 327 programs per sign and both wirings |
| [Custody](https://github.com/s0m3body-github/relative-infinity-project/commit/99590332dd5bd53776fb8165303f772ae7b621a0) | 7bf26710 | [keepcustody](keepcustody.json) | 130 | [Both backup preparations](custody-plan.md), adaptive and fixed checks, one failed assertion |
| [Ties](https://github.com/s0m3body-github/relative-infinity-project/commit/886b44003fe9a3f98375ce0ec218004a1780a3f2) | cafa0490 | [keepties](keepties.json) | 130 | [Original routes](ties-plan.md), joint sign replay, all optimal survival intervals, positive energy and prior envelopes |
| [Deployment](https://github.com/s0m3body-github/relative-infinity-project/commit/9076e880ef596e0b17ceec7af4fb3f03b9aebbfd) | 40c1aa96 | [keepswitch](keepswitch.json) | 130 | [Hidden reset](reset-plan.md), 7,168 decisions, forward pilot tapes at both endpoints, moved slot |

The 578 completed entries include six test jobs and six dependent reductions. Two entries carry the same failed prediction, the custody test and its review. Counts include repeated controls. They measure computation, with no external replication implied. Fractions determine all choices. Summary decimals are for display.

## Reading the evidence

In the orientation and role archives a0 is the primary case. Constant plus parity is optimal with the second program fixed in all 27 settings. The unrestricted pair always beats two individually optimal encoders. Requiring just one encoder to be individually optimal costs accuracy in one setting. The two tables in a0 take symbols in C, M, J, D order. The initial state is zero. Start the next layer on each contact.

In keepbody the three digits give pulse size, initial energy and maintenance. Compare joint, energy, maintenance, mute and replay at 646. The selected live-only optimum has equal survival on each sign across the grid. Other optima may tie. A separate endpoint observing silence changes the problem. Its selected policy has unequal survival in 34 and 22 settings respectively at pulses three and six.

In the last three archives f means a fully supplied backup and m means a matched backup. The digits are A's reserves. Each row covers $H=1$ through six at $p=1/2$ and $H=3$ at every eighth from zero to one. The duplicate middle point counts once, giving 14 cases per preparation. Control trees list the mismatch branch first and the match branch second. Keepcustody uses one deterministic choice among ties. Its per-contact redraw control changes the pilot history. Keepswitch preserves that history exactly and allows a change only on deployment.

### Failed prediction

At f28, one round, prior 1/2, the [original test](issued/test_custody.py.txt) expected a terminal send to be selected. The controller returned keep. A pulse can rescue the original even with one energy left. Both routes give contrast 1/2, with personal survival zero on send and 1/2 on keep. The strict comparison was wrong. The implementation and earlier archive remain intact. The [replacement regression](test_custody.py) tests both records at the tie and the strict choices on either side. The [second calculation](ties.py) also propagated the actual sign comparison and the independent replacement for every original policy. All original numerical scores lay within the new checks.

### Persistence limits

In the table, each contract has 1,792 settings. Strict means checking helps under permanence. The three survival columns concern all persistent score maximizers among those strict cases. A positive cut means that for a whole interval above zero persistence no early test can beat skipping. Hurt counts where the particular frozen optimum from the switch search does worse at reset than skipping. Partial or full counts strict improvements over skipping with a single deployed test. Full requires equality to the four-slot optimum.

| Contract | Strict | Gain | Loss | Overlap | Positive cut | Hurt | Partial or full | Full |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| allow0, terminal send | 384 | 0 | 384 | 0 | 368 | 373 | 311 | 89 |
| allow1, terminal send and copies | 366 | 233 | 51 | 82 | 355 | 355 | 366 | 366 |
| safe0, positive energy | 307 | 0 | 273 | 34 | 302 | 307 | 246 | 67 |
| safe1, positive energy and copies | 301 | 233 | 46 | 22 | 301 | 301 | 301 | 301 |

The switch archive stores individual trees on strict cases. In f54, safe1, reading the three-round entries gives the following retained contrasts. Multiply each by the diagnostic excess and add the fallback half to get a conditional success probability. Apply both qualification factors to the excess for birth scores.

| Prior | No check | Frozen rule after reset | Permanent link | One deployed pilot, every persistence |
|---|---:|---:|---:|---:|
| 1/8 | 279/1024 | 4203981/16777216 | 291941/1048576 | 291941/1048576 |
| 1/2 | 111269/262144 | 405231/1048576 | 117989/262144 | 117989/262144 |

## Reproduction

In an independent checkout of this issue or inside a scheduled job, use standard Python at the repository root. This checks the recorded source hashes and regenerates the numerical rows and audits. The issued custody test is archived separately. The replay below runs the corrected tests on that arm, retaining the original failure report only as metadata for its original review. To reproduce the actual failed assertion in a disposable checkout, substitute the issued text for test_custody.py there and run the test_terminal_send method in that module.

~~~python
import hashlib, importlib, json
from pathlib import Path

root = Path("foundations/agency/preservation")
for name, module in (("keepsign", "line"), ("keeproles", "roles"),
                     ("keepbody", "reserve"), ("keepcustody", "custody"),
                     ("keepties", "ties"), ("keepswitch", "switch")):
    exp = importlib.import_module("foundations.agency.preservation." + module + "_study")
    saved = json.loads((root / (name + ".json")).read_text())
    issued = name == "keepcustody"
    for path, digest in saved["sources"].items():
        src = Path(path)
        if issued and src == root / "test_custody.py":
            src = root / "issued/test_custody.py.txt"
        assert hashlib.sha256(src.read_bytes()).hexdigest() == digest
    rows = {k: exp.evaluate(k) for k in ["tests", *exp.PARTS]}
    assert not rows["tests"]["flags"]
    if issued:
        assert saved["flags"]["tests"][0][0].endswith(".test_terminal_send")
        rows["tests"] = saved["results"]["tests"]
    else:
        assert not saved["flags"]
    assert json.loads(json.dumps(rows)) == saved["results"]
    assert json.loads(json.dumps(exp.review(rows))) == saved["audit"]
    print(name, "matched")
~~~

The input lists describe the files pinned by each study. Use the complete checkout for transitive imports. The six scheduler studies have the archive names prefixed with agency-. Each schedules the corresponding grid plus a test job, then requires all trial results before reduction.
