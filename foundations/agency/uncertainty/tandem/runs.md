# Evidence for using both components of the returning record

[Study](README.md) · [Assumptions](inventory.json) · [Earlier record](../circulation/runs.md) · [Scheduled studies](../../../../rip_queue/studies/)

## Inputs and sequence

Before starting we fetched the previous site correction, rescaled bounds, game, delivery and learning reductions again. All five matched the archived results byte for byte. Public plan receipts below are dated 27 December 2026 UTC. Later questions could use earlier evidence. The two-bit relay forecast followed the two-channel design during the companion run. The terminal rank correction followed a failed forecast. The working pins identify scheduled revisions. The public reproduction inputs are the source files and their digests.

| Forecast and UTC receipt | Study | Working pin | Entries | Results |
|---|---|---|---:|---|
| [First protocol](protocol.md) · [20:11:36](plan-push.json) | agency-returncheck | `5f507021` | 93 | [Earlier controls](parent.json) |
| Same | architecture-review | `5f507021` | 11 | [Regression](regression.json) |
| Same | agency-companion | `e1de7839` | 92 | [Control and mark evolution](pair.json) |
| [Relay](bridge-plan.md) · [20:14:26](bridge-plan-push.json) | agency-shortlink | `6a72d1e2` | 102 | [Separate-flight test including rank miss](bridge.json) |
| First protocol | agency-sideband | `cbd46687` | 176 | [Site and delivery checks](route.json) |
| [Cut](cost-plan.md) · [20:18:09](cost-plan-push.json) | agency-railcost | `733d44eb` | 67 | [All small cuts and coherent dimension](cost.json) |
| First protocol | agency-foresight | `547bdea5` | 19 | [Simultaneous calibration](learn.json) |
| [Hidden switch](choice-plan.md) · [20:21:27](choice-plan-push.json) | agency-tryfirst | `4dcec306` | 87 | [Learning from target motion](choice.json) |
| [Sector cost](sectors-plan.md) · [20:24:18](sectors-plan-push.json) | agency-sectors | `5943cff4` | 41 | [Exact support comparisons](sectors.json) |

All 688 scheduled entries completed on attempt one. Brain handled 93, D1 handled 291 and D2 handled 304. Of these 680 were diagnostic, seven returned gaps and one passed. No jobs remain active in these studies.

* The six earlier studies supplied 49, 79, 122, 82, 100 and 96 fresh comparisons. The maximum numerical change was below $2.23\times10^{-16}$. Independently scaling the old integer denominators retained the seven negative margins at 26 through 32 and verified all corrected long-horizon signs.
* The [shared review](../../../../simulator/lab/README.md) matched the earlier public regression after sorting keys. Two preparation replays, two priority checks and their reduction retained five gaps. There were 1,070 simulator and 140 linked tests, 42 archive verifications, three fresh calculations and eight open flags. Each preparation kept 261 cases and 9,284 observations with 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. Stage survival matched all 261 digests and ideal matched 258 with the [known arithmetic differences](../../../../simulator/lab/arithmetic.md). No shared routing change.
* The other two gaps are the two-flight rank prediction and its reduction. The original prediction expected rank four. [The actual density comparison](bridge.json) gave zero difference and rank two. The [corrected interpretation](memory.md) holds on all ten cuts of two through five flights at four visibility settings. We preserved both predictions and both implementations.
* The 90 companion cases gave maximum discrepancy below $3.78\times10^{-15}$ with the prewritten comparison below $1.45\times10^{-15}$. Keep the reversed interaction, renewal, echo and escaped copy. The relay and tilted player trials had maximum residual below $2.23\times10^{-15}$. The 90 site checks and 84 route cases retained both travel paths, signal errors, extra latency, missing signs and speed 1.8. The largest numerical discrepancy was below $5.78\times10^{-15}$.
* Joint learning covers every horizon 1 through 16 and also 20. The switch comparison covers persistence through 32 and selected longer horizons through 256, alternation through 24 and 25 change probabilities at horizon eight. Backward exact decisions and separate forward scores differed by less than $5.0\times10^{-15}$ and $1.12\times10^{-16}$ respectively. These are arithmetic cross-checks of a supplied program.
* The sector calculation exhausts all subsets of the six edges and four triangles and verifies rational constructions on 257 grid values, 16 physical mark depths and both sides of five dyadically bracketed boundaries. The [proof](memory.md) treats the continuous intervals. The search concerns a single interface and exact reproduction of the complete state.

## Independent reproduction

On project nodes use the named studies and their dependent reviews. Elsewhere use the [project environment](../../../../rip_queue/requirements.lock) at this revision from its root. To reproduce the new calculations and the retained rank miss run the following. The full simulator review has its own instructions.

```sh
python3 - <<'PY'
from importlib import import_module
import json
base = "foundations.agency.uncertainty.tandem."
for name in ("parent","pair","bridge","route","cost","learn","choice","sectors"):
    m = import_module(base + name + "_study")
    rows = json.loads(json.dumps({key:m.evaluate(key) for key in m.PARTS}))
    report = m.review(rows)
    expected = ["s2"] if name=="bridge" else []
    assert sorted(report["flags"]) == expected
    assert sorted(k for k,v in rows.items() if v["flags"]) == expected
    if name=="bridge":
        assert rows["s2"]["rank"]==2 and rows["s2"]["error"]<1e-10
    print(name, report.get("tests"), report.get("worst"), report["flags"])
PY
```

The scripts under `*_study.py` are the same entry points that generated the named results. The archived reports contain file digests under `sources`. Reproducing model expectations is separate from specialist scrutiny or an experimental demonstration.
