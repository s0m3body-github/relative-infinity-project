# Reproducing the return, readout and feedback comparisons

[Question](README.md) · [Derivation](records.md) · [Controller](play.md) · [Assumptions](inventory.json) · [Earlier tests](../integrate/runs.md) · [Study definitions](../../../../rip_queue/studies/)

## Registration and collection

On 27 December 2026 UTC we retrieved the previous agency-certifycuts, agency-requests, agency-kinetic and agency-risks reductions before the new runs. All four matched the saved files byte for byte. The linked public receipts precede each new set of comparisons. Later plans had access to earlier scores. The working pins below identify scheduled revisions. The public reproduction inputs are the selected sources and file hashes in this directory.

| Public forecast and UTC receipt | Study | Working pin | Entries | Result |
|---|---|---|---:|---|
| [Return](protocol.md) · [19:07:14](plan-push.json) | agency-counterchecks | `b48d8bdc` | 106 | [Original controls and failed extension](prior.json) |
| Same | architecture-review | `b48d8bdc` | 11 | [Regression](regression.json) |
| Same | agency-maskreturn | `d889d10c` | 50 | [Density operators](flight.json) |
| Same | agency-sitelimit | `b094abb2` | 80 | [Failed first test](local-first.json) |
| Identity correction | agency-sitelimit | `72726725` | 80 | [Site restrictions](local.json) |
| Search refinement | agency-volumes | `3384baf5` | 26 | [Exact inequalities](scale.json) |
| [Game](play-plan.md) · [19:13:32](play-plan-push.json) | agency-released | `3a42c526` | 123 | [Pointer tables](game.json) |
| Same | agency-trustgate | `870ff645` | 83 | [Training and damage](policy.json) |
| [Delivery](target-plan.md) · [19:17:15](target-plan-push.json) | agency-playout | `62a27582` | 101 | [Control and launch](target.json) |
| [Service](service-plan.md) · [19:19:55](service-plan-push.json) | agency-teacher | `c6a5f562` | 97 | [Costs and feedback](service.json) |

All 757 scheduled entries were checked at attempt one. Brain handled 67, D1 handled 337, D2 handled 352 and one dependent review was blocked before assignment. Of 678 completed entries, 663 were diagnostic, 14 had gaps and one passed. There were 78 failed executions plus the blocked review. No jobs remain active in these studies.

## Failures, controls and scope

* The first site test failed on an absent Pauli letter. The eight-site product is identity on the other 82 sites. Using the missing dictionary value as a string membership argument raised a TypeError. The test job recorded one gap, 78 trials crashed and the dependent review could not run. In a disposable checkout use `git apply --unidiff-zero foundations/agency/uncertainty/circulation/idle.patch` to reconstruct both original files. The [traceback](local-first.json) carries the original source hashes. The correction handles identity explicitly and checks the physical supports before the rank test. Both orders were checked through 64 and at 80, 96, 112 and 128 flights. Full sign spectra were computed through ten.
* The previous laboratory, decision, optimum, calibration, motion, sample, receiver and exact studies supplied 24, 51, 17, 17, 101, 22, 58 and 46 comparisons. The largest numerical change was below $1.91\times10^{-15}$. Nonunique solver multipliers were judged by their signs and the attainable classification. Seven new horizons failed the old integer test, accounting for eight gaps including review. All 24 rescaled searches certified their signs in original coordinates. Keep the failed proposals.
* The other five gaps belong to the shared measurement and priority replays and their reduction. The [shared review](../../../../simulator/lab/README.md) kept 1,070 simulator tests and 140 linked tests, 42 archive verifications, three fresh calculations and eight open flags. Each preparation has 261 cases and 9,284 observations with verdicts 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only. Stage survival matched all 261 historical digests on D1. Ideal on D2 matched 258 with the [known arithmetic differences](../../../../simulator/lab/arithmetic.md) on the Stanford narrow, three-cloud and tungsten-source cases. None of the seven interventions gained simplification credit.
* Direct density propagation covered one through four flights, both contact orders, ten visibility pairs and two nonturning controls, with maximum discrepancy below $2.11\times10^{-15}$. The 120 game cases covered eight interaction modes and 15 mark depths. The score and density checks had discrepancies below $1.78\times10^{-15}$. Classical tables and a deliberate early setting copy test the causal restriction.
* The [single-game reduction](target.json) contracted the carrier independently of the earlier density calculation and replayed the calibration rule on every 16-bit history. Maximum discrepancy below $1.14\times10^{-15}$. The [online reduction](service.json) covered horizons 1 through 48, 64, 96, 128, 192 and 256, 30 travel comparisons and twelve contact cases at three step ceilings. The forward and backward checks differed by less than $7.78\times10^{-16}$. These residuals summarize numerical agreement. No experimental uncertainty, novelty or proof of native randomness follows.

## Reproduction on a separate machine

Use the [project environment](../../../../rip_queue/requirements.lock) from this revision's root. Project nodes use the named studies and their reductions. To verify the new long-horizon inequalities from the saved vectors without running an optimizer use the following.

```sh
python3 - <<'PY'
from foundations.agency.uncertainty.circulation import scale
from pathlib import Path
import json
rows = json.loads(Path(scale.__file__).with_suffix(".json").read_bytes())["results"]
for i in range(24):
    r = rows["p"+str(i)]
    assert r["n"] == 25+i%8
    assert scale.verify(r["n"], list(map(int,r["weight"])))["ok"]
PY
```

For the fresh studies, retain the printed comparison of the old search against the new one. Optimizers may return other vectors. The scientific condition is a valid integer proof at every claimed horizon.

```sh
python3 - <<'PY'
from importlib import import_module
import json
base = "foundations.agency.uncertainty.circulation."
for name in ("prior","scale","flight","local","game","policy","target","service"):
    m = import_module(base + name + "_study")
    rows = json.loads(json.dumps({key:m.evaluate(key) for key in m.PARTS}))
    report = m.review(rows)
    print(name, report.get("certified"), report.get("flags"))
    if name == "prior":
        assert set(range(17,26)) <= set(report["certified"])
        assert all(k in {f"n{i}" for i in range(26,33)} for k in report["flags"])
    else:
        assert not report["flags"] and all(not row["flags"] for row in rows.values())
PY
```

The service program consumes the earlier calibration reduction for the amortization comparison. It regenerates the played-game rates from carrier contractions, local pointer probabilities and physical motion. These layers share a calibrated model. Numerical cross-checks within the repository are distinct from independent laboratory or specialist review.
