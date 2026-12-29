# Evidence for self-calibration

29 December 2026 UTC. [Overview](README.md) · [Derivation](math.md) · [Supply bounds](lifetime.md) · [Dependency inventory](inventory.json)

## Order of investigation

* [10:40:35 UTC](https://github.com/s0m3body-github/relative-infinity-project/commit/fa53c34e6c2d3b6e0aec879c5e92a1830616df07) — [Initial plan](protocol.md) after recollecting the [preceding eight studies](../drift/runs.md) and matching each archived reduction. The two opposite purchase gains and the best live spacings were specified before evaluation.
* [10:48:27 UTC](https://github.com/s0m3body-github/relative-infinity-project/commit/bf778eef6edbb047994f56a9b5763a2a6f312074) — [Longer horizon and raw sign](price-plan.md) after the fixed schedules. The perfect gift test failed to rule out payment. The law-given control had exceptions at 24, and granting recent orientation too had earlier exceptions.
* [10:51:13 UTC](https://github.com/s0m3body-github/relative-infinity-project/commit/f5c9078e25d5cb7311e0fef1c144fd89f12ae1ac) — [Reserve rule](reserve-plan.md) after that failed exclusion. The change to odd drains was specified qualitatively. The precise probability grid, longer certificates, sign backup decomposition and continuum regret argument are follow-ups. All studies use the same mathematical supply process except for the declared disturbance. There are no independent laboratory data or priority claims.

## Reductions

The links give exact records. Counts include the unit-test job and dependent review per study. All final scheduler flags were empty. A diagnostic can preserve a failure or an inconclusive bound.

| Study | Entries | Checks |
|---|---:|---|
| [agency-lawpair](lawpair.json) | 58 | Two law pairs and three limits. 6,048 tape calculations, 64 adjacent program checks across both signs, lags one to eight and earlier purchase control |
| [agency-lawclock](lawclock.json) | 39 | 32,764 consecutive signed records through length 14. Disjoint blocks through 256 with all returns or independent erasures. The full triple comparator discards incomplete blocks, endpoint comparator requires only the ends |
| [agency-lawbody](lawbody.json) | 66 | All 64 births, eight fixed three-slot schedules, separate power, erased and independent pilots, adjacent and delayed bits |
| [agency-lawprice](lawprice.json) | 10 | First-debit gifts. Direct comparisons continue to 24 where early bounds were inconclusive. The finite exceptions end the proposed blanket exclusion |
| [agency-lawreserve](lawreserve.json) | 34 | 32 even-energy starts, eight delays, gated and ungated, 97 additional waits. 206 start and delay pairs show gains under the gate |
| [agency-lawtrace](lawtrace.json) | 22 | Optimal pilot choices through five slots with relative or absolute pilot evidence, hidden or supplied laws, external power and independent records |
| [agency-lawtail](lawtail.json) | 24 | 206 indefinite witnesses. Independent forward decomposition agrees in 1,358 deadline and drain comparisons |
| [agency-lawbackup](lawbackup.json) | 26 | Tape expansion across all 64 births, two supplied laws and their hidden mixture. Replace, erase and reverse the first sign. Separate four later return masks |
| [agency-lawuniform](lawuniform.json) | 50 | Mean-preserving perturbations in quarter parts per million and an upper bound for the ungated competitor. Keep 22 unresolved disturbance settings and 24 weak comparison cases |
| [agency-lawextend](lawextend.json) | 24 | All 22 unresolved settings get strict losses via integer transitions. Each remaining ungated case has identical adjacent laws or no survivors |

The exact fractions set every decision. Decimal displays are rounded after comparison. For example, in the first backup control the difference at (3,8) is $40131/3355443200$. The pilot advantages at full reserves and long waits are far smaller. Conditioning on the survivors would change the question.

## Reproduction

Run the named studies with their dependent reviews in the shared scheduler at the issued revision. For serial reproduction in a scheduled job using standard Python from the repository root, compare the pinned files, every trial and the final reduction. The public JSON input digests identify the prior artifacts. Execution receipts stay in the working handoff.

~~~python
import hashlib, importlib, json
from pathlib import Path

root = Path("foundations/agency/uncalibrated")
modules = dict(pair="pair", clock="pilot", body="body", price="price", reserve="reserve",
               trace="trace", tail="tail", backup="backup", uniform="uniform", extend="extension")
for name, module in modules.items():
    record = json.loads((root / ("law"+name+".json")).read_text())
    for path, digest in record["sources"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest
    study = importlib.import_module("foundations.agency.uncalibrated."+module+"_study")
    rows = {k: study.evaluate(k) for k in ["tests", *study.PARTS]}
    assert json.loads(json.dumps(rows)) == record["results"]
    assert json.loads(json.dumps(study.review(rows))) == record["audit"]
    assert not record["flags"]
    print(name, "matched")
~~~
