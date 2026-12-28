# Evidence for reaching and using a physical trace

[Study](README.md) · [Derivation](math.md) · [Dependencies](inventory.json)

## Scope and order

28 December 2026 UTC. Recollected the [previous six final reductions and the failed interval issue](../retention/runs.md). All matched their archived summaries. The aim here is a theoretical bound within the supplied stochastic model. No laboratory measurement, specialist verification or mathematical priority claim is involved.

| Public record | Scope before computing the corresponding test |
|---|---|
| [Return trip](https://github.com/s0m3body-github/relative-infinity-project/commit/7454085933b1f36158eaeea3a69a1403de3d1f5a) | Limited propagation, spending, loss, contact, sealed copy, hidden launch, conditional predictions and calibration interval |
| [Two passes](https://github.com/s0m3body-github/relative-infinity-project/commit/a1402118704e7b609e24e5cd0f33ac8016e1894f) | After the preliminary route and hidden-launch studies. Cancel the persistent sign, vary placement and challenge confidence |
| [Gate status](https://github.com/s0m3body-github/relative-infinity-project/commit/c5453cb0ef3a6d0238f7fe38614dda7340bd05ef) | After deriving the two-pass predictions and submitting the corrected run. Compare all codes and charge an extra return line |

The equal-loss inequality for an optional launch was derived while investigating the flag trial. Treat it as a mathematical explanation. The two-pass timing choices, response thresholds, and doubling prediction are in their respective protocols.

## Computation

| Study | Working pin | Entries | Checks |
|---|---|---:|---|
| agency-tracepath | 8de461f6 | 57 | [55 cases](tracepath.json) with prior zero-distance controls across time, forced and optional visits, copies, replay and loss |
| agency-envtrace | 296df5b7 | 74 | [828 sign, strength and route combinations](envtrace.json), exact transcript, survival and frozen decisions |
| agency-tracebound | 9b5f9da7 | 74 | [Nine continuous comparisons](tracebound.json) on eight subintervals each, including all ties |
| agency-foldpath, failed issue | 176cfb05 | 114 | [Original solver](issued/fold.txt), [test failure](issued/tests.json) and [example trace](issued/run.txt) |
| agency-foldpath, corrected | cacd173f | 114 | [112 cases](foldpath.json), both sign settings, both maintenance levels, confidence erasure and an earlier return |
| agency-replyflag | f89f88b0 | 98 | [96 cases](replyflag.json), all short encoders, no signal gain, binary and ternary controller execution |

The five final studies cover 417 entries including five dependent reductions and five test jobs with 15 tests. Brain ran 10 entries, D1 ran 198 and D2 ran 209. All final flag lists were empty. No common physical law, measurement routing or empirical score changed.

The first two-pass implementation invoked the existing terminal program calculator without its required maintenance argument. The test job reported two errors, the 112 trials failed and the review could not run. The issue provided no physical verdict. The correction passes both five and six and checks equality of the entire program table. To reproduce the error in a disposable copy, replace fold.py with issued/fold.txt and run the test module or the f0 trial. The issued traceback paths refer to a worker.

## Reading the archives

* In tracepath, p1 has matched wiring, one edge and one slot before message arrival. Compare the optional visit, charged visit, late return, replay and both sealed cells. The later pair gives residual alignment of the site in the destructive and undisturbed controls. The t and d fields are the pre-arrival delay and distance.
* In envtrace, h1 gives that same route with a concealed reversal. The forced policy is reoptimized. The frozen policy always uses the positive perfect-alignment program. The transcript orders (R,Y) lexicographically.
* In tracebound, each line lists left and right limits, intercept and slope in z. Corner entries give z, skip score, gain and fraction purchasing. The strict intervals in the audit use the endpoint values to distinguish equality. The folded row uses the analytically equivalent effective strength of the slower two-pass device.
* In foldpath, f1 has perfect persistent alignment and f10 has retention 63/64. Each counts row gives the case index followed by the numbers of z settings with before above skipping, before above after, early above before, after above skipping and early above skipping. The blind arm discards the confidence label. The guess and trip fields describe a purchased route even when the policy declines it.
* In replyflag, r6 uses perfect retention and transmission. The extra line in the flag arm is charged fuel but shares the return's success. The priced arm gives it independent loss. A missing required line ends that attempt. The r10 example shows the compulsory reversal and the optional tie. The gate status alone, best binary code and full ternary code have different access to the three physical letters.

## Reproduction

Use the shared scheduler with the study names above for project work. In a separate reproduction environment the following standard-library script works from the repository root. Part results and summaries use exact fractions. Job counts describe computational work. All trials use shared model assumptions.

~~~python
import importlib
import json
from pathlib import Path

root = Path("foundations/agency/retrieval")
for name, module in (("tracepath", "path_study"), ("envtrace", "echo_study"),
                     ("tracebound", "curve_study"), ("foldpath", "fold_study"),
                     ("replyflag", "flag_study")):
    grid = Path("rip_queue/studies") / f"agency-{name}.json"
    parts = json.loads(grid.read_text())["stages"][0]["grid"]["part"]
    lab = importlib.import_module("foundations.agency.retrieval." + module)
    expected = json.loads((root / (name + ".json")).read_text())
    rows = {k: lab.evaluate(k) for k in parts}
    audit = lab.review(rows)
    assert not expected["flags"] and not audit["flags"]
    assert json.loads(json.dumps(rows)) == expected["results"]
    assert json.loads(json.dumps(audit)) == expected["audit"]
    print(name, "matched")
~~~
