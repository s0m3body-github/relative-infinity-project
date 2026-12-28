# Calibration evidence and reproduction

[Findings](README.md) · [Derivation](math.md) · [Inputs and assumptions](inventory.json)

## Scope and order

28 December 2026 UTC. Recollected the [previous six final reductions](../reliance/runs.md) and compared the archived summaries byte for byte. That verifies prior evidence integrity. In the new trials we evaluate the physical contact rows again, compile and operate local tables and check a second mathematical recursion. The synthetic preparation supplies the two possible laws. No shared physics, measurement routing or empirical score changed. Independent human reproduction, mathematical priority and physical validation remain open.

| Public record | What preceded the corresponding calculation |
|---|---|
| [Hidden producer](https://github.com/s0m3body-github/relative-infinity-project/commit/c546ae17e1ef4353bf5d4a735cf51a64c914e8fc) | [No spares, disposable actuator and fresh sign](protocol.md) |
| [Reset forecasts](https://github.com/s0m3body-github/relative-infinity-project/commit/2816e59dc8eff8d26d45d9ecb7b07213f22945bd) | [Two tests and stopping](reset-plan.md), after the no-spare threshold search. The 18-round deployment was chosen because the computed prior threshold sits just below 2/3 |
| [Storage forecast](https://github.com/s0m3body-github/relative-infinity-project/commit/d48bae8faeb18c7777145e84b13ac2944bcabc28) | [One cell](bit-plan.md), after seeing the two-test scores |
| [Timing forecast](https://github.com/s0m3body-github/relative-infinity-project/commit/c6fd004d13226cf6ea3ff313c054c317a17fa36d) | [Different faults at the same calibration](lag-plan.md), after the memory study. The value 499/500 was chosen to separate decisions |

## Scheduled trials

| Study | Working pin | Entries | Evidence |
|---|---|---:|---|
| agency-signmix | 949f87de | 66 | [64 horizon and retention pairs](signmix.json), exact prior boundaries through 32 rounds, static reference, frozen, informed, fixed and prewritten controls |
| agency-trialload | 5b913c30 | 79 | [77 preparations](trialload.json), four sensors, both two-round confidence thresholds, zero, one and two test loads |
| agency-lawonly | 3e481d32 | 37 | [35 splits or deployments](lawonly.json), likelihood bound and two-test program comparison |
| agency-lastlaw | 01121118 | 26 | [24 settings](lastlaw.json), fixed lengths, adaptive stopping, adaptive sense, releases, prior-matched replay and actual loads expended |
| agency-bituse | 2463005e | 48 | [46 settings](bituse.json), 14,240 program evaluations including repeated controls, binary errors and a ternary cell |
| agency-lagproof | 17d18c82 | 99 | [64 independent excess checks and 33 timing settings](lagproof.json), 704 command programs across the latter settings |

All 355 entries completed as diagnostics, including six dependent reductions and six test entries with 17 tests. Brain completed 30 entries, D1 completed 136 and D2 completed 189. All six final flag lists are empty. This counts scheduled work. It does not convert repeated calculations into independent empirical evidence.

## How to read the controls

* In signmix, j retains movement and e erases it. A witness is a conditional score triple with divisor $2048^H$. The fixed comparison uses one convention for a chosen number of consecutive flag trips, then coasts. The informed comparison knows the producer. No sign is handed to the live controller. The first nontrivial fair result is j23.
* In trialload, a allows one spare, b allows two and m erases the receiver's own movements while allowing one spare. The p cases vary prior confidence with two slots. A load that dies on open returns D, while an ordinary receiver that dies never acts again. All modes include the gate status. The muted sensor has no useful load information. The price is the additional independent mortality the best equipped policy could tolerate once at entry.
* In lawonly, r counts the total deadline and lists profitable lengths by the support bound. The h rows are **deployment** lengths after two tests. The reset occurs once. The receiver can use the first symbol to select the second command. At h18 both commands are positive. Exposure to the wrong law through a frequency-matched replacement removes the strict advantage. With fewer remaining deployment rounds the same test can become worthless.
* In lastlaw, f, j and l denote full, hit and life sensors. The number is the **total** deadline including tests. For each stock 0 through 6, fixed expends every scheduled load on surviving paths. Early can release after any observation. Both may use feedback to change test sense. Positive restricts all test commands to one sense. A separate forward pass counts each attempt before that round's mortality. The release probabilities sum to the mass making it through calibration, so missing mass includes deaths. The number of internal table entries excludes the deployment controllers.
* In bituse, 218 and 318 mean two and three states at 18 deployment stations. An encoding lists the first command sense, cell written for each of C/M/J/D and second sense for each retained cell. Score pairs give naming accuracy conditional on calibration survival and survival over all slots among eligible receivers. The first-stage observation has no uncharged bypass. Later controller memory and the classification output still have costs.
* In lagproof, t8 is the full sensor at 499/500. Impacts are gains over waiting under the memory fault, under drift with its own controller, and under drift with the controller built for the memory fault. Equalities concern the permitted records. Direct inspection of the original symbol or the spent load would change the experiment.

## Reproduction

Run in a scheduled job or an independent checkout at this revision from the project root. Standard Python suffices. The exact fractions determine comparisons. Display values in summaries may be rounded. Scheduler receipt IDs are separate from mathematical results.

~~~python
import importlib
import json
from pathlib import Path

root = Path("foundations/agency/calibration")
for name, module in (("signmix", "mix_study"), ("trialload", "load_study"),
                     ("lawonly", "pair_study"), ("lastlaw", "stop_study"),
                     ("bituse", "code_study"), ("lagproof", "lag_study")):
    lab = importlib.import_module("foundations.agency.calibration." + module)
    expected = json.loads((root / (name + ".json")).read_text())
    rows = {k: lab.evaluate(k) for k in ["tests", *lab.PARTS]}
    audit = lab.review(rows)
    assert not expected["flags"] and not audit["flags"]
    assert json.loads(json.dumps(rows)) == expected["results"]
    assert json.loads(json.dumps(audit)) == expected["audit"]
    print(name, "matched")
~~~
