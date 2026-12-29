# Evidence and reproduction

[Findings](README.md) · [Derivation](math.md) · [Resource inventory](inventory.json)

## Scope and order of work

29 December 2026 UTC. Recollected the [previous six calibration reductions](../calibration/runs.md) and verified the archived summaries byte for byte. The new studies re-evaluate the contact laws. All numerical scores here are model calculations. Exact fractions settle the decisions. Rounded summaries are for display.

| Public record before the respective run | Question |
|---|---|
| [Hidden fault](https://github.com/s0m3body-github/relative-infinity-project/commit/93dda139194c1eed3ee8761f5db8a8ef8472e44c) | [Timing and protective placement](protocol.md) after the earlier known-fault test |
| [Changed access](https://github.com/s0m3body-github/relative-infinity-project/commit/1ee5bacce7bc02f4ac5ac75bedfc45185b314ef6) | [Temporal histories and duplicate writes](access-plan.md) after timing |
| [Unknown rates](https://github.com/s0m3body-github/relative-infinity-project/commit/4059226389b97238468e6e883dc783df55f13ec6) | [Four-parameter inversion and a separate adjudication of the eight adverse settings](rates-plan.md) |
| [Parity](https://github.com/s0m3body-github/relative-infinity-project/commit/2d62e87a8203271f867112ee0e2c023b40a72f0a) | [Four-test indistinguishability challenge](parity-plan.md) before the rate runs |
| [First message](https://github.com/s0m3body-github/relative-infinity-project/commit/59e763c9a06c629a544331a89df3bd788851294b) | [A second or later witness](continuation-plan.md) after seeing the one-shot parity result |
| [Limit](https://github.com/s0m3body-github/relative-infinity-project/commit/3d3b2c0a7bac87622418e185b9c48427fc6a39d3) | [Depth six and approximate decisions](limit-plan.md) after the depth-three comparison |
| [Clocked cell](https://github.com/s0m3body-github/relative-infinity-project/commit/d0264aca0b78f6d54ac13c63ffb44e9a31847026) | [Online implementation and larger depth for the remaining weak case](cell-plan.md) |

## Scheduled work

The eight reductions below account for 446 entries across Brain (44), D1 (195) and D2 (207), including 27 test methods within eight test jobs. The earlier failed rate attempt is separate. These counts describe the computation, with repeated controls and dependent checks. They do not measure independent scientific confirmation.

| Archive | Working pin | Entries | Checks |
|---|---|---:|---|
| [faulttime](faulttime.json) | da91af57 | 73 | 71 settings, bare, protection, release, known cause endpoints, one-time choice, no test and preset histories |
| [faultpath](faultpath.json) | 02bc1574 | 74 | 72 settings, three through six slots, eight flagged settings and flagged reduction |
| [faultcopy](faultcopy.json) | b7e372cc | 78 | 76 settings, one through four writes, correlated damage, all binary cuts, fresh contacts |
| [faultorder](faultorder.json) | 010f7be0 | 74 | All 72 settings from a separate signed expansion, with every fixed orientation and feedback |
| [faultrates](faultrates.json) | 376e0358 | 60 | 27 positive preparations, 27 paired-world challenges and four singular controls |
| [faultfuture](faultfuture.json) | 4c7fa6a3 | 29 | All 27 pairs through three additional reports and both second-report admission rules |
| [faultlimit](faultlimit.json) | 3a67c9fa | 29 | 26 of 27 reached all distinct ratios through six extra reports, exact cost curves |
| [faultcell](faultcell.json) | 4e57ed58 | 29 | 35,840 word replays, 27 eventual limits reached, 11 implementation bounds still open |

## Failures and interpretation

* **Ordering.** The original check required the all-positive program using all slots to match or exceed an endpoint-only program allowed feedback. The eight counterexamples have the hit sensor, four intermediate retentions and priors 0.4999 or 0.5001. All eight failed at three slots. One also failed at four. The second expansion reproduced the exact values, including all nine reversals. In all eight three-slot cases even the best preselected three-command word loses to two adaptive endpoints. When command freedom is matched, reading more never hurts. Keep the original flags. The three-slot equal-prior forecast survived. In one unequal-prior case, j43, the third observation also improved the best adaptive decision.
* **Numerical failure.** The first rate study at 0dd28997 used ordinary division on an integer zero in the fresh-sign column. This introduced floats into both the propagated parity cell and the word enumeration. For example, an expected 3/4 became 0.750000000000013. Of 60 entries, 38 trial jobs failed, 20 returned gaps, one completed without a flag and the dependent review could not run. The [issued code](issued/rates.py.txt) and [issued tests](issued/test_rates.py.txt) reproduce the error when substituted for the corresponding modules in an isolated reproduction directory. Revision 376e0358 uses a rational half and adds a type regression. The full corrected reduction had no flags.
* **Model failure.** The reserved lag-three check rejects the mixture of two distinct nonzero retentions fitted as a single one. In several cases the four fitting means already imply infeasible parameters. See the infeasible lists in the rate audit. A closed gate alone carries write information but lacks the required sign contrast. The one-write ambiguity for the temporary-refresh model survives shared damage before duplication.
* **Storage limits.** The primary case is a0. The weakest case a2 required seven additional reports to reach all 46 ratios. The final table compares necessary terminal bits with peak implementation bits. In 11 case-depth pairs the implemented peak exceeds the bit lower bound. Optimal intermediate coding in those cases remains open. Terminal message minima are unaffected. The reports assume trusted retention across the cut.

The key f6 in faulttime refers to the full sensor at 499/500 with prior 1/2 and 18 deployment stations. Its audit gives conditional differences. Multiply by eligibility for birth differences. The device may place a single sleeve after the tests. The reference gain over the best fixed placement is the same as the gain over best fixed timing. Under the released-slot comparison this gain is zero. In faultpath the corresponding full sensor is f40. In faultcopy it is f50 with independent writes. Two fresh tests are compared with one idle station then one test written twice. The latter saves one expected load including first-round deaths. The comparison circuit and simultaneous write paths are additional inputs.

In the last three studies, a0 uses the rates in the main text. Each archived clocked table reads C, M, J, D in that order. State zero is initial. The first table outputs parity (zero favours the second world, modulo ties). For later depths terminal integers index the sorted likelihood blocks. The time index is supplied. The tables store the first record for later interpretation. The later panel is a separate inference experiment.

## Reproduction

In an independent checkout of this revision, or inside a scheduled job, use standard Python from the root. The following compares every result with the issued evidence. Parent receipt keys depend on the execution. The only expected flags in this replay are the preserved ordering failures. File hash checks verify which inputs the run used.

~~~python
import importlib, json, hashlib
from pathlib import Path

root = Path("foundations/agency/diagnosis")
for name, module in (("faulttime", "route"), ("faultpath", "history"),
                     ("faultcopy", "copy"), ("faultorder", "order"),
                     ("faultrates", "rates"), ("faultfuture", "continuation"),
                     ("faultlimit", "limit"), ("faultcell", "cell")):
    exp = importlib.import_module("foundations.agency.diagnosis." + module + "_study")
    archive = json.loads((root / (name + ".json")).read_text())
    for path, digest in archive["sources"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest
    rows = {k: exp.evaluate(k) for k in ["tests", *exp.PARTS]}
    audit = exp.review(rows)
    assert json.loads(json.dumps(rows)) == archive["results"]
    assert json.loads(json.dumps(audit)) == archive["audit"]
    assert bool(archive["flags"]) == (name == "faultpath")
    print(name, "reproduced")
~~~
