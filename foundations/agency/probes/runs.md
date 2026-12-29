# Evidence for the two-question experiment

29 December 2026 UTC. [Findings](README.md) · [Derivation](math.md) · [Dependencies](inventory.json)

All eight [earlier odds reductions](../odds/runs.md), including two superseded attempts, matched the returned files before the new runs. The shared scheduler completed 248 entries across Brain, D1 and D2 including eight test rows and eight reductions. All final flag lists were empty. These are related finite calculations with overlapping controls.

| Record | Scheduled entries | Tested cases in the test row |
|---|---:|---:|
| [Two-pulse kernels](probegate.json) | 19 | 6 |
| [Practice without a receiver debit](probefree.json) | 35 | 5 |
| [Paid practice](probeprice.json) | 34 | 5 |
| [Receipt erasure](probememory.json) | 35 | 6 |
| [Installed programs and interruptions](proberouter.json) | 34 | 6 |
| [Fixed calibration boxes](probefreeze.json) | 30 | 5 |
| [Physical actuator log](probelog.json) | 35 | 5 |
| [One-bit circuit](probebit.json) | 26 | 4 |

### What preceded each test

The [initial protocol](https://github.com/s0m3body-github/relative-infinity-project/commit/d9adb28e3ec2e46a950be9ae7777bf59ef333275) preceded the station, free and price sweeps. The [routing and memory tests](https://github.com/s0m3body-github/relative-infinity-project/commit/c9b711b395d79f18b4eafeabf1d345ffef919086) followed the price grid. The [calibration and physical command tests](https://github.com/s0m3body-github/relative-infinity-project/commit/b29d56c1b53c95ab0425bfeb5cdc56f9b9286430) followed the first program replay. The [one-bit prediction](https://github.com/s0m3body-github/relative-infinity-project/commit/5382220cd1cc023453608550d62ae1610a015031) was inferred from the two compiled tables before the smaller circuit was executed. Reproducing those tables is an implementation check. No prospective experimental discovery is claimed.

### Reading the archives

* **Gate.** 576 distinct calibration pairs including the analytic boundary. Each tested all 64 input and gate combinations by type and preset tickets. In 225 pairs equality could not simulate the rare detector. The boundary depends on both forward and return performance.
* **Free.** 33 return calibrations, one to six slots and two directions of the 3-to-1 cost asymmetry. The first key is 32 times the reliable fraction and the next is length followed by false-positive cost. In 150 of 396 settings selecting the gate by receipt beat a randomized schedule. With a single exceptional-input gate the corresponding comparison was positive in 310 settings. Choosing hardware at birth, physical feedback beat the best open mixture of immutable hardware in ten settings. In seven it even beat open schedules allowed to change gates. The seven allow mixing hardware at birth. These tests are separate from implementing a deterministic controller.
* **Price.** The outer key gives 16 times the reliable fraction in two digits, copy flag and pilot trust. Inner keys are fee, energy and maintenance. Each of 4,096 settings offers two slots. Compare free (choice after reading the mark) with pool (choice from reserves and installed program only), time (mark reaches debit only), and route (mark reaches question only). Here free denotes access, and fees still apply. The lock prefix fixes an exceptional-input gate. The fixed prefix allows an initial mixture with equality. Unprefixed rows have a programmable station. Each regime-aware oracle waits the same time. The 1/2 results and all blind comparators were checked against the previous study.
* **Price outcomes.** Strict gains occurred in nine programmable comparisons, ten with the exceptional-input gate and three with initial hardware selection. These groups overlap. Each required receipt access to the question, and every optimum could be reached with payment based on reserves alone. All occurred at price one. Keys 1200 and 1400 with inner key 171 beat even open programmable schedules under initial hardware selection. The largest of those two reductions in worst-case regret is about 9.09 × 10⁻¹⁴ in final probability. The unknown-prevalence mixtures use the equality program on 91129/441896 or 626449/2125816 of starts respectively. For those same pairs of installed rules, 211/1024 and 1207/4096 still beat the corresponding fixed-hardware open comparator. The recorded bit minima apply only to the chosen pair of rules and comparator.
* **Replay.** In all 22 overlapping strict comparisons, independently replacing the routing signal at the supporting prevalence lowered the selected program's score. Retuning the open control at that same prevalence could at least match the disturbed controller. In five programmable, zero locked and two initially mixed comparisons the chosen active mixture increased original survival in both regimes over the chosen corresponding open mixture. Survival was measured separately and may depend on ties. The four-digit rows with single records use deterministic hardware against the stronger programmable comparator, evaluated at that comparator's supporting prevalence. The two-regime columns are contrast, original survival, early death and frequencies for skip, E, D, M, U respectively. A history dying before the second choice contributes to none of those five frequencies.
* **Memory.** The cut uses (7,1), no copy, price one and both pilot sensors at each of 33 practice reliabilities. The reprogrammable memory arm uses only E and D with their canonical settings. It is not an exhaustive physical encoding once memory is removed. With immutable hardware chosen at birth, the best one-bit encoding lost to three receipts in 19 of 66 cases. The canonical question tag improved on a blank in 48 but never beat full-memory open acquisition. In the later raw log comparison, keeping the exact incoming pulse settings improved on that canonical tag in 50 cases. With compulsory equality probes the exact log attained the full frontier in all 66. The controller gets no tag on a skipped probe.
* **Drift.** Box keys concatenate the design and exponent. Each complete truth table is in the audit. Every box archives signed margins for all 32 corners, even for rejected widths. The margins apply to independent changes of the five stated probabilities. The preassigned decoder is the same at both designs.
* **Circuit.** The gain column in the effects record is the remaining success margin against the clean open comparator under a fully applied intervention. The cut is the independent fault probability at which the advantage vanishes. The one-bit decoder never sees the replacement wire. Its six outcome columns give contrast, original survival, early death and the frequencies of no second purchase, D and M. The within-regime borrowing control preserves the last four columns in each regime. The prior replay had an additional action record for inference.

| Single fault | Break-even probability at 3/4 | At 7/8 |
|---|---:|---:|
| Flip just after writing the first bit | 0.0035980 | 0.00027116 |
| Flip only the polarity control | 0.0310383 | 0.00230767 |
| Flip immediately before the final choice | 0.0032242 | 0.00024265 |

### Reproduction

Use a complete checkout at this issue with standard Python 3.12 from the repository root. The scheduler study names prefix each archive stem with agency-. Inside a scheduled reproduction job, compare the scientific outputs independently of worker receipt identifiers.

~~~python
import hashlib, importlib, json
from pathlib import Path

root = Path("foundations/agency/probes")
for name, module in (("gate","station"), ("free","questions"), ("price","price"),
                     ("memory","memory"), ("router","router"), ("freeze","freeze"),
                     ("log","log"), ("bit","latch")):
    archived = json.loads((root / ("probe" + name + ".json")).read_text())
    for path, digest in archived["sources"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest
    study = importlib.import_module("foundations.agency.probes." + module + "_study")
    rows = {k: study.evaluate(k) for k in ["tests", *study.PARTS]}
    audit = study.review(rows)
    assert json.loads(json.dumps(rows)) == archived["results"]
    assert json.loads(json.dumps(audit)) == archived["audit"]
    assert not archived["flags"]
    print(name, "matched")
~~~
