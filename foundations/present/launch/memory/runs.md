# How to check the clock memory studies

[Overview](README.md) · [Dependencies](inventory.json) · [Earlier calibration and corrections](../link/runs.md)

We first collected the contact, age, original cadence, corrected scoring and precision studies. All five reductions matched the earlier archives byte for byte. The input designs below were recorded on 28 December 2026 UTC. Each later study used the evidence already available at its design date. The working pins identify the calculations. The linked receipts give the public design revisions.

| Receipt | Study | Working pin | Entries | Inputs, calculation and results |
|---|---|---|---:|---|
| [14:48:17](push.json) | present-memory | `4fbb6493` | 274 | [Plan](protocol.md) · [Runner](memory_study.py) · [Flights](memory.json) |
| Shared checks | architecture-review | `4fbb6493` | 11 | [Review](regression.json) · [Existing numerical variants](../../../../simulator/lab/arithmetic.md) |
| [14:54:42](hold-push.json) | present-hold | `b2ba6376` | 80 | [Plan](hold-plan.md) · [Runner](hold_study.py) · [Same records, new comparison](hold.json) |
| [14:58:39](pair-push.json) | present-twins | `0dd9bca3` | 131 | [Plan](pair-plan.md) · [Runner](pair_study.py) · [New and earlier trials](twins.json) |
| [15:02:39](work-push.json) | present-work | `43fd1055` | 72 | [Plan](work-plan.md) · [Runner](work_study.py) · [New flights and failed forecast](work.json) |
| [15:06:24](audit-push.json) | present-work-check | `df53c2ba` | 42 | [Plan](audit-plan.md) · [Runner](audit_study.py) · [Sign audit and refinement](audit.json) |

All 610 entries completed, 41 on Brain, 260 on D1 and 309 on D2. The scheduler records 603 diagnostics, one pass and six gaps. The work forecast missed by two decisions. The other five flags belong to the shared replay including its reduction. The local studies ran 15 tests across their five suites. Diagnostic completion says nothing about universal validity.

## Reading the evidence

* **Acquisition.** The first archive keys are inverse pitch, eight times separation, 100 times radial amplitude and apparatus. Each pair is ordered fresh, older. The two time entries give the unloaded and loaded release updates in model time. Checkpoints contain time, field energy, charge, momentum, recorder energy including the switch, and anchor impulse. The released vector interleaves position multiplied by frequency and momentum. For the passive regression, selected earlier readings differed by at most $3.39\times10^{-14}$ before rounding.
* **Hold.** Each orbit interval is a bound on squared distance in hundredths of detector units squared. The two entries index the fresh and older calibration. An answer of −1 is unresolved. The floating margin is for display. The inequalities use integers. The reset controls have identical inputs. Their two nominal labels cannot both be physically distinguished.
* **Pairs.** At pitch 1/48 key `419_-6` means separation 419/8 and radial velocity amplitude −0.06. The arrays index the number of references from zero through eight. The three numerical keys are guarantees, while `paired` and `broken` are individual readings. Field drift on the new primary set stayed below $7.67\times10^{-8}$ in energy, $1.59\times10^{-13}$ in charge and $3.05\times10^{-8}$ in momentum.
* **Work.** At pitch 1/64 key `851_75` means separation 851/16 and amplitude +0.075. The finer driver changes the input grid while retaining the original C++ class. `right_unknown`, `robust` and `pooled` are pairs of correct and unresolved counts. Subtract both from the total for wrong signs. The field defects on the new set were below $5.88\times10^{-8}$, $2.22\times10^{-13}$ and $2.20\times10^{-8}$ respectively. The much smaller work defect covers just the step and the subsequent oscillator evolution.
* **Audit.** In the mesh rows the first key component is inverse pitch, at fixed separation 851/16. Each summary row gives full work, two-block work and the signed immediate comparison margin. The work values are in detector energy units. The old records are intentionally reused. Inspect `results.same1.records["851_75"][0]` for the missed fresh source.

## Shared controls

The [reduction](regression.json) includes 1,070 simulator tests and 140 study tests. The 42 archive verifications and three fresh calculations retain eight flagged cases. Each preparation has 261 cases and 9,284 observations with 132 joint passes, 83 joint gaps, 33 reference-only and 13 candidate-only passes. Both match 258 of 261 case digests at the binding checkpoint. The three differences are the narrow Stanford Bragg phase, three-cloud gravity phase and tungsten source. The full report hashes beginning `d529d765` and `dc2f1079` occur in the [earlier paired replay](../../../../simulator/lab/phase-replay.json). The [previous launch review](../../regression.json) had the other known stage-survival variant. No shared dynamics, measurement route or measured score changed.

## Reproduction from a checkout

Use Python 3.12 with NumPy and g++ supporting C++17. The five runners use the same per-part interface as the [study grids](../../../../rip_queue/studies/). A serial independent replay from the project root is shown below. The project cluster runs each part separately and then its dependent review. Native compiler arithmetic may differ across machines. The later studies use the issued JSON inputs, which keeps changes of the experiment separate from changes of the comparison.

```sh
mkdir -p build/impact
python3 - <<'PY'
from foundations.present.launch.memory import memory_study, hold_study, pair_study
from foundations.present.launch.memory import work_study, audit_study
for m in (memory_study, hold_study, pair_study, work_study, audit_study):
    rows = {k: m.evaluate(k) for k in m.PARTS}
    print(m.__name__, {k: v["flags"] for k, v in rows.items() if v["flags"]})
    review = m.review(rows)
    print({k: v for k, v in review.items() if k != "blind" or "counts" not in review})
PY
```

The expected scientific exception is `work forecast` in the fourth review. The diagnosis retains the wrong sign on both fine grids. Reproducing it leaves the scientific failure in place.
