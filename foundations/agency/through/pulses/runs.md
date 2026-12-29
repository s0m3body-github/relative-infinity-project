# Reproducing the measurements and bounds

[Study](README.md) · [Receiver](proof.md) · [Design](precision.md) · [Report analysis](observations.md) · [Inventory](inventory.json)

29 December 2026 UTC. This is a mathematical and computational study and a secondary analysis of public EEG. There is no physical realization of the comparator or claim of priority. The eight final scheduled studies ran across Brain, D1 and D2. Each includes its dependent review. All final checks passed. The two earlier failures are retained below.

| Study | Jobs | Record |
|---|---:|---|
| agency-pulsepairs | 34 | [8,436 biased or unbiased mixtures and 7,504 symmetry checks](pulsepairs.json) |
| agency-pulselags | 32 | [19,440 exact cases and 1,024 adverse command sequences](pulselags.json) |
| agency-pulsecost | 23 | [Persistence thresholds and 210 adaptive comparisons](pulsecost.json) |
| agency-pulseprecision | 34 | [32 positive rate floors, twelve degrees and four error budgets](pulseprecision.json) |
| agency-pulsedesign | 34 | [All 495 four-delay schedules and all twelve together](pulsedesign.json) |
| agency-pulsesleep | 41 | [All 287 N2 entries and overlap controls](pulsesleep.json) |
| agency-pulsereplay | 33 | [Recomputed 186 arms and 29 test executions across the preceding six records](pulsereplay.json) |
| agency-pulseband | 41 | [Later spectral calculation and unchanged report contrasts](pulseband.json) |

## What was locked and what changed?

* [First plan](https://github.com/s0m3body-github/relative-infinity-project/commit/9047f824) and [delayed predictions](https://github.com/s0m3body-github/relative-infinity-project/commit/e35f80cc) preceded scoring. Source metadata and limitations of the earlier human screen were known.
* The [first lag reduction](https://github.com/s0m3body-github/relative-infinity-project/blob/ecead2db/foundations/agency/through/pulses/pulselags.json) had 32 jobs. A test supplied equivalent probabilities using unequal integer row sums to a common-denominator routine. The 12,960 cases used only doubly stochastic matrices. Their invariant zero-sum subspace contains the transmitting sign vector, preventing rank six. The [revised comparison](challenge.md) repaired only the representation of the test transition, retained the old rank counts and added asymmetric cases.
* The [four-delay design](https://github.com/s0m3body-github/relative-infinity-project/commit/f3057f09) followed the precision results. The [first human reduction](sleepfirst.json) had 41 jobs. The file overlap was unexpected, and a unit assertion checked the wrong neighboring median interval. The [source and planned remedy](https://github.com/s0m3body-github/relative-infinity-project/commit/7757016c) preserve the earlier evidence. The [spectral comparison](https://github.com/s0m3body-github/relative-infinity-project/commit/18cdc35f) followed the sign and order results. It is exploratory.

## Scope of verification

The paired calculation covers all multisets of three equally weighted draws from 36 program pairs. For each outcome law the solver finds endpoint candidates and a minimum drift. The checker verifies feasible rational witnesses, feasible supporting inequalities and equality of their objectives by integer arithmetic. The cap is set to the generating drift for this challenge. The interval collapsed for 7,924 mixtures, improved over single measurements in 2,836, improved over the elementary disagreement bound combined with single measurements in 2,810, and improved over paired data alone in 208. The sign-symmetric controls remove duplicates within each worker only. These are counts of constructed examples.

The delayed experiment crosses every permutation matrix $P$ with three transitions $P$, $(2I+P)/3$ and $(3I+P+R)/5$, where $R$ sends every type to positive transmission. It uses three initial distributions and memory retentions 1, 1/2 and 1/8. The inverse never sees those choices. The two exact computations are [explicit register propagation and matrix products](lags.py). Near-singular data require separate error analysis.

The polynomial relative bound is analytic. The largest numerical residual in its extremal preparations was $3.34\times10^{-16}$ or less. The noisy design has a second [solver-free certificate](verify_design.py). It checks all rival lower bounds and bounds the winning polynomial with 236 chords and a second derivative bound, independently of Bernstein subdivision. Each rival risk is above 0.069655 and the winner is below. This replay is internal verification, with no external review implied.

## External reproduction from the repository root

Use CPython 3.12. Pair and timing optimization used NumPy 1.26.4 and SciPy 1.16.3 as in the [environment lock](../../../../rip_queue/requirements.lock). Different optimal basis choices can affect detailed solver certificate comparisons. The independent design check uses the standard library only.

~~~sh
python3 -S -m foundations.agency.through.pulses.verify_design
python3 -m foundations.agency.through.pulses.reproduce pairs lags cost precision design
~~~

For the EEG comparisons, [source and attribution](observations.md) and [public content hashes](windows.json) identify the records. The extractor reads byte ranges including complete one-second EDF records, downloading about 3 GB and keeping roughly 46 MB in the build directory. It verifies the returned ranges, EDF shape, calibration fields, event and packed-window hashes. The whole-file hashes are the archive's object identifiers. Only the selected ranges are needed for reproduction. Two packs were also checked against extraction from complete files. Source availability and range access are external dependencies. The [dataset manifest](../../../../rip_queue/datasets/agency-n2.sha256) must match. No raw voltages, individual report table or private receipts are published here.

~~~sh
python3 -S -m foundations.agency.through.pulses.acquire
python3 -S -m foundations.agency.through.pulses.reproduce sleep
RIP_DATASETS='{"agency-n2":"."}' python3 - <<'PY'
import json
from foundations.agency.through.pulses import band_study as b
from foundations.agency.through.reproduce import equal
rows = {k:b.evaluate(k) for k in ("tests",*b.PARTS)}
result = b.review(rows)
target = json.loads((b.ROOT/"pulseband.json").read_text())
assert not any(row["flags"] for row in rows.values())
assert not result["flags"] and equal(target["audit"], result)
print(result["tests"], result["eligible"], result["direct"])
PY
~~~

For the project queue use the study names in the table with the shared scheduler. The EEG, replay and frequency studies require the verified agency-n2 dataset. Public numerical records pin code and contracts. The historical failed runs must be checked at their respective revisions.
