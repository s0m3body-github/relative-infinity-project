# Reproduce the physical source calculation

[Results](README.md) · [Initial plan](protocol.md) · [Count experiment](count-protocol.md) · [Transfer controls](transfer-protocol.md) · [Matching test](matching-protocol.md) · [Five-phase extension](five-protocol.md)

## Provenance and scope

The owner supplied the note *One prediction, two physical costs* and its associated archive on 26 December 2026. The note identifies OpenAI ChatGPT. Its field tables, three-phase witness matrices and proposed results were known before this investigation. The original files have SHA-256 digests

| File | Digest |
| --- | --- |
| RI_Hidden_Phase.pdf | `ca54ad5499c8afc71ec5cf10bdec5257b997db833d24e6ca549a67d5f7cb3ae5` |
| RI_Hidden_Phase_checks.zip | `459bacbc73ce2170d95e5e707508b27cac66329ca20f5e9be7a698089f61e542` |

The [six CSVs and integer witnesses](input/) are the numerical inputs from the archive. We wrote separate field and verification code. The supplied checker is not a dependency. The two propagation orders share the equation, data and calibration. The two positive-matrix checks share arithmetic and Gram conventions. This is a project replication with AI assistance. Independent human review, a rigorous field error estimate and a physical realization are outstanding.

## Evidence ledger

Brain, D1 and D2 shared the runs. The revision column identifies the working tree submitted to the scheduler. Public reproductions can use the current code and each file's `sources` hashes, with the historical exception below.

| Study | Working revision | Jobs including reduction | Evidence |
| --- | --- | ---:| --- |
| phase-flight | `a6674ebb` | 40 | [Field and grids](propagation.json), 10 tests including the existing solver and spectral controls |
| phase-source | `ebaa5c4e` | 28 | [Three-row witnesses, counts, sine sources and rates](measurements.json), 9 tests |
| phase-transfer | `d174559c` | 20 | [Gap retained](transfer.json), 3 tests, two original measurements and eight count kernels lose transfer |
| phase-matching | `aae9e5a6` | 14 | [30 residue comparisons and certificate replay](matching.json), 20 tests including the earlier material and field controls |
| architecture-review | `aae9e5a6` | 11 | [Register and controls](verification.json), existing gaps retained |
| phase-five | `80aa18d1` | 8 | [Six optimizer proposals](five.json), one failed label assumption and a failed reduction |
| phase-proof | `f7bfc750` | 5 | [Corrected labels, primal and dual certificates](five-proof.json), 8 tests |

126 scheduled jobs including reductions, one attempt each. 125 completed. A completed computation can report a scientific gap. The first five-phase control wrongly required all five rows to need distinct labels. The test recorded `ArithmeticError: Overlapping rows`. The reduction called the same assertion and stopped. Preserve the [issued version](https://github.com/s0m3body-github/relative-infinity-project/tree/f191dd46f33f70f8e47932c566a0734ab9eb7ef0/foundations/process_budget/realization) for the source hashes in `five.json`. The six successful searches were retained as integers. The next study checked the actual four-class partition, rejected tampered witnesses and verified both bounds using Hermitian pivots and leading minors without another optimization. The subtests use distinct algorithms. They can run on the same host.

The architecture review ran 1,067 simulator tests and 107 study tests. Stage-survival matched 261/261 case digests. Ideal matched 258/261. The [historical arithmetic discrepancy](../../../simulator/lab/arithmetic.md) remains in Stanford narrow, three-cloud and tungsten-source phase. Both report 9,284 observations with verdict totals 132 joint passes, 83 joint gaps, 33 reference-only and 13 candidate-only. Of 29 checked experiment contracts six still flag controls. None of the seven interventions received removal credit. See the evidence mode on each entry. The four scale controls in the matching run verify archives. The new comparison recomputes response matrices from stored derivatives and does not repeat the underlying material integrations.

## Recheck without a search

Run from the root using the numerical dependencies in [the environment lock](../../../rip_queue/requirements.lock). The verifier imports numerical modules but does not call the optimizer. For project runs use the scheduled studies. The following module commands describe the underlying portable checks.

```sh
python3 -m foundations.process_budget.realization.recheck
python3 -m foundations.process_budget.realization.five
python3 -m foundations.process_budget.realization.matching
python3 -m unittest discover -s foundations/process_budget/realization -t . -p 'test_*.py'
```

The first command recomputes the original proofs, four replacement witnesses and twelve fixed-analyzer certificates. The second recomputes the six expanded tasks. For each, the triple gives the minimum particle number, an achievable maximum error there and a lower bound on error with one fewer particle. Require the second below 0.01 and the third above 0.01. All inequalities use 192-bit Arb/Acb enclosures before display rounding. The stored wave means are finite decimal inputs to these enclosures. The precision claim does not extend to the float64 propagation.

For a separate field replay, [the driver](flight_study.py) lists the full grid of [trials](field.py). For example `trial("fourth",90,26,600)` gives the first row of the refined table. Index zero selects the travelling-wave control at 40. [The direct measurement search](transfer.py) and [five-phase conic search](five_study.py) can give different rounded witnesses across numerical environments. Judge them by their inequalities. The original label failure is separate from the validity of the six stored proposals.

## How to challenge the result

1. Change the Gram sign convention with and without conjugating the witnesses. Remove a state, perturb a kernel or erase a separating functional. The checks must reject inconsistent changes.
2. Bound the exact continuum charge integrals independently. Compare each interval to the slack in both inequalities before making a continuum claim.
3. Choose new phases, times or detector locations before recalibration. The two formerly reserved phases became design data in the five-phase test.
4. Implement one local preparation and receiver with explicit phase reference, timing, work, conservation, recording and reset. Score its repeated performance separately from the free measurement bounds.
