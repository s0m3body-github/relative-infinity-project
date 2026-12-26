# Evidence for the source-driven clock

[Main readings](README.md) · [Derivatives](derivation.md) · [Dynamics and controls](experiment.md) · [Earlier archive](../runs.md)

## Order of the checks

Martin Hajduch brought the three-page RI_clock_test note and its Python checker, prepared by OpenAI ChatGPT for independent review. The [first protocol](protocol.md) lists the two supplied digests. The predictions in the note were known. The static comparison tests their implementation in the project. The finite receiver, regulator diagnosis and selective-distance tests are additional project calculations. No laboratory data were used.

The [first public protocol](https://github.com/s0m3body-github/relative-infinity-project/commit/7e2a4b430f6eb1167a521096fd26c0ab1b9e24a9) preceded the runs. Its [receipt](forecast-push.json) records the push. The unchanged standalone checker ran separately at `9cd98cc4`. Its [53 outward-rounded intervals](intervals.json) appear in print order. For each of three compositions the entries are charged mass, two rows of $(M,x,y,Z)$ and period. Next come equal-mass $D$, the fractional change of the upper weight sum, and both minimax errors. Each of three loop catalogues then gives the critical factor and one $(a,D)$ pair per charged species. Finally there are two pairs of second charged mass and determinant.

The independent [comparison](crosscheck.py) checked overlap for all 53 intervals. The [initial reduction](results.json) with nine pitch failures was available when the [follow-up protocol](https://github.com/s0m3body-github/relative-infinity-project/commit/93e955eddc13e4fa0a32fd898dde97d16b3fcf18) was fixed. See its [receipt](refinement-push.json). Both studies checked all parents at the same revision within each batch.

| Study | Runtime revision | Study ID | Reduction | Jobs |
|---|---|---|---|---:|
| [Source and receiver](results.json) | `78a2243a20500b42d93501ae129c69727acb4d9c` | `5f4ba59d09074194b055b6dadae8ce13` | `b19efdcccd174c85bb2f985036f4b58b` | 56 |
| [Pitch and separation](refined.json) | `0ee334096cca80ada4d9de72c2b9600f6578fe0e` | `4d68026efd5d4462a36861c4a457e1fe` | `f2130a2be8424bf285853633bfe474f3` | 13 |

The first run included 14 tests and the second included two tests. The first review retained the three readouts on each of three scale controls as failures of pitch convergence. The refinement passed its specified comparisons. The physical discrepancy from $+1$ persists. These results have no historical score, withheld measurement transfer or credit for removing an assumption. They test a possible replacement for an independently imposed clock response.

## Reading the evidence

In the first reduction, `results.certificate` has the enclosure strings, sensitivities, determinant rows and signed weights. The independent quadrature and optimization are in `results.quadrature`. The unnormalized matrices are under `source2.U` and `source2.forward` inside results. Trial keys such as `tuned20-long2` store the two preparations, two times and four phase settings in that order. The three estimates are the two step sizes and their extrapolation. The second file contains the held energies, forces and projected records, and retains the original labels in `audit.previous`.

The [first contract](../../../../../../../../simulator/lab/specs/bound-receiver.v1.json) and [refinement record](../../../../../../../../simulator/lab/specs/bound-refine.v1.json) identify the source bytes and parent evidence. The [portable verifier](../../../../../../../../simulator/lab/receiver.py) reconstructs the signs, minimax value, normalization, phase differences, convergence failures and finite matches using the standard library. From the repository root with Python 3.12 use

~~~sh
python3 -S -m simulator.lab verify bound-source.v1 bound-beat.v1 bound-receiver.v1 bound-refine.v1
python3 -S -m simulator.lab plan neutral-insertion.v5
~~~

For fresh calculations use the [first study](../../../../../../../../rip_queue/studies/bound-receiver.json) and the [follow-up](../../../../../../../../rip_queue/studies/bound-refine.json) with NumPy, SciPy and python-flint 0.9.0. The independent calculations use the original parameters. The supplied interval table is used only for the comparison. The tables of published tests and records remain immutable when changing the model.

## Shared verification

The first review at `3d2a77b2` failed the old assertion that exactly four studies use the exchange doublet. The test now requires all six by name. At `9ed67ae0` the clock tests passed and the suite failed to import concurrent candidate modules that had yet to land. Neither attempt produced a final reduction. The next combined revision included those modules.

The [shared review](../../../../../../../../simulator/lab/receiver-review.json) at `d3eb70a0bf09180caaa4ce536adee98cd6e4ca46` ran all eleven jobs, study `cdc2a26e0cd447acbf5880562be1a99b`, reduction `064446cb41944f2f9642491c0006d094`. All 1,064 simulator and 75 domain tests passed. The portable checks cover 19 experiments. The original scaling versus fixed conversion intervention still has no paired implementation for the new neutral receiver experiments.

Both preparations retained all 261 decisions, 9,284 observations and the reference-only failures. The strict replay returned **gap**. Stage survival matched all 261 historical case digests. Ideal matched 258. The three exceptions were the narrow Stanford Bragg result, three-cloud gravity phase and tungsten source phase. The complete ideal digest `d529d765` matches the [previously diagnosed arithmetic variant](../../../../../../../../simulator/lab/arithmetic.md#whole-register-control). The strict criterion stays unchanged.

## Remaining tests

The contact derivative is fixed only within the tested parameter family. An extension needs a derivation of the new interaction operator, a stable range without an independent critical tuning, time-dependent source and receiver evolution with recoil, and a consistent account of moving energy and stress. Applying the same externally supplied scale everywhere would bypass the question. The [dependency record](../../../../../../../../simulator/lab/specs/assumptions.v5.json) retains apparatus, limiting assumptions and independent changes of regulator.
