# Bound-clock verification record

[Main findings](README.md) · [Clock derivation](clock.md) · [Neutral derivation](source.md) · [Portable checks](../../../../../../../simulator/lab/README.md)

## Order and scope

The supplied technical note and Python calculation, prepared by OpenAI ChatGPT for independent review and brought to Relative Infinity™ by Martin Hajduch, proposed the two channels, uniform and frozen controls, limiting product, single-pole obstruction and free density ratios. The numerical values of those targets were known. The project used separate implementations. The contributed files are unnecessary for reproduction.

| Supplied input | SHA-256 |
| --- | --- |
| `RI_clock_source.pdf` | `645f7d8c747b9ed53781f6858f3c49e51c7bac232ec8ab6d72db21435c037b58` |
| `RI_clock_source.py` | `d7955896b26e1707b4f53dcb7747a6b74609bcc95bcc7180c73fcddc3ee5ad54` |

The [26 December 2026 forecast](https://github.com/s0m3body-github/relative-infinity-project/commit/c511315eded3241703a421364d5f0a4c98ac54fa) fixed the [dynamical and metric tests](protocol.md) and [neutral approximation](source-protocol.md) at 01:45:09 UTC before the scheduled trials. [Public push record](forecast-push.json). Regression tests preceded the implementations. OpenAI Codex prepared the extensions, simulations, derivations and checks. The stronger bound on positive density weights followed the neutral data. It is separate from the prospective tests. External specialist review is outstanding.

| Experiment | Runtime pin | Study ID | Reduction ID | Jobs |
| --- | --- | --- | --- | ---: |
| [Interval](records/interval.json) | `13f803f2` | `5e06b5468cda44f09228928c84c69e69` | `299aec2a405f4a199345a95bef7b3a7a` | 20 |
| [Beat](records/beat.json) | `d935f5f7` | `41bb1cebe8474cbf802809621a27adb4` | `a2af458457ae4a9c98350267fc471fa7` | 29 |
| [Release](records/fall.json) | `0a6a7ef8` | `666da91edb494a45981312eeae35f4bc` | `741345c50841432794f4e71082bed80e` | 37 |
| [Source](records/source.json) | `926f1e1a` | `8ff5e0fa631a4c17b46b8774cd27217c` | `a4ed3dbc0e5f4180bc3f10e514c7a5fb` | 23 |

Each row includes a regression job and a dependent reduction. All four reductions returned diagnostic results with empty flag sets. Counts include the reductions, not 109 independent replications. The JSON files preserve all parent hashes, grid readings and controls. Runtime pins identify the research checkout. The file hashes allow verification from the public tree.

## Independent challenges to the scores

* Resolve the two signs at each field strength with the parity labels fixed. The prior [failed pitch controls](../records/interval.json) and [missed volume target](../records/splitting.json) remain in the catalogue. At the smallest box even the finest pitch leaves a 0.00554 free probability error.
* Keep the pulse work and the loss of coherence. The strongest exposure cannot be treated as a passive phase monitor. The supported reference, external timing and fresh blanks enter the [assumption inventory](../../../../../../../simulator/lab/specs/assumptions.v2.json).
* Evaluate the release difference separately from its mean. The three frozen differential signals shrink by roughly ten each step. The universal packet differences have small finite-width residuals. Use the actual signed centroid histories.
* Verify that raising the neutral strength to criticality changes the ratio and fails composition. Strengthening it by one percent more produces a negative static mode. The coarse sums and both signs of the reciprocal force remain in the archive.
* The [standard-library audit](../../../../../../../simulator/lab/bound.py) takes the archived masses as trial bracket centres. It proves enclosure at the stated rational inputs independently of the floating-point root solver. That certificate covers only the specified nonnegative combinations of densities.

## Review attempts

The physics receipts above stayed fixed. These attempts exercised shared verification and historical replays. A failed prerequisite blocks the corresponding reduction.

| Study ID | Pin | Outcome |
| --- | --- | --- |
| `b6853dbcb3ac4d3fa53b3360c9ead093` | `0d4b0866` | One failure among 1,048 simulator tests. An expected list incorrectly ordered the pitch experiment before an independent sibling. |
| `e600b3acaaed43e290728619588b08b2` | `978455fa` | The new intervention compared fitted inertias bit for bit. It rejected the frozen control. The suite also retained the earlier ordering failure. The rational source check passed. |
| `cebeeaeac9cb41dcbeac586fc0f420af` | `1dcea5dd` | The corrected intervention passed. The sibling-order failure remained in the full suite. |
| `1a30d6c83b334c64b153541db58e1c05` | `afc41c49` | All 11 jobs completed. The [final reduction](../../../../../../../simulator/lab/bound-review.json) passed 1,050 simulator tests and 47 domain tests. |

Two concurrent checks exposed independent issues. Fixed and scaling conversion give the same zero-field Hamiltonian. For $\eta=0.01$ the lower fitted inertias on the 512-site grid were 0.9796406928066296 and 0.9796406928232777. The computed rest poles agreed. An inferred curvature is a result of a small second difference. The replacement check now keeps the signed shifts, tests each fit against the original relative limit of $10^{-5}$ and compares the prepared gradients, widths, grids and plateau inputs exactly. It rejects a deliberately perturbed inertia and a changed gradient independently. The dependency check now tests exact membership and every required precedence relation. Independent siblings may be visited in either order.

Reduction `4e7578b313254612a335ad60a191bcef` retained the earlier scientific gaps. Both preparations matched their complete historical report and all 261 individual case digests on this run. Each covered 9,284 observations with 132 joint passes, 83 joint gaps, 33 reference-only passes and 13 candidate-only passes. Prior numerical variations remain in the [earlier record](../../../../../../../simulator/lab/arithmetic.md). No change to a measurement or its acceptance criterion was needed.

## Reproduction from a public checkout

Use Python 3.12. The portable checks read the issued bytes, validate source digests, reconstruct selected decisions and compute the additional rational bounds. Each of the four physical experiments is labelled `archive_verification` at this stage.

```sh
python3 -S -m simulator.lab verify bound-interval.v1 bound-beat.v1 bound-fall.v1 bound-source.v1
python3 -S -m simulator.lab plan exchange-doublet.v2
python3 -S -m simulator.lab intervene scale-conversion.v2 --replace-with fixed-conversion.v2
```

For new integrations use the [ring environment](../records/README.md#reproduce-from-the-public-checkout), NumPy 1.26.4 and SciPy 1.16.3. The following executes the trial functions and their reductions directly. The project runs them through the shared scheduler. Keep the archived parent interval for the closure test.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 - <<'PY'
from quantum.electron_current.radiation.moving.transport.stress.clock import (
    interval, beat_study, fall_study, source_study,
)
for study in (interval, beat_study, fall_study, source_study):
    result = {key: study.evaluate(key) for key in study.PARTS}
    audit = study.review(result)
    flags = {key: row["flags"] for key, row in result.items() if row["flags"]}
    print(study.__name__, flags, audit)
    if flags or audit["flags"]:
        raise SystemExit(1)
PY
```

These are numerical checks in a declared model. The same calculation run on another node is an engineering check. It cannot provide an independent mathematical review or a laboratory test.
