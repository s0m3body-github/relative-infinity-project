# When does a change become observable?

**16 December 2026.** The current goal is one objective history and one set of physical parameters, transferred through each instrument's actual observation model. The [rotation study](../motion/README.md) has a static angular field and separate hypotheses for wave emission and detection. Here we specify an evolving angular source and compare recorded signals in two astronomical experiments.

**The first finding is about timing.** At the optical position of GW170817, the light-speed tensor prediction passes and the same tensor response at zero inter-site delay fails. Several other delay ranges pass. The measured result concerns the relative timing of a distant wave across Earth. It cannot determine when a nearby clock reacts to a change in a source's spin. [Signed measurements, sky test and delay plot](waves.md)

**The second finding is about a shared source.** The original single telescope triangle and the other 22 triangles already favour opposite bright sides of Sagittarius A* on April 6. The panel orientation transfers to April 7, but power and closure still favour different static patterns in the nominal comparison. A varying source must produce both quantities through the same simultaneous states. [Orientation result, static controls and two varying-source tests](radio.md)

**The new finite rule has a causal check.** Given the assumed clocks, support, angular work and elastic law, a local change of torque cannot affect the two-pulse measurement before a light relay from that contact. The instantaneous coordinate sum can change earlier. This is a mathematical result about the specified rule. It has no new laboratory verification. [Conservation law, phase loop and numerical controls](exchange.md)

The ideal and stage-survival parity files still have the [previous SHA-256 values](../parity/baseline.json). The original failures and credited successor mechanisms remain in place. These results have not established experimental parity for a single complete GR/SR alternative.

## Handoff for Brain, D1 and D2

All six new studies use the shared API. [Study IDs, complete pinned revisions and evaluation jobs](studies.json) · [Verified checksums](digests.json) · [Queue](https://scheduler.invalid/#studies)

| Study | Jobs | Pinned commit | Handoff |
|---|---:|---|---|
| [transfer-arrival](https://scheduler.invalid/?study=59d501acbd89460d9be3de27450ddd36#studies) | 402 | 5527440296 | Verified, aggregate replayed |
| [transfer-modes](https://scheduler.invalid/?study=a71422fd9a4442bdbcc5a4762c0024ec#studies) | 409 | 3619e39048 | Verified, aggregate replayed |
| [transfer-torsion](https://scheduler.invalid/?study=1a90f5095e774735bf4fe913a3f3c5f3#studies) | 361 | 80242ca8a2 | [Verified and replayed](completed.md) |
| [transfer-variability](https://scheduler.invalid/?study=3f8963eff07547b3bcfdbf2c51268cb0#studies) | 409 | 3c3d342a9a | [Verified and replayed](completed.md) |
| [transfer-sky](https://scheduler.invalid/?study=63cf8702412342fe9e33d47f84c1cb57#studies) | 385 | a726c020db | [Verified and replayed](completed.md) |
| [transfer-pattern](https://scheduler.invalid/?study=ffc7e84ebed44725958fa5796ea406d2#studies) | 361 | e833b8891c | [Verified and replayed](completed.md) |

**17 December.** All 2,327 jobs verified and all six evaluations replayed. The [four remaining results](completed.md) include a sky ambiguity, the cost of dropping reaction and the paired radio forecasts. The earlier [409-job orientation study](../motion/studies.json) also verified and replayed.

## Reproduction and decision rules

The [verifier](verify.py) uses the [same receipt and parent checks](../motion/verify.py) for all six studies. Supply only completed names while others run. The first collection of a new aggregate uses the API's transfer checksum. Record that SHA-256 in [digests.json](digests.json) after the manifest and replay agree. Subsequent runs validate that checksum. Supply no names after every study completes. Omit `--fetch` for offline verification.

```sh
python3 -S -m rip_queue.client studies
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
build/lunar-rotation/env/bin/python -B -m synthesis.relativity.transfer.verify --fetch transfer-arrival transfer-modes
build/lunar-rotation/env/bin/python -B -m synthesis.relativity.motion.verify --fetch motion-orientation
build/lunar-rotation/env/bin/python -B -m synthesis.relativity.transfer.verify --fetch transfer-torsion transfer-variability transfer-sky transfer-pattern
python3 -S -m synthesis.relativity.transfer.review
python3 -S -m synthesis.relativity.transfer.completed
```

The [review](review.py) summarizes the three completed transfers under [build/causal-parity](../../../build/causal-parity/). The 972 simulator unit tests, 20 new study tests and 13 motion regression tests passed. The two full measurement and parity replays still return 1 for the recorded gaps. The original signed Hanford case passes. Rebuild the spectral records in the separate LAL environment as described in [the wave protocol](waves.md).

```sh
build/lunar-rotation/env/bin/python -B -m unittest synthesis.relativity.transfer.test_arrival synthesis.relativity.transfer.test_sky synthesis.relativity.transfer.test_torsion synthesis.relativity.transfer.test_modes synthesis.relativity.transfer.test_variability synthesis.relativity.transfer.test_pattern
python3 -S -m simulator check --case gw170817-hanford-quadratures --json
```

For the next review, keep the full signed measurements and calibration alternatives. At the optical position, preserve the original three-band score independently of sky searches. For the radio comparison, test the fixed nominal light calibration first and retain all alternate tables. Do not select an orbit, mass, screen or day by its target score. In the angular calculation report numerical convergence separately from exact discrete identities. A change to the physical law requires a new executable counterexample or prediction before implementation.
