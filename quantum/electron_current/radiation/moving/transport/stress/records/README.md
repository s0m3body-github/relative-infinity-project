# Binding stress and external gravity · Evidence ledger

**Later test.** The [separate lapse and strain calculation](../../../observations.md) adds [147 signed doublets](metric.json) under a [new protocol](../metric-protocol.md). The four original studies and their unresolved controls follow.

[Findings](../README.md) · [Derivation](../derivation.md) · [Earlier transport controls](../../records/README.md) · [Simulator verification](../../../../../../../simulator/lab/README.md)

## Order of the tests

On 26 December 2026 the team published three forecasts before running the corresponding comparisons. The [supplied note](../reference/RI_stress_note.pdf), [code](../reference/RI_stress_check.py) and [grid](../reference/RI_stress_grid.csv) already contained numerical linear responses. The finite-field spectrum was the new test. The next two forecasts used the results of preceding stages.

| UTC | GitHub main | Scope |
| --- | --- | --- |
| 00:33:43 | [8ed505c](https://github.com/s0m3body-github/relative-infinity-project/commit/8ed505c695bb1f7eaa253959d1f88802c8a333a6) · [receipt](../forecast-push.json) | [Continuum, pitch, tensor checks and signed doublets](../protocol.md) |
| 00:40:17 | [08a5727](https://github.com/s0m3body-github/relative-infinity-project/commit/08a572790350dd669fc5ed1ac453cecea1f8daae) · [receipt](../challenge-push.json) | [Larger ring, interval, weak binding and very large transfer](../challenge.md) |
| 00:44:00 | [36c1818](https://github.com/s0m3body-github/relative-infinity-project/commit/36c181817f81e50377b4b82c6d28a6556da5b5bf) · [receipt](../pitch-push.json) | [Vary the prepared state and external source independently](../pitch.md) |

## What the reductions found

* [Linear response](stress.json) reproduced 45 grid points. The separate integration differed by at most $6.12\times10^{-13}$. The largest tensor residual across three frames was $1.12\times10^{-15}$ or less. The individual spatial stresses were $-0.07016978997$ and $+0.07016978997$. Omitting the binding term leaves the first contribution uncompensated. The uniform clock check differed by at most $6.35\times10^{-10}$. At pitch $1/64$ the zero shift divided by squared pitch was 0.00213315583, falling to $1.47\times10^{-9}$ or less with the proposed matching term.
* [Finite fields](splitting.json) produced 504 parity doublets on 72 grids. Reversing the field interchanged the parity branches to within $6.67\times10^{-16}$. The smallest separation from the free threshold exceeded 0.01184. The static stability margin exceeded 2.218 in the reduced model. **One volume criterion failed.** At transfer 2.65 and curvature coefficient 1/2, going from 64 to 128 periods changed the slope by $2.13923\times10^{-6}$ against a $2\times10^{-6}$ limit.
* [Larger box and interval](interval.json) preserved that failure and found a change of $1.38\times10^{-11}$ or less from 128 to 256 periods. At the minimal zero the normalized energy interval has continuum responses +0.17353516 and −10.55326249 for the two laws. **Both pitch criteria failed.** Going from 24 to 48 sites per period changed them by 0.000060006 and 0.000060589 against a 0.00005 limit. The calculation uses two nearby binding strengths. It does not simulate a physical transition.
* [Pitch controls](pitch.json) passed all eight new comparisons on 48 and 64 sites per period. At 64 sites the absolute errors for the two laws were 0.000011245 and 0.000011248 without correction, 0.000011242 and 0.000011247 with preparation alone, and below $3\times10^{-9}$ with source correction alone. The comparison with both changes reached $4.93\times10^{-9}$ or less. These are floating-point estimates. The calculation resolves the leading error. It cannot rank the two smallest remainders reliably.

The four studies used 135 jobs including reductions. Each file retains input digests, source digests, unrounded results and adverse flags. A completed job can report a scientific gap. The following pins identify the scheduler's research checkout.

| Study | Research revision | Study ID | Reduction ID | Brain / D1 / D2 |
| --- | --- | --- | --- | ---: |
| emitter-stress | `bdc5784859fdec2fa1a2011aa2e02ce63df49b04` | `b8449b9267764c779fb429297521c8d0` | `3bcde490969b48c791fa2685ea580de7` | 0 / 8 / 7 |
| emitter-splitting | `c07f7d1e176fa25f479d080ffd7bb6a2e69c85a7` | `5277bea3b6144e0b940a11618fdeebaa` | `54ac319c69764d8fab959cdb0c487cc9` | 8 / 38 / 28 |
| emitter-interval | `e35995aca461b433620f9ee96d87a0599a5cd37b` | `ad52893d32a44cc49b8183782d0673f5` | `be44e4946382474db14da7f2370a063b` | 1 / 8 / 6 |
| emitter-pitch | `27ddaf92aa32447fbee9696f18cbc963cf1149c4` | `dafcca874e294273a277d0555ba56e16` | `2fe837a78f6e4e28b7ee898c31a0680d` | 9 / 14 / 8 |

## Reproduce from the public checkout

From the repository root, an external reviewer can check the versioned evidence with standard Python.

```sh
python3 -S -m simulator.lab verify emitter-stress.v1 emitter-splitting.v1 emitter-interval.v1 emitter-pitch.v1
```

For a new integration use Python 3.12 with NumPy 1.26.4 and SciPy 1.16.3. Run each module from the root. The follow-ups read the issued controls from the preceding experiments. Keep the two parity labels fixed when inspecting each returned field sample.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
p=quantum.electron_current.radiation.moving.transport.stress
python3 -m unittest "$p.test_stress" "$p.test_ring" "$p.test_edges" "$p.test_pitch"
python3 - <<'PY'
from quantum.electron_current.radiation.moving.transport.stress import study, splitting, challenge, pitch
for experiment in (study, splitting, challenge, pitch):
    rows = {key: experiment.evaluate(key) for key in experiment.PARTS}
    print(experiment.__name__, {k: v["flags"] for k, v in rows.items() if v["flags"]})
    print(experiment.review(rows))
PY
```

The project's runs use the shared scheduler. Independent specialist review, physical measurements and the evolution of the gravitational source are outside these tests.

## Measurement register at this checkpoint

The first review `71de98ec5c5f4c35ba9e6b24a7c06749` at `eae11cba` stopped at a malformed checksum field in the unpublished pitch contract. The corrected contract left the data unchanged. The second review `1dbafffef0fd48cca2f41bb5b08af648` at `4d7d4728` rejected a comparison of dispatchers on different hosts. [Audit 4de51cca](history.json) found the same three known case differences in both preparations. The archived differences include a zero change in the Stanford reading and shifts of about $2.22\times10^{-12}$ and $7.05\times10^{-11}$ quoted errors for the three-cloud and tungsten cases. Their cause remains open.

The [paired review](review.json) at `a07f7fad78ce5b04088c8a728a14cbec114b073c` ran the two dispatchers in fresh interpreters on the same host per preparation. Study `dd1e7091b9d1467088e20938b665dc63`, reduction `42c796c656dd407ca7548bca0295a51a`, passed 1,035 simulator tests and 35 domain tests. Both dispatchers agreed on all 261 full reports in each preparation. The ideal preparation retained the historical digest gap. Stage survival matched its historical aggregate. Each register covered 9,284 observations with 132 joint passes, 83 joint gaps, 33 reference-only passes and 13 candidate-only passes. Mathematical gravity tests add no measured passes.
