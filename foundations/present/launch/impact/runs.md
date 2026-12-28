# How to reproduce the clock comparisons

[Findings](README.md) · [Physical assumptions](inventory.json) · [Preceding tests](../runs.md)

## Order of the evidence

First we collected the previous turn, split, bracket and timing reductions. All four matched their earlier archives byte for byte. The contributor supplied a four-page ChatGPT technical note and an archive based on [the previous release](https://github.com/s0m3body-github/relative-infinity-project/tree/b7e7e62916114d79308b6625e5e2cbd9c71292c8/foundations/present/launch). The late window and two lower neighbours were known. The ZIP contained no result for the specified new duration. We [registered the forecast](https://github.com/s0m3body-github/relative-infinity-project/commit/1dc1c9217d2ecb50b18610a159ce5bd2e13eae41) before computing it. Only this interpolation test has that status. The other designs record what was known at each step.

| Input | SHA-256 |
|---|---|
| RI_launch_note.pdf | `6bb997b4510d42655fd96ccf2b3af23b995c7fb5e8f429eb33d0c2cf445d48e4` |
| RI_launch_checks.zip | `4ffb0c1e69f365d1edf081e1995081da7b102951defd13e22fb232f4ad49eded` |

The [launch solver](review/launch_check.cpp), [linear rays](review/train_linear.cpp), [cubic rays](review/train_check.cpp) and [input tables](review/records.txt) give the contributed checks. The tables are concatenated with a FILE header for each original name. No PDF reader or source ZIP is required for reproduction.

The table gives public design receipts on 28 December 2026 UTC, working pins and counts including the dependent reviews. Each study has its own source digests and raw numerical records or sufficient summaries for the declared comparison.

| Receipt | Study | Working pin | Entries | Design and record |
|---|---|---|---:|---|
| [13:41:35](push.json) | present-impact | `7a90ccca` | 79 | [Forecast](protocol.md) · [Replay](check_study.py) · [Results](check.json) |
| [13:46:06](follow-push.json) | present-refine | `ef08ab7b` | 36 | [Plan](follow.md) · [Integration](refine_study.py) · [Results](refine.json) |
| [13:46:06](follow-push.json) | present-identity | `faeba978` | 74 | [Plan](follow.md) · [First probe](identity_study.py) · [Results](identity.json) |
| [13:46:06](follow-push.json) | present-coupling | `9dbb2115` | 74 | [Plan](follow.md) · [Phase links](coupling_study.py) · [Results](coupling.json) |
| [13:53:37](receiver-push.json) | present-guard | `46af525f` | 26 | [Plan](receiver-plan.md) · [Readout](guard_study.py) · [Results](guard.json) |
| [13:55:53](isolate-push.json) | present-isolate | `5924ff17` | 62 | [Plan](isolate-plan.md) · [Equal work](isolate_study.py) · [Results](isolate.json) |
| Shared checks | architecture-review | `5924ff17` | 11 | [Unchanged public reduction](../../regression.json) |
| [13:58:45](speed-push.json) | present-speed | `3c8bb2e7` | 26 | [Plan](speed-plan.md) · [Crossed speeds](speed_study.py) · [Results](speed.json) |

All **388** entries completed across Brain (57), D1 (195) and D2 (136). A missing compiler interrupted 69 initial attempts. They resumed at the same pin with the same inputs. The final classifications were 375 diagnostics, one pass and 12 gaps. The two-layer interpolation misses on three coarse grids and their reflections account for six gaps and the corresponding reduction for one more. The other five came from the existing measurement review. A completed calculation can demonstrate a scientific failure.

## Numerical checks and limits

* **Contributed checks.** Recompiled all three programs. All 63 outputs reproduced within the absolute threshold of 1e−8 over every numerical field. The largest observed difference was 1.17e−10 rounded up. This includes the slow and fast calibration, 24 balanced flights with 22 aperture balances each, 18 linear and 20 cubic flash records. Fourteen additional flights covered the new duration and its reflection.
* **Independent calculation.** The split solver applies a symmetric triple composition with a five-point Laplacian. The [alternative code](refine.cpp) uses classical Runge–Kutta with seven-point sixth-order spatial differences and the [project's edge detector](../shape.py). Both use time step half the pitch. The [new measurements](refine.py) retain all three contours, radii, reflected launches and the upper neighbour 241.875. Enlarging the computational half-width by 160 changed the three withheld values at 1/32 by at most 7.64e−10 in the displayed millionths. The short-flash control at 1/16 was unchanged. These are sensitivity checks, with no rigorous limit on continuum error.
* **Readout.** The [phase test](radar.md) abstained even on some valid motions. The positional check was proposed after seeing the original residuals. The additional manufactured histories are detector trials. A clean decision on them cannot certify a field solution.
* **Coupling.** [The four stored paths](carrier.json) are exactly the forward 1/16 carrier histories in the alternative calculation. They were available before the finer runs completed. The separate oscillator steps refine signal exchange on those same sampled paths. The [cycle ambiguity](synchronization.md) survives.
* **Identity.** Equal probe amplitudes initially cost different amounts of work. Both the original comparison and the [disjoint injection](identity.md) are retained. The inference depends on accessible future radiation. The speed comparison was planned after seeing the phase results.
* **Shared scores.** The architecture review ran before the final speed study. No shared dynamics or measurement routing changed. Its public fields match the existing reduction after sorting keys. There were 1,070 simulator tests, 140 linked tests, 42 archive verifications and three fresh calculations. Eight portable cases retained flags. Each preparation kept 261 cases and 9,284 observations with 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. All 261 stage-survival and 258 ideal digests matched their original records. The [previous arithmetic differences](../../../../simulator/lab/arithmetic.md) affect the narrow Stanford ring, three-cloud gravity and tungsten source. No experimental score changed.

## Independent reproduction

From the repository root use Python 3.12 with NumPy and a C++17 compiler named g++. [Build options](assess.py) include native vector instructions. Allow for last-place differences. The [study definitions](../../../../rip_queue/studies/) specify the input grids. The following examples evaluate individual entries. Use each module's `PARTS` to obtain the complete dictionary of keyed results, including `tests`, before calling its `review`. Temporary binary output stays under `build/impact/`.

```sh
python3 - <<'PY'
from foundations.present.launch.impact import check_study, refine_study, guard_study
from foundations.present.launch.impact import identity_study, isolate_study, coupling_study, speed_study
print(check_study.evaluate("study_4_32_241p8125_1_48")["values"])
print(refine_study.evaluate("pair_32_3869_1_0")["values"])
print(guard_study.evaluate("32_1_0"))
print(identity_study.evaluate("64_1_1_0"))
print(isolate_study.evaluate("64_1_1_0"))
print(coupling_study.evaluate("448_32_1_both"))
print(speed_study.evaluate("64_448_9"))
PY
```

For the independent paired calculation the integer in the third position is 16 times the duration. For the supplied solver the last argument extends the flight beyond the first two windows. The signs in the comparison refer to the launch chart. These are reproducible mathematical experiments within the model. They provide no independent human verification or laboratory data.
