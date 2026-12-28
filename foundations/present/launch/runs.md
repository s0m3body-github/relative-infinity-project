# Evidence for launching and tracking the clock

[Investigation](README.md) · [Assumptions](inventory.json) · [First prediction](protocol.md) · [Earlier studies](../runs.md)

## Order of the tests

We first retrieved the four preceding reductions for the travelling field, edge memory, laboratory access and update stencil. All four agreed byte for byte with their earlier records. The table gives the public receipt for each design on 28 December 2026 UTC, the working revision used on the nodes and the number of entries including dependent reviews. Receipts for follow-ups follow the evidence that motivated them. Each science report includes its source digests, individual readings, review and flags.

| Receipt | Study | Working pin | Entries | Evidence |
|---|---|---|---:|---|
| [11:48:29](push.json) | present-launch | `1b919769` | 146 | [Plan](protocol.md) · [Study](launch_study.py) · [Results](launch.json) |
| [11:52:33](follow-push.json) | present-shape | `2694f526` | 146 | [Plan](shape-plan.md) · [Study](shape_study.py) · [Results](shape.json) |
| [11:52:33](follow-push.json) | present-phase | `4c49b84f` | 136 | [Plan](phase-plan.md) · [Study](phase_study.py) · [Results](phase.json) |
| [11:57:55](long-push.json) | present-duration | `18db4030` | 122 | [Plan](gentle-plan.md) · [Study](duration_study.py) · [Results](duration.json) |
| [11:57:55](long-push.json) | present-angle | `a86d9682` | 52 | [Plan](replay-plan.md) · [Study](replay_study.py) · [Results](replay.json) |
| [12:02:30](turn-push.json) | present-turn | `9fdb570b` | 89 | [Plan](turn-plan.md) · [Study](turn_study.py) · [Results](turn.json) |
| Shared checks | architecture-review | `9fdb570b` | 11 | [Same public reduction](../regression.json) |
| [12:06:02](split-push.json) | present-split | `a0877986` | 56 | [Plan](split-plan.md) · [Study](split_study.py) · [Results](split.json) |
| [12:09:05](bracket-push.json) | present-bracket | `25596529` | 12 | [Plan](bracket-plan.md) · [Study](bracket_study.py) · [Results](bracket.json) |
| [12:13:01](timing-push.json) | present-timing | `e81c48a6` | 75 | [Plan](timing-plan.md) · [Study](timing_study.py) · [Results](timing.json) |

All **845 entries** completed across Brain (82), D1 (394) and D2 (369). The scheduler recorded 770 diagnostics, one pass and 74 gaps. These count jobs, including dependent reviews. Multiple jobs can report the same physical discrepancy. The two timing tests passed and the literal half-unit forecast still failed.

## What failed

* **Launch.** Of 144 flights, 36 lost at least one usable radar window. The [first test](launch.json) also caught the exit into vacuum, and the two primary drives missed both rate and width. Keep the 38 gaps including the review. The [original assertion](https://github.com/s0m3body-github/relative-infinity-project/blob/38f0659de3790fdb6cb6da5f95b790ff5d35557b/foundations/present/launch/test_launch.py) expected 0.7. Its file digest was `1709199d04804b9d72de3f78e07e56edae8123ac76b14dc297b2fe0ffa7a347e`. The current [failure control](test_launch.py) requires 0.35 with the original instrument. The [new test](test_shape.py) requires 0.7 with the extra sample.
* **Shape.** The two primary reconstructions passed. Only 115 of 144 late fits were available. The 27 mismatched packet hashes and the resulting review gap are a distinct issue.
* **Phase and duration.** The weak force and long drive passed their screens. A moving point missed the direction of six intermediate impulses. The [force comparison](phase.md) publishes those errors even though the moving point beat the stationary one on average.
* **Direction.** The original half-unit forecast failed. The [adaptive samples](signs.md) answer a narrower question. The first implementation separated windows by 48 model time units. The [timing control](timing-plan.md) adds the literal 48-tick shift with overlapping windows.

The split study ran 50 tests including the accumulated earlier controls. The adaptive run separately exercised the sign criterion. These are mathematical checks. A successful diagnostic can include a physical failure.

## Numerical reproducibility

All 27 changes of the original packet digest occurred across different classes of worker. The [replay](replay.json) regenerated those flights and carried 113,318 complex samples through 24 choices of phase origin. Packet counts and missing tracks agreed. The maximum absolute numerical difference across the rechecked readings was $5.614\times10^{-13}$ rounded upwards. A common rotation changed fitted quantities by at most $1.066\times10^{-14}$. Both are below the declared $10^{-10}$ tolerance.

Our stronger test failed on **all 27**. Repeating the final angle calculation on a given set of samples did not recover both archive digests. The repeats also ran on a subset of the original worker types. Assigning the discrepancies solely to that step is unjustified.

The [trace](trace.py) in [the duration reversal study](turn.json) repeated one case, `long-0-8`, 32 times while separately varying final angle precision. Both original unrounded packet digests were recovered. Even with identical arguments, the sixth offset in the saved hyperbolic cosine sample differed by one last place, `0x1.2f7aa606e5631p+0` versus `0x1.2f7aa606e5630p+0`. The same pulse cosines also gave two fourth powers at offset 3. Both initial field layers already differed. A control step on identical dyadic site inputs agreed exactly. This locates an earlier difference for that flight. The remaining cases have no such individual attribution.

## Shared measurements

The [public fields](../regression.json) of the architecture review agreed with the previous review after sorting keys. The review was pinned with the intermediate durations, before the final direction and timing studies. Those studies add no shared law or measurement route. There were 1,070 simulator tests, 140 linked tests, 42 archive verifications and three fresh calculations. Eight portable cases retained flags. Both preparations kept 261 cases and 9,284 observations with 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. Five review entries retained gaps. All stage-survival case digests and 258 ideal digests matched their original records. The [known arithmetic differences](../../../simulator/lab/arithmetic.md) affect the narrow Stanford ring, three-cloud gravity and tungsten source. No measured score changed.

## Reproduce the readings

For independent reproduction from the root with Python 3.12 and NumPy, these examples evaluate individual study entries. The [study definitions](../../../rip_queue/studies/) give all inputs. For regular studies, evaluate the module’s `PARTS`, then pass the dictionary of keyed results to its `review`. The angle replay has an extra capture stage. Its archive retains the checksums and derived comparisons. To regenerate the underlying samples use `capture`. Last bits can depend on the machine.

```sh
python3 - <<'PY'
from foundations.present.launch import launch_study, shape_study, phase_study
from foundations.present.launch import duration_study, turn_study, split_study
from foundations.present.launch import bracket_study, timing_study, replay
print(launch_study.evaluate("long-0-32")["late"])
print(shape_study.evaluate("long-0-32")["late"]["fit"])
print(phase_study.evaluate("plus-0-32-0"))
print(duration_study.evaluate("right-448-32"))
print(replay.repeat(replay.capture("long-0-8"), 1.0))
print(turn_study.evaluate("run-248-16"))
print(split_study.evaluate("484-16"))
print(bracket_study.evaluate("1933-32"))
print(timing_study.evaluate("minus-1933-32"))
PY
```
