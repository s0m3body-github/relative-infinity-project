# Record of the experiments

[Study](README.md) · [Inputs and open assumptions](inventory.json) · [Parent experiments](../runs.md)

These are mathematical controls for the [simulator programme](../../../../simulator/programme.md#keep-two-assessments). There is no new empirical level, historical score, verified shared removal or withheld laboratory transfer. The position comparison reproduces existing predictions on the same inputs, including their gaps. The [four measured maps](../walks.md) concern prepared pairs. The new record and stream claims require distinct measurements. The transfer to classical motion changes the mechanism while preserving a task.

## Which numbers were known?

The first prediction followed the earlier work on formation. The intermediate level was proposed before the first direct reduction was read. The exposure target was set after inspecting the direct pulse. Both exchange studies share a plan, with their feedback also using the [stream task](sequence-plan.md). The timing study follows the first deterministic miss. Motion follows the control that lost the parity contrast when M moved. The linked GitHub events date the predictions. These are development studies. Working commit identifiers differ from the selected public history.

| Scheduled study | Working pin | Jobs with review | Evidence |
|---|---|---:|---|
| memory-write | c3e0b189 | 37 | [Plan](protocol.md) · [push](plan-push.json) · [record](writes.json) |
| memory-binary | 72b6aeb5 | 43 | [Plan](binary-plan.md) · [push](binary-push.json) · [record](binary.json) |
| memory-link | ad73541e | 47 | [Plan](link-plan.md) · [push](link-push.json) · [record](links.json) |
| memory-sequence (issued) | 97bfaaab | 46 | [Plan](sequence-plan.md) · [push](sequence-push.json) · [record](sequences-first.json) |
| memory-sequence | c656a6ba | 46 | [Plan](sequence-plan.md) · [push](sequence-push.json) · [record](sequences.json) |
| memory-swap | 09a7560a | 58 | [Plan](swap-plan.md) · [push](swap-push.json) · [record](swaps.json) |
| memory-loop | 98046806 | 62 | [Plan](swap-plan.md) · [push](swap-push.json) · [record](loops.json) |
| memory-order | e092ff2b | 34 | [Plan](order-plan.md) · [push](order-push.json) · [record](order.json) |
| memory-timing | 1aa39183 | 38 | [Plan](timing-plan.md) · [push](timing-push.json) · [record](timing.json) |
| memory-motion | 30aab2e8 | 30 | [Plan](motion-plan.md) · [push](motion-push.json) · [record](motion.json) |
| architecture-review | e092ff2b | 11 | [Shared checks](../../../../simulator/lab/README.md) · [record](../../../../foundations/agency/regression.json) |

Every study finished. Review of the first pulse sequence found a numerical defect despite passing the five tests. After 16,384 pulses a probability reached 1.0000000000000213. One replay had a negative change probability of order $10^{-17}$. Keep the [issued calculation](https://github.com/s0m3body-github/relative-infinity-project/commit/86d54bd586e5e7307d217b9d44f92cb34b2ac7fc) and [original output](sequences-first.json). Normalize the entire nonnegative vector after multiplication, **including** parked outcomes. The corrected run also tests a phase and an unread copy during reversal. It preserves the 1,024-pulse result at the reported precision.

## Independent checks and limitations

* [Direct conversion](test_write.py) and [intermediate level](test_binary.py) include separate sparse Hamiltonians, exact parity and phase checks, an isolated visitor and the transfer circuit. The finite-gap device can leak into the nominally dark port. A zero is proved only for the ideal direct conversion.
* [Hopping modification](test_link.py) retains the full conjugation and additive laws, four calibrated walks, the two-time position probe and the mismatched coherent preparation. The original figure streams are not needed to replay the archived predictions. [Figure reproduction](../runs.md#reproduce) is separate.
* [Fresh pulses](test_sequence.py) and [interventions](test_loop.py) include path expansion, two-packet evolution, complete population and spin-density reductions, erased and rotated controls. The maximum error of the exchange recurrence against matrix powers was $3.11\times10^{-14}$.
* [Visitor exchanges](test_swap.py) and [mobile carrier](test_motion.py) compare relative motion with all three physical coordinates. The moving study checks free translation separately and uses an independent Fourier wave for the aligned spin at zero energy. The maximum discrepancy there was below $2.43\times10^{-13}$. The largest norm, exchange or energy diagnostic in the new mobile trials was below $8\times10^{-13}$ and reversal error below $1.21\times10^{-13}$. The unmodified fast control has a large seam signal at 512 sites. Keep it alongside the two larger sizes.
* [Order](test_order.py) and [timing](test_timing.py) check every bit and mask on the stated grids, integer multiplicities, perturbations, the local record and exact reversal. The large timing count is a sum over branches. Only the explicit trajectories are stepped and reversed separately.

The quantum propagators use the [Chebyshev tail bound](../runs.md#numerical-checks) with an enclosing spectral interval. Direct spin sectors include the extra signed shift, and the detuned block uses the extrema of its two local eigenvalues plus the kinetic bound. For the mobile contact exchange, the visitor links have norm 1 and carrier links at most 2, hence a kinetic bound of 8 plus any idle toggle strength. These bounds cover truncation in exact arithmetic. Floating-point drift, finite ring and packet preparation are checked separately. Neither tail bounds nor time reversal calibrate the proposed spin interactions.

The shared architecture review at the first deterministic revision ran 1,070 simulator and 140 associated tests. Its extracted results match [the existing regression record](../../../../foundations/agency/regression.json) byte for byte. Of 261 cases and 9,284 observations per preparation there were 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. Stage survival matched all 261 digests. Ideal matched 258 with the documented [Stanford narrow, three-cloud and tungsten-source variants](../../../../simulator/lab/phase-replay.json). Both measurement jobs, both priority jobs and the combined review retain gap verdicts. There are 52 open targets per preparation, eight flagged experiments of 45 and no removal credit. The later timing and movement studies use their own tests. They do not change shared routing.

## Reproduce

Use the [scheduler definitions](../../../../rip_queue/studies/) and [dependencies](../../../../rip_queue/requirements.lock). Each study runs the test part, the grid and the dependent review. Each archive contains trial results, input digests, code digests, review and flags. Compare the absolute differences in nearly dark channels. The following is the body of an independent replay in a compute environment, from the project root. Project jobs use the shared scheduler. Keep the archived inputs in place and use the issued revision for the first sequence.

```python
from importlib import import_module
from pathlib import Path
import json

root = Path("quantum/energy_exchange/assembly/memory")
for name, data in [
    ("write", "writes"), ("binary", "binary"), ("link", "links"),
    ("sequence", "sequences"), ("swap", "swaps"), ("loop", "loops"),
    ("order", "order"), ("timing", "timing"), ("motion", "motion")
]:
    module = import_module("quantum.energy_exchange.assembly.memory." + name + "_study")
    saved = json.loads((root / (data + ".json")).read_text())
    rows = {part: module.evaluate(part) for part in module.PARTS}
    audit = module.review(rows)
    assert rows.keys() == saved["results"].keys()
    assert not audit["flags"] and all(not row["flags"] for row in rows.values())
    print(name, "new", audit, "archived", saved["audit"])
```
