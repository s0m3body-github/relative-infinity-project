# Record of the first agency investigation

[Results](README.md) · [Dependency inventory](inventory.json) · [Study contracts](../../rip_queue/studies/) · [Numerical environment](../../rip_queue/requirements.lock)

26 December 2026. Working revisions identify the order of predictions, interventions and corrections. The public selection carries the source, issued failures and reductions together. Use the source digests in each reduction to identify inputs. These are internal registrations. The report study used a figure already inspected.

| Study | Working pin | Scheduled slots | Evidence |
|---|---|---:|---|
| agency-rule | `764cdd9b` | 32 | [Rule and stations](rule.json), both rules, quarter-step grid, 8,192 path probabilities |
| agency-loop | `34c5050c` | 43 | [Gate interventions](loop.json), two rejected forecasts |
| agency-echo | `c7f8955f` | 35 | [Same forward state](echo.json), 644 unitaries, 46,368 returns |
| agency-time | `a11c25db` | 27 | [Marker model](timing.json), 9,600 comparisons |
| agency-clock | `fc75c2cb` | 43 | [Hamiltonian](clock.json), 320 intact and two broken |
| agency-reports, first | `0b24d820` | 9 | [Touching intervals](issued/pcist-32.txt), failed worker and blocked reduction |
| agency-reports, corrected | `3adfca56` | 9 | [Selected report bounds](thresholds.json), all six tolerances and panels |
| agency-forecast, first | `56d38d6a` | 66 | [Scalar failures](issued/forecast-v1.json), complete batch enumeration |
| agency-forecast, corrected | `51089c3c` | 66 | [Port and cell interventions](forecast.json), same batch results for every mask |
| architecture-review | `a11c25db` | 11 | [Regression extract](regression.json), shared code unchanged |

Of 341 scheduled slots, 340 ran on Brain (70), D1 (134) and D2 (136). There were 339 completed jobs, one failed worker and one failed dependency that never started. Each issued slot has one scheduler attempt. Both corrected versions were new pinned submissions. Completed jobs include nine gap verdicts across historical regression, the original forecast tests and their reductions. Test counts overlap. A completed computation can refute the proposed law.

## What was known when

* `a33cb3cf` fixed the [learning](protocol.md) and [two-module](loop-protocol.md) tasks. `ff472704` added the [replacement forecasts](replacement.md) after the learning results. Two of three [forecast tests](forecast_replacement.py) failed as preserved. The phase cancels and the donor cannot generally return clean while keeping the decision. [Current regressions](test_extension.py) check both.
* `2c7ff1ba` fixed the [stronger replacement](extension.md) and [duration](time-protocol.md) tests following that failure. In the echo evidence `fringe` uses $\rho_{00,11}/\sqrt{p(1-p)}$. The learning and loop evidence uses $2\rho_{11,00}$. Conjugate and account for normalization before comparing the imaginary parts. The echo check compares the actual blank-input columns and also tests replacement on the matrix units. Its dephasing control evaluates the phase-flipped branch, allowing the two signs to be mixed. Random extensions use seeded complex QR as probes, with no inference about their frequency in nature.
* `0414aacc` fixed the [clock](clock-protocol.md) and [report](report-protocol.md) checks. The old [threshold code](issued/reports.py.txt) and [tests](issued/test_reports.py.txt) omit a forced tie. Keep the 32-pixel adverse result. The failed run never produced a complete reduction.
* `7cf3bcd1` fixed the [six-round predictions](forecast.md). The [first implementation](issued/prediction.py.txt) shifted NumPy scalar inputs into a wider integer type and could not write them into the byte accumulator. The corrected version uses signed 64-bit integers throughout. All 64 batched result objects were identical before and after the change. To replay an issued failure substitute only the corresponding text snapshots for their same-named Python sources in a disposable copy.

## Reproduction

The project nodes use the named studies with paired run and score recipes. The following portable commands also work from the project root in an independent numerical environment with NumPy and SciPy. No live queue is required for these checks.

```sh
python3 -m unittest discover -s foundations/agency -t . -p 'test_*.py'
python3 - <<'PY'
from importlib import import_module

for name in ("rule", "loop", "echo", "time", "clock", "report", "prediction"):
    m = import_module("foundations.agency." + name + "_study")
    rows = {p: m.evaluate(p) for p in m.PARTS}
    audit = m.review(rows)
    failed = {p: row["flags"] for p, row in rows.items() if row["flags"]}
    assert not audit.get("flags")
    if name == "loop":
        assert set(failed) == {"forecast"}
        assert {k.split(".")[-1] for k, _ in failed["forecast"]} == {
            "test_mask_is_not_replacement", "test_phase_inversion"}
    else:
        assert not failed, failed
    print(m.NAME, audit)
PY
```

The second command deliberately runs the refuted expectations and should report the two assertion failures in its inner test runner. Compare `audit`, `results` and `flags` with the files above. Floating-point tolerances are $10^{-11}$ in the circuit comparisons and $10^{-10}$ for the Hamiltonian. The mask and threshold comparisons use integer counts. The analytical statements and the numerical checks are distinct. These calculations are internal reproductions, with no independent experimental verification.

## Shared controls

The concurrent architecture review ran 1,070 simulator tests and 140 study tests. Of 45 versioned studies, 42 were archive checks. The emitter ring, emitter angle and microwave comparison were fresh calculations. Eight studies retained flagged controls. No replacement received removal credit. Both measurement replays preserve 132 joint passes, 83 joint gaps, 33 reference-only and 13 candidate-only cases. Stage survival matches 261 historical case digests. Ideal matches 258 and retains the earlier `stanford-ring-bragg-narrow`, `three-cloud-gravity-phase` and `tungsten-source-phase` discrepancies. The review predates the last three dedicated studies. Their own reductions cover their code. None of those measurement scores tests subjective experience.
