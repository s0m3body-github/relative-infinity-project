# Evidence for the feedback experiments

[Overview](README.md) · [Assumptions](inventory.json) · [External replay](reproduce.py)

## What was fixed, and when?

* [Tracking conventions and circuit questions](https://github.com/s0m3body-github/relative-infinity-project/commit/49c576038a02a3c31d24dbf21e90a5bc0e5b4fb9) preceded the scores. The paper, plots and possible duplication were already known.
* [Lamp and delay tests](https://github.com/s0m3body-github/relative-infinity-project/commit/03cb8ec3af3d97ec276b1ed9e0ef8a3a5874fafe) preceded their runs. The first replay forecast failed on all four initial arrangements. The 64-delay explanation is retrospective.
* [Renewal correction](https://github.com/s0m3body-github/relative-infinity-project/commit/4af4db3c2dff6f67bb126c15be649979f36f7b23) preceded the exact counts. The finite-precision alternative followed the ill-conditioning result.
* [Sleep signal check](https://github.com/s0m3body-github/relative-infinity-project/commit/4b54d6104d52de7e7f8c8b2ff333c583f6c91f40) preceded the new alternation scores. The [fitted comparison](https://github.com/s0m3body-github/relative-infinity-project/commit/32a14cf4af060be46f435f53605ddd182dd2c31f) selected the strongest gap after those scores. No new association with experience was tested.

## Calculations

The three scheduled workers completed 462 jobs including checks and dependent reviews. Revision prefixes identify the working snapshot. The public reproduction contract uses the individual SHA-256 source digests in each reduction. Job records and individual sleep results are excluded. The code replay is a check on reproducibility using the same implementation.

| Study | Jobs | Working revision | Reduction |
|---|---:|---|---|
| gain | 34 | 7f81ed18aa | [Force and phase](loopgain.json) |
| split | 65 | 55b6fa873d | [Named and repeated inputs](loopsplit.json) |
| lamp | 38 | 8318f7b9e2 | [Indication cost](looplamp.json) |
| drift | 56 | 1557337fc1 | [Renewals](loopdrift.json) |
| echo (original) | 41 | 9e49a9ccb6 | [Failed replay forecast](echofirst.json) |
| echo | 41 | 44a7ec44fd | [New timing check](loopecho.json) |
| turns | 41 | 2cc82b0095 | [Screen aggregate](loopturns.json) |
| bounds | 35 | 2774512365 | [Cost examples](loopbounds.json) |
| spectrum | 41 | c9c67ae5ee | [Ordinary covariance](loopspectrum.json) |
| replay | 70 | 56e34fdb3b | [Full replay](loopreplay.json) |

The original four route discrepancies and their review carried gap verdicts. The current [route tests](test_echo.py) keep that outcome as a counterexample. The replay compares the original observed trajectories and reconstructs the original verdict using the earlier forecast, separately from the extended test. The changed expectation is the replayed inbox response at delay 20. The actor remains identical. No other study had execution or review flags in the final run. Passing numerical checks preserve the failures of the human measurement assumptions.

The final replay independently ran 335 comparison arms and 33 unit tests. Numerical summaries use an absolute comparison tolerance of $10^{-14}$ on floats. Exact fractions are stored as strings where needed. Each primary reduction verifies the inputs and expected parts. The voltage reductions share only aggregate audits publicly. Rerunning the supplied code cannot establish an external replication, mathematical priority or a quantum source for any recorded signal.

## Reproduce from the project root

Use CPython 3.12 and NumPy as in the [environment lock](../../../../rip_queue/requirements.lock). The [tracking worksheet extract](tracking.md#source-and-transformation) is included. The prior [detector check](../photons/test_pixels.py) is part of the echo controls.

~~~sh
python3 -m foundations.agency.through.feedback.reproduce gain split lamp echo drift bounds
~~~

For the two aggregate sleep comparisons, first obtain the [public inputs](../pulses/windows.json) with the earlier [extractor](../pulses/acquire.py) using the instructions in [its reproduction guide](../pulses/runs.md). The extractor writes under build. Leave the data in place for the second command.

~~~sh
python3 -S -m foundations.agency.through.pulses.acquire
python3 -S -m foundations.agency.through.feedback.reproduce turns spectrum
~~~

The measurements and their limitations are described with [the eLife tracking comparison](tracking.md) and [the sleep recording comparison](sleep.md). The registered schedules are under [studies](../../../../rip_queue/studies), with names beginning agency-loop. An external replay requires no private scheduler.
