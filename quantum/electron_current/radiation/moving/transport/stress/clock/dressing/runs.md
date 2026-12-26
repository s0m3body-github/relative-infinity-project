# Reproducing the binding and receiver tests

[Study](README.md) · [Binding derivation](binding.md) · [Receiver derivation](receiver.md) · [Simulator review](../../../../../../../../simulator/lab/dressing-review.json)

## Order of the tests

The [initial protocol](protocol.md) was [on main](https://github.com/s0m3body-github/relative-infinity-project/commit/0aa78bec598972b4c12840e6893791d4b5cea641) before the new calculations. The earlier neutral interaction, the location of the interval zero and the failed 96-site comparison were already known. The first three studies ask whether including an induced binding change helps, which metric component carries the spatial error and whether a physical gate reads the stationary result.

The [switching protocol](switch.md) was drafted after observing early misses during the readout run. Its reference to work in progress describes drafting. The readout reduction finished just before the [public push](https://github.com/s0m3body-github/relative-infinity-project/commit/bb82c341838cd66b557ffabe4ca87d8fb7c4472c). This was a follow-up. Both rise shapes, all four durations and the waiting-time test were fixed before running the switch study. [First receipt](forecast-push.json) · [Follow-up receipt](switch-push.json)

Martin Hajduch supplied the research questions and independent checks. OpenAI Codex prepared these derivations, implementations and reviews. The shared scheduler ran the tests, numerical trials and dependent reductions on Brain, D1 and D2. Each row gives the working revision used on the nodes. Public readers can check the selected code and input digests in each linked record.

| Study and evidence | Working revision | Study ID | Reduction | Jobs including reduction |
|---|---|---|---|---:|
| [bound-dressing](results.json) | `16ba2d6ae050d38d1207d94ca9f8f60776b9307a` | `bf1c892b1b1b4410a9764333adedc53f` | `f76f7a8c01b04e43b4a78f197238972b` | 37 |
| [bound-components](spectra.json) | `996124023bf775c5d76cb99c67398d484d8b1d6a` | `5598bed5e40446b0a249ad00ad075bf3` | `8d2e0370261942ad9ba182563fd0242f` | 53 |
| [interval-readout](readings.json) | `8571770af7b61627f26c74d189b8c1e617e4162e` | `5f8428b109244fc09fd6d99bc8e99fd2` | `6a52cfeedfd7457a9befd336dc29cec3` | 123 |
| [interval-switch](switched.json) | `7d41e11ab3a14aca289ba9e6f1fbdbcc69df40fb` | `c84960913ff94ba0a36fd49329013d24` | `4c22705427a148ddbc247eb5088c6e23` | 123 |
| [architecture-review](../../../../../../../../simulator/lab/dressing-review.json) | `95c03e67e8b194d585ffeaa058d482b511aa566c` | `72ad3120ffbd477b8f17186104299967` | `7a07463f328948d0ac0f352a26ef0c4c` | 11 |

**Excluded launch.** At revision `a92f0692ca848e89866fe36daccf9545e983140c` the [binding study](study.py) lacked the call to its entry point. All 37 jobs of `6294115607874ff2b8ffae2ce72bc20b` exited without scientific verdicts. Reduction `c3b0ba82bd6048029c184560febcfa63` contained no evidence. The first row above is the complete rerun with the call restored. No empty result contributes to the 336 research jobs or 11 review jobs.

## Which checks distinguish the failures?

* **Binding.** Keep the bare multiplier fixed after calibration in each catalogue. Re-solve both levels under signed source perturbations. Check the original force, frozen binding, a one-ended insertion, the critical and supercritical controls, and the proportional scaling witness. Compare the signed linear program with both sides of the interval certificates. The 1.9141% lower limit concerns six level slopes with a free common binding response and fixed conversion.
* **Metric.** Take signed parity differences before differencing the levels. Compare extrapolated spectra and the derivative on the same grid. The residual at the central transfer tracks strain, and the frozen contact leaves an order-one discrepancy. The [earlier missed tolerance](../../transverse/maxwell/runs.md) stands.
* **Readout.** The 120 settings cross ten drives, three transfers and four grids. Recover the fringe from the blank probabilities on separate exposures. Both inactive controls lose the fringe. The dressed preparation meets the stationary tolerance. Every sudden preparation misses it. This reduction retains all 120 flags.
* **Switching.** Reconstruct the step response independently, then keep the detector and clock fixed. The four-period half-cosine bound is below $1.05\times10^{-6}$ across these grids. The simpler check using only the lowest gaps and total absolute weights gives less than $3.35\times10^{-6}$. The linear bound exceeds $10^{-5}$ in 104 settings. This does not imply 104 failures at a particular waiting time. Neither estimate bounds errors beyond first order.

## Review and reproduction

The [full review](../../../../../../../../simulator/lab/dressing-review.json) passed 1,066 simulator tests and 93 study tests. It checked 25 experiment contracts and 178 assumptions. The portable checks read the archived evidence. They do not repeat the eigensolves. Run from the repository root in the public simulator environment.

~~~sh
python3 -S -m simulator.lab verify bound-dressing.v1 bound-components.v1 interval-readout.v1 interval-switch.v1
~~~

Both fresh measurement preparations retained 9,284 observations across 261 cases, with 132 joint passes, 83 joint gaps, 33 reference-only passes and 13 model-only passes. Both have 52 open targets. In each preparation 258 case digests matched the binding checkpoint exactly. The Stanford narrow Bragg, three-cloud and tungsten-source cases differed. The complete ideal report beginning `d529d765` and stage-survival report beginning `dc2f1079` each match a previously [reproduced arithmetic variant](../../../../../../../../simulator/lab/arithmetic.md#whole-register-control). The review retains the scientific gaps. No measured score changed.

For fresh work on the project scheduler, inspect existing studies before launching a replacement. The following commands identify the original pins. Preserve the parent records, checksums, adverse controls and reductions together.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start bound-dressing --revision 16ba2d6ae050d38d1207d94ca9f8f60776b9307a
python3 -S -m rip_queue.client start bound-components --revision 996124023bf775c5d76cb99c67398d484d8b1d6a
python3 -S -m rip_queue.client start interval-readout --revision 8571770af7b61627f26c74d189b8c1e617e4162e
python3 -S -m rip_queue.client start interval-switch --revision 7d41e11ab3a14aca289ba9e6f1fbdbcc69df40fb
python3 -S -m rip_queue.client start architecture-review --revision 95c03e67e8b194d585ffeaa058d482b511aa566c
~~~

The next physical test is to allow the exchanged momentum inside the pair to vary instead of replacing its interaction by the forward contact. It must keep the original flat calibration and derive both the external force and the binding insertion from the same kernel. The present sign proof covers the local approximation. The timed exposure still requires a supplied field, gate and source support.
