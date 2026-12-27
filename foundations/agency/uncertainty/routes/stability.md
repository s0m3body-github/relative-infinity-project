# Can yesterday's calibrated fidelity be used on the next trial?

[Quantum return](coherent.md) · [Prospective sensitivity analysis](stability-plan.md) · [Integer certificates](stability.json)

## What a real three-spin experiment measured

[Fortunato et al., Table II](https://arxiv.org/pdf/quant-ph/0210057#page=17) report reconstructed single-qubit entanglement fidelities from nuclear magnetic resonance under strong engineered collective noise. The authors describe roughly 2% statistical uncertainties from state reconstruction. There is no covariance model here. We took the reported entanglement fidelity column directly. The three identity sequences differ in duration. Use the identity of the corresponding duration as the control for each encoded noisy sequence. This is a retrospective comparison that shares apparatus errors.

| Condition | Reported | Ideal minus observed | Duration control minus observed |
|---|---:|---:|---:|
| Unencoded, x | 0.48 | +0.02 | — |
| Unencoded, zx | 0.24 | +0.01 | — |
| Encoded identity, one block | 0.68 | +0.32 | — |
| Encoded x | 0.66 | +0.34 | +0.02 |
| Encoded y | 0.70 | +0.30 | −0.02 |
| Encoded z | 0.67 | +0.33 | +0.01 |
| Encoded identity, two blocks | 0.70 | +0.30 | — |
| Encoded zx | 0.70 | +0.30 | 0.00 |
| Encoded zy | 0.70 | +0.30 | 0.00 |
| Encoded identity, three blocks | 0.67 | +0.33 | — |
| Encoded yzx | 0.66 | +0.34 | +0.01 |

[Numeric inputs](nmr.json) · [All comparisons under `results.nmr`](coherent.json). Single-axis dephasing gives the ideal unencoded 0.50 and depolarization after noncommuting blocks gives 0.25. Ideal encoded propagation gives one. The small additional change under the engineered noise coexists with a large shortfall in absolute fidelity. The paper discusses pulse errors and other decoherence. This experiment neither selected among multiple routes nor supplied independent individual return trials, and does not establish a conditional reliability guarantee for this detector.

## A finite-error design

Use the trusted $d=2$ contact on one port. Assume that after **every** preceding history the null passes with probability at most $x=0.50+\epsilon$ and a usable device passes with probability at least $y=v-\epsilon$. These are hypothetical design inputs including a bound on readout bias. The 0.64 example is illustrative. It is not a confidence limit inferred from the data.

For $y\le x$ an identical law is possible. Otherwise count passes over $N$ attempts, accept above a threshold $k$, reject below and accept ties with a declared probability $r$. Each conditional process can be coupled to endpoint Bernoulli trials using independent uniform variables, so the two binomial endpoints give worst errors for this increasing rule. The independent endpoints themselves belong to the two classes. Their likelihood ratio increases with the count. Taking the largest ratios first is most powerful at 1% false acceptance, including possible fractional use of the last tie. Thus the test is minimax for achieving both errors at most 1% at a given deadline. No free tie-breaking source is assumed for the separate strict-count design. Deterministic controls here restrict the test to a single count threshold.

The [algorithm](stability.py) locates a candidate in floating point and verifies the boundary by integer binomial weights. It checks the preceding randomized budget fails. A longer test can always ignore trailing observations. Starting at that lower bound, it checks every successive budget until a strict threshold succeeds. The JSON scales reported probabilities by $10^{12}$ and truncates **after** exact comparisons. Fractional acceptance on a tie can require a separate physical supplier of randomness.

| $v$ | $\epsilon$ | First randomized budget | First strict count budget |
|---:|---:|---:|---:|
| 0.64 | 0 | 269 | 274 |
| 0.64 | 0.01 | 367 | 367 |
| 0.64 | 0.02 | 529 | 532 |
| 0.64 | 0.04 | 1,472 | 1,474 |
| 0.64 | 0.05 | 3,314 | 3,318 |
| 0.64 | 0.07 | impossible | impossible |

For $v=0.64,\epsilon=0$ the strict rule accepts at least 157 passes in 274 trials. The worst errors are approximately 0.0091533 and 0.0093721. Each trial requires three transmitted spins and a renewed reference. The ideal rule of discarding a port at its first failure no longer applies.

## The same average with a permanently different future

Choose a perfect mode with probability $w=2v-1$ and a completely dephasing mode otherwise. The latter passes the Bell test with probability $1/2$. Suppose either mode stays fixed over the whole run. Renewing this choice independently for each trial gives exactly the same one-contact channel. Even complete single-use process tomography cannot separate the preparations.

For $v=0.64$ the perfect mode has weight 0.28. In the persistent mixture any test of these records with at most 1% false acceptance against the half-pass component has miss probability at least
$$
(1-w)(1-0.01)=0.7128.
$$
This floor holds at every deadline. The 274-trial test misses about 0.713410 on this rival. With renewal it misses less than 0.01. The difference is already accessible in two successive readings. Persistent outcomes have covariance $w(1-w)/4=0.0504$, whereas renewal gives zero. Repeated pairs from independently prepared runs can test the distinction. The [checks](stability_study.py) preserve all short word probabilities through length ten and adverse state-dependent probabilities. Persistent heterogeneity is a constructed counterexample, not a diagnosis of the NMR experiment.
