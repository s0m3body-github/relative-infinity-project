# What the prepared connection can carry

21 December 2026 · [Protocol](README.md) · [Returned comparison](comparison.json) · [Individual memory readings](memory-check.json) · [Jobs and collection](runs.md) · [Node assignments](node-status.csv)

All 152 jobs completed at `eb8054748303e8618ae169edf141f427380285a6`. Brain ran 76, D1 ran 73 and D2 ran 3. D1 joined the 145 physics inputs in `db266a49a45b43fdae9338950e81e2d4`. Its complete envelope has SHA-256 `61bc1a39aac442960e015a212caecf4cdd882f3a852dc92b73d7fe0e0dc10d01`. The linked comparison contains the data field from that envelope. The automated contact and simulation checks returned no numerical flags. The storage grid needs its own scrutiny below.

## An equal wait gives the wrong decay curve

The Delft group varied the number of attempts to establish a second link while a nuclear spin stored one of six test states. They also replaced the attempts with waits of the same duration. The measured quantity here is the length of the spin's Bloch vector, a measure of how much polarization survives. The trials test memory in the hardware. They do not measure an additional physical connection directly.

For the four transverse inputs with a protective pulse, [Hermans et al., supplement IV and Table IV](https://arxiv.org/pdf/2110.11373#page=19) already reported similar characteristic decay counts but different shapes. Their characteristic counts are 5,327 ± 319 active and 5,239 ± 163 idle. Their shape exponents are 1.13 ± 0.11 and 1.94 ± 0.16. Transferring one curve to the other condition tests where this matters.

| Calibration → target | Attempt slots | Prediction | Observed | Prediction minus observed |
| --- | ---: | ---: | ---: | ---: |
| Idle → active | 1,000 | 0.849 | 0.778 ± 0.028 | +0.070 |
| Active → idle | 1,000 | 0.753 | 0.838 ± 0.021 | −0.085 |
| Idle → active | 2,000 | 0.757 | 0.619 ± 0.031 | +0.138 |
| Active → idle | 2,000 | 0.628 | 0.724 ± 0.025 | −0.096 |

The table shows the 161-point stretched exponential fits with fully correlated errors across input states within each wait. Signed differences use unrounded values. At 1,000 slots the idle-fit training band is [0.835, 0.863], and the active-fit band is [0.731, 0.773]. Both miss the respective two-width target bands. The disagreement in both directions survives the 81 and 161 grids at all three tested correlations. The 41 grid loses the 1,000-slot exclusion in the idle-to-active direction under full correlation. At 5,000 the two transfers both fall inside the target bands for this error assumption. The two samples reuse the same underlying measurements. A statement about all times or a joint significance would need more covariance information.

The actual protocol caps generation at [1,000 attempts](https://arxiv.org/pdf/2110.11373#page=2). Longer sequences diagnose the memory. They cannot be treated as observations of successful teleportation at those waits. Without the protective pulse the contrast is weaker and the error conclusions depend on the assumed correlations. Keep the two Z preparations separate. The active-to-idle Z prediction misses at 2,000 even under full within-wait correlation with the pulse.

For Hajduch's model a clock that reads only elapsed slots while ignoring the driven operations misses this effect. A physical description has to specify what the attempts change. The authors describe phase accumulation, refocusing and decoherence during control. A finite local capacity is one possible model input. These data do not isolate it from conventional disturbance.

## What survives a weak reading?

The lower two-width bounds on S₁ + 2 S₂ exceed the restricted full-projection lottery limit by 0.763, 0.642 and 0.567. This excludes a particular model of a weak measurement as a lottery between no read and a complete projection. It says nothing directly about whether a fully used teleportation resource can be used again.

At 24 bits the largest score difference between the assumed pointer overlap and the matrix calculation is 1.41 × 10⁻⁷ or less. They share the two Schiavon misses, even after calibration on the first reader. The delayed-choice calculation also converges, with the two conditional fidelities 0.704 and 0.401 within the measured bands. The [first readings](runs.md#first-returned-readings) remain the appropriate comparison. Sorting old records can explain these particular selected statistics. It does not expose a remotely chosen label at an earlier time.

## A local spin and a local clock must be checked together

In the hypothetical shortcut simulation the remote sign affects the encoded spin and a local binary workload probe. Both single records can be uniformly random. Their product can carry the sender's choice if the probe sees the same sign. The table gives the difference in probability of a positive product for positive versus negative sender input, with sampling errors over eight matched seeds.

| Assumed probe coupling | Signed product contrast |
| ---: | ---: |
| −0.01 | −0.00305 ± 0.00039 |
| 0 | +0.00005 ± 0.00041 |
| +0.01 | +0.00307 ± 0.00043 |

At +0.01 the separate spin and probe contrasts were −0.00030 ± 0.00050 and +0.00017 ± 0.00025. The signed joint result follows the stipulated coupling times the calibrated visibility. Its magnitude is conditional on the original receiver simplification. It is an implementation check and a constraint on any proposed hidden mechanism. No observed early channel or measurement of this coupling enters the calculation. The second-use alternatives assume consumption, retention or replenishment. No observed second-use result selects one.

For a spatially silent connection, require the distribution of **all accessible local records together** to be unchanged by the new remote choice before the ordinary message arrives. Testing each marginal alone leaves this loophole.

## Three-node receiver and independent frame check

The original receiver multiplies X by X, Y by Y and Z by Z on the two links. A common extra attenuation fitted to the pooled conditional Z reading gives 0.628 in X against 0.752 ± 0.017. It undershoots both signs individually. Both the unmodified calculation and the [first comparison](runs.md#first-returned-readings) remain available.

The [source archive](https://doi.org/10.4121/16645969.v1) uses a Hadamard to map Bob's qubit to memory. It applies rotations conditional on both detector results and transforms Alice's axes at the end. Swapping the labels X and Y in the original comparison did not implement that circuit. The [frame audit](frames.py) traces the two four-outcome measurements and retains outcomes 00 and 10 in memory-first order, including misclassification before selection. The archived calculation permutes the fresh input and Charlie's stored qubit before its second measurement. Follow that order and the actual correction table. Read [Tables VIII and IX](https://arxiv.org/pdf/2110.11373#page=23) for device settings and the published aggregate infidelity of 0.305.

Keep the original two-link correlations in a Bell-diagonal approximation for the direct comparison. Check the mean and four herald choices. Compare the rotated calculation without extra noise, the same pooled Z calibration rule in the rotated axes, and the published device errors with no additional fit. The optical source control reconstructs the authors' independently specified single-click matrices and double-excitation filtering as a separate input. It uses their arithmetic average over storage slots 1 through 999. Read 15 ns conditional fidelity and all six signs before drawing conclusions from an average. Error widths on the readings omit apparatus parameter uncertainty. This retrospective diagnostic tests the implementation of the detector model shared by candidate and reference. No new law is fitted.

Job `71e6b25f3a734cf1b4925d551f0e6c30` at `7807bcb13dd74773bd3d8da3042bcc1bb5d587e8` completed separately. D1 passed the five [invariant checks](test_frames.py) covering perfect and scrambled links, rotation symmetry, normalization and the original X miss. Brain produced the [receiver comparison](frame-check.json). The verified envelope SHA-256 is `35b16f126ea418e88f3cd0f5c1371741bab21293c7e502819afc10064e4ff4aa`.

| 15 ns conditional receiver | X | Y | Z | Average | X residual in measurement widths |
| --- | ---: | ---: | ---: | ---: | ---: |
| Archive | 0.7524 ± 0.0174 | 0.6534 ± 0.0189 | 0.7008 ± 0.0186 | 0.7022 ± 0.0106 | |
| Original link product, Z calibration | 0.6284 | 0.6283 | 0.7008 | 0.6525 | −7.13 |
| Device rotations, same links, recalibrate on Z | 0.6990 | 0.6597 | 0.7008 | 0.6865 | −3.07 |
| Device errors, same links, no Z fit | 0.7039 | 0.6496 | 0.6867 | 0.6801 | −2.79 |
| Optical source and device errors, no Z fit | 0.7158 | 0.6708 | 0.6998 | 0.6955 | −2.11 |

The first two predictions isolate the circuit change under the same calibration procedure. Both use the same measured two-link correlations and the same pooled Z target. The fitted gain changes when the axes change. The last row is a conventional calculation with a different source description. It reproduces the authors' aggregate fidelity to the printed precision. That row puts all six individual readings inside two quoted widths. Both X signs are low, and the pooled X reading with its narrower uncertainty still misses. The pooled result reuses the two signs. Do not count it as a seventh independent measurement. No joint significance follows from these conditional residuals.

The original X miss was partly a detector mapping error. Retain the remaining miss in both source descriptions. Before treating it as evidence for different dynamics, propagate uncertainties in the optical source, rotations, selection and readout on the same measurement window. Require any proposed physical update to pass through the same circuit.

~~~sh
python3 -S -m rip_queue.client status 71e6b25f3a734cf1b4925d551f0e6c30
python3 -S -m rip_queue.client fetch 71e6b25f3a734cf1b4925d551f0e6c30
~~~

## Regression controls

All nine production checks and all 968 simulator tests passed. Each measurement replay retained 131 joint passes, 83 joint failures, 33 reference-only passes and 13 candidate-only passes over 260 cases. Both priority replays retain 52 open components. The simulator still contains these discrepancies. A passing test run verifies the recorded outcomes.
