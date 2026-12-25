# Can a better mirror make a worse clock?

**Relative Infinity™ · 25 December 2026 · Universal physics simulator**

**Follow-up · [What does the receiver remember?](../observer/README.md)** A physical memory can influence the next encounter. The [excitation and recoil comparison](../observer/mechanics.md) and [microwave estimator audit](../observer/microwave.md) preserve this study's original controls.

[Original two clocks](../README.md) · [Derivations and limits](mechanics.md) · [Microwave comparison](microwave.md) · [Assumption inventory](inventory.json) · [Protocols, runs and replay](runs.md)

**Yes, for a clock that marks a tick when an internal excitation exceeds a fixed threshold.** In this model, two free bodies exchanged a pulse eight times through their own radiation. Increasing the coupling improved the return energy but weakened the signal inside the receiving body. A sensitive counter kept ticking after a less sensitive reader fell silent.

## The decisive comparison

A pulse starts between two initially quiet bodies. Each carries an oscillator coupled to a one-dimensional wave field. Matter moves under the imbalance in momentum flux. Radiation can escape either way. The evolution receives no reflection direction, target return energy, ideal hit times or new pulse between encounters. We supplied the original pulse, the oscillator law, clock calibration and ideal readouts.

After seeing results at couplings 16 and 64 we [fixed an intermediate threshold and two unused couplings](https://github.com/s0m3body-github/relative-infinity-project/commit/f83c730e4f4f096dd7d9088fa8babae8d0e7566f). The launch energy was 0.01, both masses one and the initial separation 512. The clock read until 38 separation units of elapsed left proper time.

| Measurement | Coupling 24 | Coupling 48 |
|---|---:|---:|
| Eighth incident energy at left, signed error from the ideal pulse | −10.97% | −3.04% |
| Largest absolute deviation from the ideal energy–clock product | 7.88% | 2.17% |
| Peak energy stored in the left oscillator | 0.00004327 | 0.00002169 |
| Did the sampled energy reach 0.000030? | Yes | No |
| Ticks at the original 0.0000001 threshold | 8 | 8 |

[Both resolutions](mirror-threshold.json) agreed on the decisions. The maximum relative change of either peak was below 3.5 × 10⁻⁸. This tests a numerical interpolation and a sampled switch. The switch setting was chosen using earlier runs. It is neither an independent laboratory calibration nor a continuous-time enclosure of a numerical trajectory.

**Why this can happen.** The inward field amplitude in the receiver frame is proportional to the oscillator velocity times the coupling amplitude. The same radiation can therefore require less motion of the oscillator as coupling rises. In the [finite-horizon argument](mechanics.md#strong-reflection-and-the-loss-of-a-visible-tick), the oscillator energy decreases at least as fast as a constant times 1/g for a fixed smooth input as g grows. The wave can still return. This analytical extension needs independent review.

## Which record counts as a tick?

The initial comparison [assigned windows using the ideal packet history](return-protocol.md). A window is counted if the integrated incident rest energy is at least 10⁻⁸ of the launch energy. This gives a useful energy comparison, but even faint radiation can pass that gate. Window counts alone cannot establish identifiable returns.

The [local counter](counter-protocol.md) received only the left material energy and local clock. It triggered at 10⁻⁷ and rearmed at 10⁻⁸. The reviewer compared the intervals only after counting. No launch time is available to this counter. Eight ticks give seven intervals.

![The local counter sees zero, five, six, eight and eight ticks as coupling rises. The energy–clock product drops most at coupling 16.](clock.svg)

* At g = 1 and L = 512 all eight windows contained enough incident energy. The primary counter registered **six ticks**. Dividing both thresholds by four gave seven. Window occupancy and detector response answer different questions.
* At g = 64 and L = 512 all three threshold choices gave eight ticks. The seven primary intervals differed from the ideal elastic clock by at most **0.6051%**. Shortening L to 128 increased that error to **2.2321%**. Timing depends on the readout.
* At g = 0 there was no return. At 0.25 the primary counter gave five ticks in either box. [All counts, upcrossings, resets and numerical checks](mirror-counter.json) include the weaker cases.

The clock is a physical process with a partially idealized observer. Reading oscillator energy, keeping a persistent count and assigning a calibrated proper time still require apparatus assumptions. The counter does not load the oscillator.

## Testing the proposed invariant and the directional obstruction

For instantaneous, lossless reversal, the energy of an incident packet in the target's pre-impact rest frame times the corresponding interval on the **opposite** clock equals 2Lk. A [light-cone proof](mechanics.md) gives the result in both directions. The original histories contain 120 complete products. The final reverse interval of each launch needs one additional right arrival. The [extended check](mirror-packets.json) covered all 128 with maximum relative error 2.11 × 10⁻¹⁵. The recurrence determinant was checked separately in rational arithmetic. In the strong equal-mass preparation the eighth right arrival has energy 0.00199480 and the left interval is 10.02608.

Every target requires eight distinct squared-mass increases in its eight encounters. A unique sharp level cannot absorb the entire isolated packet on all eight visits. For a binary pair prepared with identical total four-momentum, erasing the arrival direction from **all** available state limits perfect-direction guessing to half success under equal priors. One retained bit is necessary and sufficient given a reversal policy. The field solution avoids the erasure step through continuing coherent interaction.

For the separate [prescribed storage control](../../../../../simulator/reflector.py), a freely drifting excitation stores a direction tag and waits proper duration τ. All five first intervals agreed with 2L + τ√(1+2k/M). At τ = 1 the prediction and result were 3.00995049 for L = M = 1 and k = 0.01. The returned energy remained 0.00980392. Storage already breaks the uncorrected product. The zero-wait run reproduced all archived hit times, positions and local oscillator readings in the comparison chart.

## The phase control

[One free oscillator](mirror-field.json) driven by opposite matched pulses of individual energy 0.01 and duration 16π reached the following peak internal energies. Both pulses have the same carrier frequency. Varying their phase changes neither incident energy nor net momentum.

| Relative phase | Fixed support | Free recoil |
|---|---:|---:|
| 0° | 0.00414715 | 0.00414715 |
| 90° | 0.00207357 | 0.00207245 |
| 180° | 0 | 0 |
| 180° plus 0.01 radians | 1.04 × 10⁻⁷ | 1.04 × 10⁻⁷ |

The supported half response is exact in this linear model. Recoil changes the quadrature result slightly. At perfect opposition the local drive vanishes throughout the encounter. A 1% amplitude mismatch also restored excitation, while changing total momentum. Two real quadratures allow identical instantaneous intensity envelopes. A single real carrier with an arbitrary phase rotation would require care about that assertion.

## Two predictions failed after refinement

At k = 0.01 and g = 16 the registered target was less than 10% product error at L = 512. We also expected a smaller final clock interval error than at L = 128. [The refined histories](mirror-flux.json) contradicted both. The maximum product error was **16.40%**. The eighth interval error grew in magnitude from **0.597% to 0.868%**. This happened even though all eight left intervals stayed within 1% at the larger separation.

| Coupling at L = 512 | Eighth left interval | Maximum interval error | Maximum product error | Energy escaped by end, fraction of launch |
|---|---:|---:|---:|---:|
| 16 | 9.93901 | 0.8685% | 16.4039% | 9.1107% |
| 32 | 10.00764 | 0.1840% | 4.6056% | 2.6405% |
| 64 | 10.02408 | 0.0234% | 1.3012% | 0.6878% |

These intervals use incident energy centroids. The product test uses 15 available pairs, including seven in the reverse direction. Both stronger couplings were separate [registered follow-ups](flux-protocol.md). The first mesh failure remains in the [original record](mirror-returns.json). Refined global energy and momentum errors were below 3.18 × 10⁻⁷ and 2.13 × 10⁻⁸ of launch energy, respectively. The two local balances agreed within 1.70 × 10⁻¹⁰ on that scale. These are numerical convergence checks.

A moving receiver introduces a second distinction. The rest power integrated as the body accelerates gives about 0.00990143 on the first right arrival at g = 64. The energy of the same pulse in the frame fixed just before arrival is 0.01. Using that pre-window convention only lowers the maximum error at g = 16 to 16.27%. Frame choice alone cannot rescue the failed forecast. The [return bound](mechanics.md#two-free-bodies-and-a-local-return-bound) accounts for leakage and stored energy.

## What this earns

The local law generates a reflected field, transmission, recoil and a material timing signal. The [microwave measurements](microwave.md) also expose its limit. A linear oscillator reproduces the weak spectral shape under the supplied calibration. It misses saturation and the measured photon correlations. The [historical simulator](regression.json) retains all 261 original decisions per preparation. Four optional measured scores are separate.

No Level 5 credit. The new mechanism approximates a subset of the old histories under changed preparation and resolution assumptions. A common model has yet to retain all original controlled comparisons. The next physical replacement to test is the ideal readout. Couple a finite memory to the same oscillator and measure both missed ticks and the change in the returned field at a fixed energy budget. Keep the ideal mirror and the failed g = 16 criteria as controls.
