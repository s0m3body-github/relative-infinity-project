# Can an observer wait until extra information matters?

[Source experiment](../witness/choices.md) · [Laboratories and repeated decisions](decisions.md) · [Receiver and feedback](action.md) · [Coherent memories](cuts.md) · [Carrier motion](scattering.md) · [Evidence and replay](runs.md) · [Assumptions](inventory.json)

**An extra measurement can change no optimal decision on the first three flights and still change what a target does on the fourth.** The observer has to keep the right physical contact available long enough.

The [next experiment](../circulation/README.md) replaces the disturbance by two circulating spins and asks what even a complete sign history can miss. It also [extends the independent 1% result](../circulation/records.md#a-separate-extension-of-the-earlier-independent-noise-bound) through 32 flights.

The [previous circuit](../witness/README.md) repairs four travelling spins 312 times in one flight. One source renews every sign. Another uses a specified wiring of 310 independent bits. Draw the source type once with equal odds. Prepare new spins and new bits for every flight. Give the observer the returned spins and their repair records. Keep the source itself inaccessible.

Consider two readings. The short one touches eight qubits. The long one uses other axes on those eight and 82 earlier records. Replace each effective output qubit independently by a completely mixed one with probability 1%. These are exact success probabilities for the model, rounded for display.

| Flights | Short reading | Both readings | Both available with one critical qubit isolated per flight on the same side |
|---:|---:|---:|---:|
| 1 | 73.06862% | 73.06862% | 73.06862% |
| 2 | 83.71184% | 83.71184% | 83.71184% |
| 3 | 88.17678% | 88.17678% | 88.17678% |
| 4 | 89.58568% | **90.48519%** | 89.58568% |

Three positive short readings and one negative usually suggest renewal. If all three positives also pass the long check, the preferred answer reverses. A [clocked receiver](action.md) with two live decision bits drives a reciprocal mechanical collision. A second design waits before requesting the expensive readings. With intact storage it makes the same decisions using 0.371 long measurements on average, plus storage and a longer wait.

## Three different kinds of integration

1. **Distribution.** All four returning spins are indispensable. Losing any one makes these sources identical through the allowed observations.
2. **Quantum access.** With four local pairs and ordinary messages the receiver attains the unrestricted accuracy. Both states are separable across these laboratories. Separating an odd number of critical qubits from the rest changes the attainable decision. At 1% independent noise even storing the quantum outputs across flights cannot beat the short check through horizon 16. The [certificates](optimal.json) cover each of those horizons.
3. **Use.** The receiver has to bring the signals together in time. A single remembered calibration flag can determine whether to request the second measurement. Its benefit depends on how long the condition learned during calibration persists.

Changing only the **temporal dependence** of the disturbance changes the value of quantum storage. Under complete single-flight depolarization the individual observations carry zero evidence. Reuse the same random Pauli pattern and the four-flight scores can reach 93.75% with separate short readings, 96.875% with coherent storage across a fixed odd cut and 99.21875% with the four paired laboratories. [Proof and controls](cuts.md)

A [separate experiment](scattering.md) tests what happens when outgoing carriers can change the motion of the register. A detector using two settings identifies all 20 entangled mixtures in the 45-pair catalogue with the appropriate choice of order. Under complete spin-dependent reflection the two selected pairs instead leave distinguishable momentum records. Tracing those records out destroys the carrier entanglement in this model.

## What the observer learns

This distinguishes two specified supplies of uncertainty. A source containing enough inaccessible independent signs prepared in advance passes exactly the same tests as renewal, including the feedback experiments. The result gives no evidence that a choice came into existence at the moment of use. It gives an operational example of a system changing which uncertainties can affect its action. A goal, a response to calibration and a boundary of quantum access each leave the question of subjective experience open.

These are mathematical and computational studies of specified apparatuses. The receiver uses prepared clocks, gates, communication paths and fresh cells. The recoil study uses a different, postulated scattering law. No experiment here derives these components together from a common microscopic dynamics. No measurement credit or simplification of the shared simulator follows.
