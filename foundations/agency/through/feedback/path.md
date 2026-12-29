# Can a complete causal return leave the task score unchanged?

[Overview](README.md) · [Prediction](target.md) · [Clocked experiment](echo.py) · [First failure](echofirst.json) · [Extended run](loopecho.json)

A route through a remote station can carry a full bit of new input per decision, be indispensable to the internal computation, and be invisible both to the final score and to a chosen set of periodic tests. We construct two examples. The timing grid is a design choice motivated by the [cursor perturbations](tracking.md). Neither example models the human subjects.

## What an actor can know

There are four ticks per decision. Take 20 decisions per second, two one-tick links and a 20-place delay line. At decision $i$ the local actor sends its previous selection $Z_{i-1}$, retaining a copy. The remote station forms $Y_i=Z_{i-1}\oplus B_i$ using a bit at that station. The actor receives the reply. It forms its order bit by exclusive OR with the oldest line entry, and pushes $Y_i\oplus Z_{i-1}$ into the line. It toggles the chosen cell. In the last tick it toggles the other cell and reads their AND. The next request is the chosen order.

The actor has no access to the remote bit except through the return. The two cells initially hold the same bit $c$ each time. Either order yields $1-c$ on every history, including after any intervention that only changes the order. The first visited cell and the outgoing request retain a genuine consequence. Body placement, communication clock, gate logic, initial line and local restoration are supplied, with no energy or recoil law. The local bypass control adds a copy of the input at the actor. It is a different physical channel.

For an intact circuit with delay $d$ and correct prehistory the recurrence is

$$
Z_i=Z_{i-1}\oplus B_i\oplus B_{i-d}.
$$

1. **Periodic calibration.** Repeat any word of length $d$ with its matching prehistory. The order never changes. A disconnected device that keeps its initial order passes every such steady test. An unsynchronized start need not pass.
2. **Fixed initial record.** Fix the line and initial request before choosing a new input. The recurrence recovers every $B_i$ successively from the route history. It is a bijection on each finite block for any fixed prehistory. Independent fair innovations therefore give one joint bit per decision, with the same final answer as the disconnected device. The incoming information does not grow by counting its copies. The batch checked every 20-bit word under both preparations.
3. **Sealed replica.** A stored tape read at the remote station yields the identical history for each matching word. It gives zero new bits conditional on the complete initial world. This is a distinction between the laws supplied to the simulator. The route data alone cannot select one.

## Intervene on the journey

Under the same periodic baseline, disturb one bit at index 7 of 60. Count different first visits. For the tape control the first column changes the corresponding stored entry at preparation. For severed replay, hold the prerecorded replies fixed under both the source and request changes.

| Mechanism | Change source | Flip request in flight | Flip reply at inbox |
|---|---:|---:|---:|
| Live | 20 | 20 | 20 |
| Severed, replay fixed | 0 | 0 | 5 |
| Local bypass | 20 | 0 | 0 |
| Sealed source on live links | 20 | 20 | 20 |
| Order frozen | 0 | 0 | 0 |

All four initial request and cell choices agree. The two endpoint interventions separate a true round trip from a local imitation in this declared menu. An actuator that can detect the test or other dependencies would require additional controls.

**A failed forecast gave a better intervention.** We expected 20 changed decisions even for the final-column replay control. The original reduction flagged all four rows of that test. On the live path, the impulse toggles $Z$ immediately and cancels after $d$ steps. With externally fixed replies the actor feeds its own retained request back into the delay line. If $e_i$ denotes the difference in incoming replies and $z_i$ the difference in selections, then

$$
z_i=e_i\oplus e_{i-d}\oplus z_{i-d-1}.
$$

A single inbox fault therefore reappears at offsets $0,d,d+1,2d+1,2d+2,\ldots$. The 60-step run sees five changes. At $d=20$ the extended 512-step run sees 49, versus 20 on the live link. All delays from 1 to 64 passed the revised rule. The history contains the correction to the forecast. The actor itself was unchanged.

This is a pitfall for causal tests. Simply replaying replies to a different sequence of requests can create its own persistent disturbance. A replay matching the undisturbed marginal can fail to match the controlled dynamics.

## Why sinusoidal tests can miss a path

For a real linear example, add $(x_i-x_{i-20})/2$ at the same sample rate. Its steady gain is zero at all five 1–5 Hz tests, and unity at 0.5 Hz. The impulse response still contains two separated nonzero contributions.

A shorter hidden real finite impulse response exists. Let $z$ stand for a unit delay. The polynomial

$$
\prod_{f=1}^5(1-2\cos(2\pi f/20)z+z^2)
$$

has the five conjugate pairs of required zeros. No nonzero real filter of degree below ten can have all ten distinct roots. Requiring zero response to a constant too adds a root at one, so degree eleven is necessary and sufficient. This counts delay order with direct feedthrough permitted. Requiring a strictly delayed first tap adds one more delay. The normalized filters had measured gain below $10^{-14}$ at every required frequency and unit gain at 10 Hz. The 0.5 Hz test that exposes the 20-place difference is weak against these shorter filters. No finite collection of steady frequencies can certify the absence of an unrestricted return path.
