# Can an observer calibrate itself while acting?

[Earlier receiver](../circulation/README.md) · [Physical readout](apparatus.md) · [Learning from motion](choice.md) · [Memory theorem](memory.md) · [Assumptions](inventory.json) · [Trials and reproduction](runs.md)

**Yes, in a specified two-channel experiment.** The observer previously consumed 32 flights of a quantum source before its first decision. A new receiver keeps a second record that the old readout destroyed. It can use one new sign before each decision, then learn from the actual motion of a target. Every three flights now yield a scored game. The price includes seven coherent contacts per flight, readings at 82 more sites and a deadline for bringing the signs together.

Over 16 games with one persistent, initially unknown level of damage, the same 48 flights give 75.58% expected success from earlier target motions, 76.28% from the companion signs and **76.30% from both**. The first timely sign helps even if the damage changes independently every game.

## Three less obvious results

**The receiver can supply the quantum resource.** Two streams can each look completely random and still be damaged in exactly the same way. Using both correction signs raises the score from 50% to 85.36% in this case. Yet a classical two-bit relay between flights, with quantum preparation inside each flight, can reproduce their entire state. The joint receiver can transfer entanglement to the players. [Forbidding quantum gates between flights](apparatus.md) brings the score down to the local ceiling of 75% at complete dephasing. Any residual common visibility admits a strict advantage in the ideal calibrated test.

**The observer can have a reason to take a worse immediate bet.** Conceal whether the marks damaging the channels are shared or separate. Every calibration history has the same distribution in both worlds. A corrected play has only a 67.68% initial chance against a safe 75%. Its result is informative. With persistent material the [first profitable attempt](choice.md) occurs at an eight-game horizon. With nine games and perfectly alternating material a loss encourages another attempt and a win encourages the safe answer. The program knows the switching rule, never the material label.

**Smaller quantum hardware can require more total memory.** Suppose a simulator reproduces the entire output state across one chosen interior boundary. Count the classical label needed to select each quantum subsystem. At 14 common damaging contacts per return, [the exact minimum](memory.md) depends on what one subsystem can hold.

| Maximum coherent dimension | Total distinguishable memory states needed |
|---:|---:|
| 1 | Impossible |
| 2 | 12 |
| 3 | 8 |
| 4 | 4 |

For this comparison four states suffice with unrestricted access at every noise level. Exactly at complete common dephasing, four classical states suffice. Between the endpoints the one-boundary results still need a construction using the same physical mechanism at every boundary.

## What this establishes

The results describe a calibrated quantum circuit, a finite controller and an existing reciprocal collision. All performance figures are model expectations. Prewriting the source bits and the mark signs with their correct joint law preserves these observations. A tape from a statistically similar but unrelated apparatus loses the advantage of real feedback. The experiment distinguishes **which information can guide action**. The origin of the randomness, the emergence of the controller's objective and subjective experience remain unresolved.

The next test is to build one repeated emitter with a strict limit on coherent dimension, charge its classical storage and probe every cut of a single train. A successful construction for each cut in isolation need not give a single machine that achieves them all.
