# Can a disturbance come back and undo itself?

**Yes. On one selected orbit, four moving spins can recover their entire quantum state while two passing spins become entangled through them.** The passing spins have no direct interaction. Even when the four mediating spins start completely mixed, the effect survives averaging over unknown launch positions.

[Why we tried this](../README.md) · [First prediction and its failure](return.md) · [All carrier speeds](motion.md) · [Two carriers and their detectors](pair.md) · [Tolerances](tolerance.md) · [Checks and replay](runs.md) · [Assumptions](inventory.json)

## The physical question

Can a record survive without a new supply of clean memory at every encounter? In the [earlier experiment](../store.md) a body checked its own spins after a disturbance, corrected what it could and kept a record. Here we strip away the code, the check gates and the blank registers. We let the **same source of a disturbance** come back.

Keep the four original bodies on a unit ring with speeds 1, 2, 3 and 5. Their pair collisions are unchanged. Give a passing body one spin. Whenever it crosses one of the four, the occupied component of its spin reverses the phase of the other's occupied component. The passing spin keeps that occupation. Its path alone determines all the contacts.

Start one original spin entangled with an untouched reference and the other three completely mixed. After twelve periods read the joint state of the returned spin and reference. Perfect recovery gives Bell fidelity 1. Replacing the input by an independent spin gives 0.25.

| Environment on the same crossing locations | Bell fidelity | Separate eleven-period sign reading |
|---|---:|---:|
| One returning carrier at speed 1/4 | 1 | 0.590402 |
| New independent carrier at each of those contacts | 0.25 | 0.5 |
| One returning carrier at speed 1/3 | 0.5 | 0.752976 |
| New independent carrier at each of those contacts | 0.25 | 0.5 |

These are balanced carrier occupations and uniform starting positions. In the first row the carrier meets the register 120 times. Replacing it at each crossing preserves the initial single-contact channel and destroys its temporal correlations. The shorter reading starts one period later. The two preparations ask different questions.

## What the passing spins can keep

Launch two carriers at speeds 3/4 and 1, each in an equal coherent superposition. All four original spins return exactly at period 12, including any correlations with outside references. Yet the two carriers can leave together in an entangled state. A relative phase has survived on them.

Without recording either starting position, use three pairs of fixed detector settings on separate runs. For separable carrier states the sum of the three product readings is at most 1. The model gives **38,803/28,224 ≈ 1.374823**. A separate amplitude calculation reproduces it. The [speed test](tolerance.md) keeps the sum above 1 throughout a full square of constant speed errors up to 1/1,024 in either direction. Exact recovery of the four spins is more fragile.

## Limits

Our original six-period explanation failed. The [replacement proof](return.md) gives the repeated-error condition. For one ballistic carrier, exact twelve-period protection of spin 0 for every regular starting position requires and suffices that its speed be an integer multiple of 1/4. The gate at a simultaneous triple encounter remains undefined.

This is a finite recurrence in a prescribed unitary collision model. It uses no measurements or decisions during the flight. The environment retains correlations and can return. There is no continuous protection, replenishment of blank registers, mechanism of learning or derivation of atomic binding. Independent errors still need a separate remedy. The next physical challenge is to retain the effect when transferring phase also changes momentum and hence changes future encounters.
