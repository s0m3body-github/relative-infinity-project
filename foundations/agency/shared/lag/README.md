# Can a delay reveal who controls whom?

[Experiment](protocol.md) · [Proofs](proof.md) · [Faults](faults.md) · [Runs](runs.md) · [Assumptions](inventory.json) · [One event, many records](../README.md)

**A controller can learn more by slowing down one copy of a disturbance.** In this model two separate feedback loops and two gates that each use both inputs give exactly the same observations, even under adaptive tests of the input registers. Delaying one copy by a single round lets the controller identify every gate in five rounds. It never sees the disturbance itself.

## A machine small enough to check by hand

A central controller sends two bits $x$ to two gates. One tick later each gate evaluates its rule. A common fair bit flips both results together or leaves both alone. The returned bits $Y$ reach the controller one tick later and become its memory. It can leave the memory alone, flip either input before sending it again, or set both for a test. It knows which commands it sent.

Here are five possible wirings. Each entry is the gate output **before** the common flip. The whole family allows each of the two middle entries to be any two-bit word, giving sixteen rules.

| Gate | 00 | 01 | 10 | 11 |
|---|---|---|---|---|
| Two isolated feedback paths | 00 | 01 | 10 | 11 |
| Crossed paths | 00 | 10 | 01 | 11 |
| Both inputs to AND and OR | 00 | 01 | 01 | 11 |
| Both inputs to OR and AND | 00 | 10 | 10 | 11 |
| A drives both, B only displays | 00 | 00 | 11 | 11 |

Start equal and leave the machine alone. Every one of these circuits writes the same history for the same emissions. Now force input 10. The display circuit returns two equal bits. The other four return 01 or 10 with equal probabilities. No choice of subsequent register commands can separate those four in distribution. The common source couples the disturbances even in the machine with isolated feedback paths.

A different physical intervention works. Send the **same stream** to B one round late. Then the next B reading and the current A reading contain the same disturbance. Comparing them cancels it. With input 00, then 01, then 00, the first comparison reveals the B gate at 01 and the second reveals the A gate at 01. Append 10 and 00 to learn the other two unknown bits. Four bits suffice to retain the whole answer.

## When the travel time itself is hidden

Suppose B gets a delayed copy but the delay may be any fixed number of rounds from 1 to $D$, with $D\ge2$.

| Access | What can be learned with a finite guarantee? |
|---|---|
| Predetermined test sequence | No two different laws can always be distinguished when the delays may differ. Long tests can nevertheless be very accurate. |
| Adaptive tests of the four rules in the first group | Identify the entire rule. Exact worst deadlines for $D=2,3,4,5$ are 5, 6, 7 and 9 rounds. |
| Adaptive tests of all sixteen rules | Learn exactly the delayed component. No finer classification is guaranteed. |
| Swap the delay to A and repeat | Learn the entire rule, even if the second delay has a different unknown value. |

The [two-phase controller](reverse.py) uses the learned record to choose a correction before a later emission. All 32,512 final gate, input, line and emission combinations gave the requested clean-loop transition with the same disturbance. Replacing the first learned record by zeros spoiled 8,128 transitions. These counts test the supplied decoder after acquisition. They are separate from the exhaustive checks of its diagnostic histories.

## What this says about a possible subject

The earlier [experience hypothesis](../../aspect/README.md) asks for alternatives unresolved by the complete prior state and some capacity to influence a continuing process. This experiment separates three questions.

* **How many new alternatives arrive?** With an open source, one fresh fair bit per round in either layout. With sealed tickets, zero. For the same emitted sequence the controller succeeds in both worlds.
* **Which inputs can matter?** Holding the disturbance fixed, either input can affect both outputs in the sorting circuit. In the isolated circuit each affects only its own output. A score built only from the ordinary intervention distributions must rate the two circuits identically.
* **What can this observer establish?** The answer changes when one copy arrives later. The source supplies no additional fresh choices per round. It does supply storage, a timed channel and an initial preload. A matched independent stream destroys the useful comparison.

This is a test of causal access. A timing change can improve the diagnosis without increasing the rate of new alternatives. Calling the improvement an increase in consciousness would require another premise. No evidence here settles how many subjects there are, whether a human brain uses genuinely open events or whether an actual processor filters them.

**Next test.** The hub can currently read both registers and intervene on both. Give each side just its own bit and a private control. Require one side to acquire and use a certificate of a return path before a deadline. Test a genuine crossing, a matched local replay and a return wire added by the diagnostic apparatus itself.
