# Can an observer know when to trust its own answer?

[Boundary experiments](../README.md) · [Assumptions](inventory.json) · [Evidence and reproduction](runs.md)

An observer has two terminals. They might lead into a single path joining them, or into two separate arms that reflect signals. The observer can send pulses and collect replies. It has no map. Activity already present in the world can look exactly like a reply.

**One bit can eventually hold the correct answer forever while the observer remains unable to certify that it is already right.** Send a pulse on the left. Remember the side of the most recent nonzero arrival. In our reversible binary world, local feedback makes the last arrival decisive. The latch can then steer a new pulse to the desired terminal. But any finite record can also be the initial activity of a bigger world of either kind. Waiting for any fixed stretch of silence cannot guarantee completion.

### What changes the answer?

| Resource or intervention | Consequence under the specified law |
|---|---|
| Combine the two readings into one XOR | Even adaptive probes can remain blind to the connection forever. |
| Read them separately, with fair initial state and known length | Before the pulse returns, two parity checks already give optimal classification probability 7/8 at equal prior. |
| Guarantee a latest return tick | One pulse and the latch suffice. With one faulty pair, a persistent probe needs exactly two more ticks in the worst case. |
| Remove the size bound and allow a fixed risk | Fair initial activity or independent private probes suffice. Verification time has leading growth of one extra tick per quadrupling of flight time. |
| Keep arbitrary starting activity and a finite size cap, but demand a prompt decision | The minimum number of independent private bits can be calculated exactly, even against adaptive competitors. |

### A concrete price for promptness

Suppose a genuine reply can start anywhere from tick 4 to 1,024 at even times. A one-time answer must arrive no later than ten ticks after that unknown start, with error probability at most 1/16 on each preparation. **Exactly 11 private fair bits are necessary and sufficient.** The observer chooses one of 2,048 messages. It compares both orientations and checks a running parity. In the worst preparation 72 choices fail. With ten bits, even a different adaptive strategy cannot meet this deadline and risk. The same minimum buys the length as well as the binary answer.

The deadline matters. Allow the device to wait all the way to tick 1,024 even on short paths, and no private bits are needed. The 11 bits count uncertainty in the local preparation. Extra working memory, timing and comparison circuitry are required.

The [partial information theorem](../../regulation/information.md) permits a report about one private bit before the world is fixed. Mean worst failure becomes $72g/1024$ for optimal guessing probability $g$ if the remaining ten bits stay conditionally uniform. A copy of the parity of two bits can double failure even with every individual bit still unpredictable. A [locally controlled transmitter](../../regulation/handoff.md) tests when two separated parts of a record can be used in time.

* [Derive the local feedback, the blind detector and the fault bound](dynamics.md)
* [Find the cost of committing without an upper deadline](waiting.md)
* [Prove the minimum private preparation at a fixed deadline](private.md)
* [Check the computations, rejected trials and first nine open cases](runs.md)

### What does this tell us about randomness?

The apparatus has an operational use for something the rest of the world cannot anticipate when its initial layers are set. An independent hidden tape fixed at preparation works just as well as fresh random choices with the same distribution. Over unbounded lengths, a lottery over any countable list of fixed strategies fails under the worst-case contract. These statements coexist because the unrestricted product distribution on tapes has no countable support.

This is a conditional result about a deliberately simple model. The two geometries, the timing, the local update, the independent input and the objective are supplied. It gives no evidence that randomness has an intrinsic subjective aspect. An open physical question is whether an observer **made of the same medium** can acquire the needed independence from an earlier local interaction while leaving a record elsewhere. A returning copy that can influence the initial activity would change the experiment. Keep that adverse control when replacing the supplied independent seed.
