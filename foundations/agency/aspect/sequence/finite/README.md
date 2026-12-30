# Can forgetting restore the ability to change?

**Yes, in a device that learns from its own reports.** A balance with 25 possible values made a feedback path easy to detect in a situation where a growing memory concealed it. Three local symbols suffice in a different device to make a change permanent. Both results depend on which signals can reach the device.

[Why the cap works](balance.md) · [Three-symbol proof](symbol.md) · [Faults that conceal control](noise.md) · [Reproduction](replay.md)

![Reader accuracy for different counter sizes and reversals under two matched wire fault models](feedback.svg)

## Limit the strength of an old belief

The device says yes or no, then receives one sign in return. Usually its own answer comes back. An external writer can sometimes replace it. The device adds the incoming vote to a signed count. A large positive count makes another yes likely. At a stop, further votes in the same direction are lost.

Give a second device exactly the same memory but connect its counter directly to its own outgoing sign. The entire ordinary report record agrees in distribution. To find the connection, store the majority of nine reports, request the opposite sign for 864 slots, and compare the majority of the final nine reports. Agreement votes for the private connection. The reader has no access to the count.

The [previous reversal experiment](../port/README.md) delivered identical opportunities in opposite orders. In reverse, the decisive bursts arrived after a long history had built up. Only 216 messages got through in each run. Give the two devices equal prior probability.

| Comparison | Forward identification | Reverse identification |
|---|---:|---:|
| Growing counter against a fixed disposition | 99.6283% | 50.8465% |
| Counter capped at ±12 against its private counterpart | 99.6283% | 99.6282% |

The earlier reverse ceiling of **51.23%** applies even to a more powerful reader of the growing device under that protocol. Clipping changes the dynamics. At ±12 even the shortest decisive burst can overturn any prior balance. Changing the comparison device accounts for at most $2.36\times10^{-8}$ in success probability at this horizon. The clipped and private devices agree exactly without an intervention.

The two schedules still cost different amounts. At ±12, an average **35.28** returned signs differ from the emission in forward order, **144.29** in reverse. The count moves on **188.21** versus **477.54** of the 864 slots. These are operation counts. Converting them to energy requires a physical implementation.

With independent delivery at one in four, this reader scores 54.48% at cap 1, **97.78%** at cap 5 and 53.67% at cap 12. Too little memory lets the private device lose its own early majority. Too much protects the updating device against change.

## Can the message outlive the sender?

In a second experiment request a fresh sign independently of the past. At cap 12, repeat the request for 531,441 slots, with independent 25% delivery. Disconnect the sender, let **16,777,216** ordinary reports pass, then let a receiver read just 25 new reports. Even starting at the opposite stop it succeeds **99.9219%** of the time. With a much longer delay of $14^{12}$ reports it falls back to chance to the displayed precision.

[The time scales](balance.md) explain the effect. At this delivery rate the expected time to write from the wrong stop grows like $(21/11)^K$. Ordinary passage between the stops takes order $7^K$. The time available to retain a change can grow much faster than the time required to make it.

## What must remain inside?

A separate design keeps a permanent sign and reports it correctly with probability $7/8$. Between emitting and hearing the return, all internal memory must fit in a single symbol. With a sender that cannot monitor reports, **two possible symbols** limit recovery of a fresh command to 87.5%, even after arbitrarily many attempts. **Three** allow recovery arbitrarily close to certainty. Both reproduce every ordinary report word of the original fixed device. With 32 attempts, 25% delivery and nine final reports the respective scores are **87.31% and 99.73%**. [Mechanism and limits](symbol.md)

## Which wire would fool the experiment?

With independent 1% wire errors, a specified device capable of 99% commanded reversal must sometimes reverse without a command. A test using only those uncommanded reversals has at least 95% power under the stated conditions.

A different source matches the statistics of every one and two errors but never produces three in a block. An explicit device waits for three mismatches. It reverses under commands **99.48%** of the time while reproducing every uncommanded report word of the fixed device. The test now flags it only **0.459%** of the time. [Construction and test](noise.md)

These are probability calculations for classical devices. They separate control, retention and detection. A [stored source](../../../uncertainty/sealed.md) can generate the same records under the stated access rules. The calculations supply no evidence of subjective experience or a quantum origin for the changes.
