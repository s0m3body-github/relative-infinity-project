# What makes a record worth keeping alive?

[Derivation](math.md) · [Evidence, failure and reproduction](runs.md) · [Assumptions](inventory.json) · [The earlier receiver](../diagnosis/README.md)

A receiver faces two possible faults. A symbol sent through a line of unknown polarity comes out as a fair bit in both worlds. **It can be worth spending energy to keep that bit.** If the polarity persists, the bit lets the receiver interpret a later report. A perfectly preserved copy is useless when the later line has an independent polarity.

This study asks who should carry such a reference, when it pays to check a backup, and whether the same decision can protect or endanger the original carrier. The only reward is a correct diagnosis. The goal, prior, finite actions and control design are supplied.

## Two individually blind records

The first line can carry a known constant. Its output then records the unknown orientation. The second line carries the parity of the number of actuator timeouts across four contacts. The endpoint compares the signs. Each output alone gives exactly 50% correct identification. With a stable common orientation, the first sign cancels the ambiguity in the second.

| Two completed reports at the primary preparation | Probability correct |
|---|---:|
| Two copies of timeout parity | 50.013570% |
| Best pair restricted to individually optimal unmasked decisions | 50.320447% |
| Same controller in both roles, private randomization allowed | 50.349960% |
| Constant through the line, then timeout parity | 50.375807% |
| Two separately optimized roles | 50.376850% |

Against the fixed parity detector no first encoder beats the constant in any of 27 comparisons. With both controllers free, distinct roles win in all 27, even against identical randomized controllers. The best circuits at the primary point use up to two state bits each, plus a supplied clock. Parity uses one bit, and the constant can bypass the first four test loads. [Raw histories](keepsign.json) · [Controller tables](keeproles.json)

## Can the carrier use its own reserves?

First require the original to answer. Let its actions depend on the first sign. Remove the sign, the action log and all dedicated storage. A later choice can use just the surviving reserves and the new witness. With six-unit supply and initial energy four and maintenance six, waiting on one sign and commanding on the other leaves survival at 7/8 on **each** sign. Remaining energy alone preserves some of the record. Drawing an unrelated reserve reading at the same survival removes the gain.

This method beats the best action independent of the sign in 70 of 128 settings. None of those 70 beats a dedicated bit costing one energy. In no setting did the decision benefit justify lowering survival when only the original could answer. [Reserve comparisons](keepbody.json)

## When can the same check help or hurt the original?

Now supply a separate live endpoint, an independently vulnerable backup and a link that either transfers faithfully or returns fair bits. Before the reference arrives, the sender can pay to send a known pilot and observe a match or mismatch. It can keep, send, copy or discard the reference. The endpoint gives priority to the original if both stores arrive. Failure of both still allows a fair guess.

Start the original at (5,4) and the backup at (8,8). Require positive energy after the transaction. Wait three rounds. In both rows below the optimal rule checks once, keeps locally on mismatch and copies on match. Only the prior probability of a reliable link changes.

| Prior | Best unchecked route | Original survives without check | Original survives with check | Minimum link persistence for a strict gain from early checks |
|---|---|---:|---:|---:|
| 1/8 | Keep | 279/1024 | 3519/16384 | Above 73431/93415 |
| 1/2 | Copy | 87/512 | 801/4096 | Above 7969/13345 |

The survival columns compare policies for a persistent link. Checking **reduces** survival in the first row and **increases** it in the second. Both improve diagnosis. This reversal survives testing all score ties. Across 1,792 settings allowing copies and requiring positive energy, 301 strictly favor checking. In 233 it necessarily helps the original survive, in 46 it necessarily hurts, and in 22 the survival ranges overlap. [All carriers](keepcustody.json) · [All optimal survival intervals](keepties.json)

## The limit of calibration

A hidden switch can leave **every** early pilot history unchanged while destroying its relevance. At the switch, keep the old link type with probability $\lambda$ and otherwise independently draw another from the same prior. Early calibration alone cannot measure $\lambda$. With no persistence guarantee the best worst-case performance equals skipping all early checks. At complete reset the controller designed for permanence actually loses to skipping in all 301 cases above.

Move just the last of the four reserved test slots to the deployed link, before the reference arrives. One check there can recover the full persistent-link benefit in **301 of 301** cases, across the entire switch family. Take away the splitter and only **67 of 307** recover it fully, although 246 recover at least some advantage. These counts apply to this grid. The general result is the exact guarantee for one late slot, which assumes the channel holds from that contact to transfer. [Switch test](keepswitch.json)

## Scale and limits

The largest possible gain from the stored constant at the primary preparation is about 0.376 percentage points given two completed reports. Under the original independent eligibility and survival gates this is about one additional correct diagnosis per ten million starts. Paying for calibration recovers only a fraction of that. The large changes in survival concern the carrier. They do not measure changes of comparable size in task performance.

Everything here admits advance draws of classical tickets. The study establishes a reason to protect a relationship between two observations, conditional on the supplied task. It leaves subjective identity, the origin of objectives and irreducible uncertainty open. The [next test](../receipts/README.md) lets the receiver learn whether its checks remain valid from returned consequences, while withholding the switch parameter and counting the lost carriers whose experience never returns.
