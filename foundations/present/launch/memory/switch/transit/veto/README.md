# When should a clock withhold an answer?

**28 December 2026** · [Decisions](decision.md) · [Three moving parts](guide.md) · [Meter boundaries](origin.md) · [Runs](runs.md) · [Assumptions](inventory.json)

Can a receiver tell when it is about to give a misleading answer? In this classical model two contacts can sometimes do so. Their usefulness depends on *why* the reading is wrong. One arrangement filters an error in the motion of the apparatus. Another responds to uncertainty in the timing of the interaction. Either can confidently repeat a mistake.

The [previous experiment](../README.md) aligned the central phases of two extended clocks. One had evolved in isolation for seven extra units before the receiver attached. At release, eight springs carry a physical record of that difference. A passing body must report the shorter or longer history, or withhold the answer. Only the local exit records reach the decision. A reviewer supplies the answer key afterwards.

## The price of a safe answer

On a new set of 128 histories, the single receiver called one fresh history older on **both** meshes. Its separation was 53.40625 and its radial velocity +0.072. We split the signal into two banks and let two contacts respond to opposite small timing shifts to first order. The receiver reports only two agreeing, nonzero marks. Both contacts have to arrive before an empty result counts as a blank.

| Rule on the new histories | Correct | Blank | Wrong | Loss at 1/8 per blank |
|---|---:|---:|---:|---:|
| Single receiver, either mesh | 125 | 2 | 1 | 1.25 |
| Identical copies, either mesh | 125 | 2 | 1 | 1.25 |
| Timing shifts of 1/64, pitch 1/64 | 123 | 4 | 1 | 1.50 |
| Timing shifts of 1/64, pitch 1/128 | 122 | 5 | 1 | 1.625 |
| Timing shifts of 1/16, either mesh | 112 | 16 | 0 | 2 |
| Best error-free single integer threshold, pitch 1/64 | 112 | 16 | 0 | 2 |
| Same threshold search, pitch 1/128 | 107 | 21 | 0 | 2.625 |

The wider timing test caught the mistake. It sacrificed 14 more answers to do so. It beats the ordinary single receiver only when one mistake costs **more than 14 blanks**. At the registered price a single receiver wins this comparison. With zero errors required, the wider gate ties the best single threshold on the coarse grid and saves five answers on the fine grid. The threshold search had the answer key. The physical gate had no such advantage. A different rule, summing the oriented narrow readings, scored 126 correct, one blank and one error on the coarse grid. It gave two errors on the fine grid.

The earlier challenge at 53.1875 and +0.075 had a wrong sign at six of seven pitches. The wider gate withheld all seven answers, including the correct one. It still got 116 of 128 right on the earlier guided cohort and withheld all six ambiguous older readings across three pitches. At 95% and 105% of nominal speed on the new coarse flights, even this gate gave **20 and 17 wrong answers**. Agreement alone offers no universal safety guarantee.

## What moved?

With the same small unwanted relative velocity in both arms, reversing one contact and subtracting the meter marks restored 125 correct, two blanks and one error for either direction of the disturbance. Requiring agreement instead kept just 41 answers. When the errors were opposite, that subtraction produced 38 or 41 errors. The [reflection identity](decision.md) explains why the sign of the physical disturbance matters.

## Can a delay replace a shaped contact?

The [independent replay](portable.json) also tried all nine choices of earlier, centred and later entry for the two arms. This is an exploratory recombination of the 128 earlier guided histories. After the split the two arms have no interaction until their marks arrive. Pairing their stored exits at the **same history index** therefore gives the joint marks exactly for independently chosen phases. Arrival order alone cannot change the gate. Here the springs actually turn before each contact. A negative shift can be prepared by waiting $8\pi-1/16$ in the free periodic model. Holding the banks and retaining the first mark during the wait are additional physical requirements.

| First and second shifts | Duplicate contacts, correct / blank / wrong | Wider timing contacts, correct / blank / wrong |
|---|---:|---:|
| 0, 0 | 126 / 2 / 0 | 116 / 12 / 0 |
| −1/16, −1/16 | 116 / 2 / 10 | 98 / 30 / 0 |
| −1/16, +1/16 | 115 / 13 / 0 | 126 / 2 / 0 |
| +1/16, −1/16 | 115 / 13 / 0 | 88 / 40 / 0 |

For a free signal $q(t)$ and timing scale $h$, the two wider contacts sense $q+h\dot q$ and $q-h\dot q$ after orientation, to first order in the coupling. Feeding them at $-h,+h$ cancels both first derivatives. Feeding them at $+h,-h$ doubles their separation in effective time. This explains the direction of the change. The finite receiver still has reaction, rounding and higher derivatives. A delay on duplicate arms nearly reproduced the centred wider score in this cohort. Matching counts would still leave open whether the same histories were protected. A test on new inputs should compare the actual records and include the physical cost of the delay.

The [physical delay study](../coast/README.md) follows the carriers through the approach on new histories. It also recovers the individual derivative marks on the two earlier samples using a single repeated contact and signed delays.

## Rejecting a gradient mechanically

A second design keeps just **one spring bank**. Three sliders interact through the difference between the average of the ends and the middle. At fixed forward speed a common lateral push or a linear gradient has exactly zero effect on that motion, even as the springs react. At the three tested velocities and three meshes the same 126 histories were correct and two were blank for both gradient directions. Putting the same extra kinetic energy into the motion the guide senses cut the coarse nominal count to **85 or 88**. Concentrating it in the middle slider left 90 or 92 correct. The [mechanical derivation](guide.md) also gives the minimum number of parts for higher spatial orders.

## A perfect result that vanishes

With the three momenta rounded individually, one perturbed coarse launch gave 128 correct. We froze the momenta and moved the calibration boundary. Even the centred run scored 128 at a half-unit shift on the coarse grid. At the finest pitch it made two errors. The half-unit rule exposed a reversal that the collective instrument had left unresolved.

An [exact sweep](origin.md) of all common offsets, including ties, found **no perfect setting across all nine centred groups**. The best setting that avoided mistakes still left the same two histories unresolved somewhere. At one intermediate speed and pitch, one margin fell below the registered 0.001 guard. The result concerns the printed data. Mesh refinement can change those data.

Together these trials distinguish three questions. What information survives the flight? Which disturbances can the mechanical design ignore? What can a particular physical decision rule actually use? A lookup built after seeing the labels separates the new histories perfectly from either pair of timing marks on each mesh separately. We have yet to demonstrate that a fixed physical interaction can use that distinction on unseen histories. Neither a preferred present nor a measure of consciousness follows from these simulations.
