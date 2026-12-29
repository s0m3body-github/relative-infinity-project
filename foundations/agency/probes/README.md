# Can one observation decide what to measure next?

**Yes, in two specific paid comparisons.** One receiver can beat a competitor allowed to choose any two-input Boolean instrument, keep every reply and optimize for the actual population. The advantage comes from using the first answer to choose the next pair of pulses. The receiver uses a fixed gate and **one reusable bit** in addition to its reserves, clock and installed program.

The largest advantage of this deterministic rule at the two design points is only **1.15 × 10⁻¹³ in final success probability** across all starts. This is an exact decision comparison in a finite classical model. It would be very difficult to see by sampling.

[Predictions](protocol.md) · [Derivation](math.md) · [Evidence and reproduction](runs.md) · [Inventory](inventory.json) · [Previous experiment](../odds/README.md)

## Why change a pulse?

Each practice exercise sends two signs to a station. A good contact transmits faithfully and a bad contact replaces the sign with a fair draw. The unknown rule either keeps the contact type between visits or resets it. Exercises use fresh contacts. The station sends a positive answer only if **both arrivals are negative**. Its reply can itself be corrupted or lost.

| Sent signs | A positive answer before return noise means | Reset | Persistent |
|---|---|---:|---:|
| +,+ | Both signs flipped | 1/16 | 1/8 |
| +,− | Only the first sign flipped | 3/16 | 1/8 |

Two flips favor persistence. One particular mismatch favors reset. A positive first reply changes which of those events is useful to test next. This uses the same apparatus, price and number of outgoing signs.

## The entire controller

Start with seven units of energy and one of maintenance. Use one unit for recording each pair of routine probes. The separate station spends two units. In each of two slots the receiver undergoes the [same supply, saturation and loss law](../odds/math.md#charging-the-receiver), including when it skips.

1. Send **+,+**. Set the bit to one for a positive reply and zero for a negative or absent reply.
2. Buy again only if the surviving reserves are **(2,4)**. Send **+,−** when the bit is one and **+,+** otherwise. Toggle the bit on a positive reply. Keep it unchanged on silence, a negative reply or a skipped purchase.
3. At delivery, if energy is five or six, maintenance is at most two and the bit is set, perform the existing pilot check. Keep the record on a mismatch and send it on a match.
4. Otherwise send at energy three or five, or at four with maintenance at most two. Keep in all other reachable cases.

The [executable circuit](latch.py) reproduces all 60 reachable table entries at each calibration. The second debit depends on reserves alone. One bit suffices to decide the polarity and then to choose the terminal action. The receiver does not see the hidden rule. The processor, timer, energy and maintenance readings and positive-sign detector are supplied.

## Which comparison did it win?

Define $b$ as the reliable fraction of the practice return link. A bad return replaces the sign fairly. The chance of station survival is separately 7/8. Let $w$ be the population fraction with persistent contacts. The competitor can tune its entire program to $w$ and both return calibrations. It can condition spending on reserves and randomize freely. It can read the first receipt for delivery. It cannot use that receipt to select the second measurement or its timing.

| $b$ | Strict winning interval in $w$ for the same circuit | Tested $w$ | Gain in final success |
|---|---|---:|---:|
| 3/4 | $(2739/3803,22935/31564)$ | 179553/247213 | 1.1455 × 10⁻¹³ |
| 7/8 | $(23985/34633,15777/21692)$ | 13879/19083 | 9.9003 × 10⁻¹⁵ |

These are open intervals for the deterministic rule. The two test prevalences were selected from the competing optimization. The same program also survives independent changes in five probabilities [within small certified boxes](math.md#calibration-errors). A separate worst-case comparison over **all** prevalences requires an advance lottery in the reported construction.

**The original instrument matters.** At the earlier practice reliability of 1/2, a simple equality measurement can simulate every allowed binary probe. There was no corresponding paid advantage there. Improving the return calibration is an added physical requirement. At three energy units per exercise the extra feedback never improved the paid optimum on this grid.

## Can another individual's experience substitute for this one?

Keep the original memory bit. Feed the pulse selector an independent copy of the first receipt drawn **within the same hidden regime**. This external intervention preserves the frequency of each second question even conditional on the regime. It preserves the cost and early mortality. The probability of dying before delivery remains 39/64.

| Input to the selector | Final advantage at $b=3/4$ | At $b=7/8$ |
|---|---:|---:|
| Own first reply | +1.15 × 10⁻¹³ | +9.90 × 10⁻¹⁵ |
| A draw matched to the population | −9.05 × 10⁻¹³ | −8.98 × 10⁻¹³ |
| A draw matched even to the hidden regime | −8.29 × 10⁻¹³ | −7.80 × 10⁻¹³ |

Here the smaller circuit has no copy of the disrupted wire. Its final interpretation assumes it issued the pulse selected by its own bit. The same-regime intervention tests that alignment under a frozen decoder. It uses hidden information externally. A [separate comparison](runs.md) gives the decoder the actual pulse identity and keeps the original uncompressed receipt.

## What was hiding in the apparatus?

The exact outgoing signs can themselves carry information. On a compulsory second equality measurement, the four pulse settings yield equivalent statistical questions after a known sign reversal. Three settings can encode the three possible first replies. Keeping the two physical settings recovers full performance across all 66 tested calibrations and pilot combinations. Retaining only the question class loses information in 64. If a second pulse can be skipped, the log disappears just when it may be needed. This is a cost of using action as memory.

These results address the causal role of feedback. Preassigned classical tickets reproduce the calculations. The objective, controller design and channel laws are supplied. There is no evidence here of subjective experience, native randomness or spontaneous curiosity.

**[Did I reverse the command, or did the world?](../actuator/README.md)** The same mortality law now applies to a receiver that can compare the pulse before and after its actuator. A stable pickup works even when it has unknown polarity. The cost of the reading and the routes available at delivery change when feedback becomes worthwhile.
