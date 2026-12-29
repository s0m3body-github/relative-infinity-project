# Can an observer know when to spend its last measurement?

An observer must send a correct pulse through an actuator that may reverse it. Its measuring instrument may also reverse signs. **Two readings that reveal nothing about the actuator can still tell the observer whether another reading is worth paying for.**

[First protocol](protocol.md) · [Decision and spending controls](switch-plan.md) · [Agreement test](latch-plan.md) · [Proofs](math.md) · [Results and replay](runs.md) · [Assumptions](inventory.json) · [Stable reference](../actuator/README.md)

## A concrete decision

The observer has two energy units and six maintenance units. It must survive one remaining practice slot and a final delivery. It already took two input readings. The actuator's orientation is a fair coin in either history. The observer can now wait or spend one energy unit to measure the output. This comparison uses the whole surviving group at that decision, including anyone who dies subsequently.

| Earlier input readings | Probability of this history | Wait | Buy the output reading | Best decision |
|---|---:|---:|---:|---|
| Agree | 91/128 | 11/64 | 605/3328 | Buy |
| Disagree | 37/128 | 11/64 | 1373/9472 | Wait |

The difference is what the observer knows about its **instrument**. Agreement makes the next output easier to interpret. The observer can store the first input sign and compare it with the second. Using agreement to authorize payment raises correct delivery from $11/64$ to $5863/32768$ in this cell. Randomizing the switch at exactly the same purchase rate gives $89839/524288$. The randomization preserves survival and spending. It destroys the alignment between spending and the usefulness of the reading.

The size of the effect depends strongly on who is counted. From full initial reserves the two-input branch above has probability only $441/4194304$ under the tested policy. Across **all births**, the largest advantage of using the signs during paid acquisition was about **1.67 parts per million** in success probability.

## What did the observer actually need to remember?

Of 16,384 paid settings, signs improved acquisition in 62. In every one of those 62 the observer could keep its earlier measurement choices fixed and use **one agreement bit at the last purchase**. It only needed that signal in circumstances where every compatible signed history left the actuator exactly 50–50. The final decoder still received the full evidence.

Initially the bit could authorize one reading or a wait. This reached 57 optima. In the five remaining cases the same bit also had to be able to authorize **two simultaneous readings** in some reserve cells. At (6,4) in the example above the observer buys both heads on agreement and waits on disagreement. This small improvement required another physical option. No extra sign information had to reach the spending switch.

## One tick can undo an exact ambiguity

Suppose the pickup either tends to keep its orientation or tends to reverse it, with the two possibilities equally likely at birth. Alternating input and output on every tick confounds that convention with the sign of the actuator. Every possible record remains compatible with its exact opposite. No length of such a record can identify which actuator the observer has.

**Add a single idle tick between the two measurements.** The unknown convention enters twice and cancels. A real wait still costs time, exposure to death and possible loss of the calibration. A simultaneous measurement avoids the wait and needs two heads sharing the same reference.

With a fixed actuator and clean observations there is a second solution. Repeating the same location measures the pickup's tendency to reverse. Switching locations measures that tendency combined with the actuator. This recovers the [previous calibration problem](../actuator/README.md) using time in place of another physical interface.

## When the observer needs to know its purpose

With steady interfaces a single acquisition policy worked for every later choice concerning the final sign. **With drift, even the first measurement can depend on the stakes.** For one four-slot experiment the best first action is to inspect the output when a guess is compulsory. Offer a sure alternative worth 7/8 and it becomes optimal to inspect the input first. The target, noise and clock are unchanged. The [exact payoff intervals](math.md#can-one-collect-the-evidence-before-learning-the-stakes) also contain a point where both tasks accept the same first action yet their later requirements conflict.

## What this establishes

The receiver acts on uncertainty about its own measuring process. An observer can therefore assign value to a record even when that record leaves every immediate guess about the actuator at chance. The controller, objective, clock and physical access are supplied. A single bit controls one purchase in the restricted experiment. The final decoder retains the signed readings separately. Predetermined private tickets reproduce the dynamics. These results cannot establish fundamental indeterminacy, subjective experience or free will.

**Next test.** Can a receiver learn the reliability of its own measuring instrument without being given the persistence law? Compare a learner and an initially calibrated controller with the same reserve charges, missed contacts and opportunity to act. Preserve the ambiguity under alternating visits.
