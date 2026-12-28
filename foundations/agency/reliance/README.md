# Can one memory change whether a risk is worth taking?

[Derivation](math.md) · [Calculations, failures and reproduction](runs.md) · [Assumptions](inventory.json) · [One-trip experiment](../retrieval/README.md)

**Yes, in a calibrated classical model. In an 18-round example the decisive opportunity to remember a movement is round 15.** Let the receiver keep that movement alone, alongside its ordinary records, and it can beat waiting. Let it keep movements from all 17 other rounds and redesign its entire strategy, and it can only tie waiting. The effect is small and sensitive to calibration.

## What the receiver can do

One receiver carries an answer locked by a donor. To deliver it at a deadline the receiver must keep functioning. At each prepared station it can accept a pulse passively, or spend fuel on a trip to an old switch. The switch returns a guess about how to steer the pulse. A third fuel unit buys the status of the gate that produced the guess. An unknown reversal between two physical contacts can make the guess wrong. A failed command can kill the receiver.

The receiver can use a diagnostic movement to complete the current command. We vary whether it may **remember** that movement afterward. Even when it forgets, it knows that it survived and can retain all earlier permitted port records, attempts and time. No one sees a correctness label. The comparison asks whether the extra record changes what the receiver should risk. [Physical preparation](protocol.md)

## A decision made before the evidence arrives

Start with either reversal equally likely. Supply 54 fuel units for 18 rounds. Between adjacent rounds the reversal toggles independently with probability $6335/262144$. This is an interior point selected from a search for a separation. All strategies may decline the first trip.

| Permitted access after commanding | Gain in survival probability over passive receipt |
|---|---:|
| All movements | $+2.8141195\times10^{-7}$ |
| Movement 15 alone | $+2.8140849\times10^{-7}$ |
| Every movement except 15 | 0 |
| No movement | 0 |
| A simple clock and three states, using movement 15 alone | $+1.4848241\times10^{-7}$ |

Baseline survival among eligible receivers is 0.09039511350. The best controller reaches 0.09039539491. It uses seven possible memory states at its widest stage, 90 rows across the 18 clock positions and about 13.90 transmission units on average, counting early deaths. A frozen controller given fresh movement samples matched to its intact local frequencies falls to 0.09039471008. [Tables, v18](portmind.json)

The delivery advantage is about **$2.08\times10^{-9}$ per birth**. Only $9/1024$ qualify and $121/144$ of their locked answers are correct. Nothing the receiver does changes the answer. The difference comes from whether it survives to deliver it.

A simpler controller makes the dependence visible. If the first gate is closed, wait for the rest of the run. Otherwise steer whenever open through round 17. Enable the last trip only after an open live movement at 15 or any live steering at 16 or 17. These instructions need three persistent states and the supplied clock. Inverting the stored movement independently with probability below 0.11151238 still beats waiting at this particular calibration. A small change to the environment can matter much more. In [c18](portmind.json) the same simple policy loses.

## Which memories are useful together?

We varied the dates on which the receiver may copy the movement into persistent memory after a command. The receiver can use the movement in the immediate command on every date. It can always remember other permitted records. More permissions cannot reduce the optimum. That let us [classify 8,372,224 combinations of environment and calendar](portvalue.json) by solving 168 endpoint problems and checking the 80 decisive endpoints with a second method.

At 15 rounds two nearby settings gave quite different rules. Each group in the table is a minimal set of dates sufficient to beat waiting. Having every date in **any one** group is necessary and sufficient. Other records remain available.

| Drift example | Minimal groups of dates | Winning calendars out of 32,768 |
|---|---|---:|
| a15 | {11} or {1, 3, 7, 8} | 17,408 |
| c15 | {1, 11} or {3, 6, 11} or {6, 7, 11} | 11,264 |

In c15 every movement date tested alone appears dispensable. Removing date 11 from the complete system destroys the entire advantage. In a15 the four-date alternative gains only about $8.17\times10^{-17}$ in survival probability. The exact ordering is meaningful for the specified equations. These are deliberately selected boundary cases. [Proof and scope](math.md#which-dates-can-matter)

## How little of the improvement may be learning

With a constant reversal and full fuel the receiver can first beat waiting at round 12. Survival rises from 20.14% to 20.91%. The best receiver that forgets every movement gets within $1.84\times10^{-12}$ in survival probability of the best one that remembers them. Surviving an attempt strongly selects the receivers whose sign convention happens to work. A rising success rate among survivors is poor evidence of individual learning.

The [all-horizon proof](math.md#why-three-persistent-states-suffice-at-a-static-fair-start) gives a three-state controller and the exact difference for every finite deadline. The [fuel sweep](portfuel.json) keeps a fixed-sign strategy, passive receipt, informed calibration and both history-based policies distinct.

## Two useful challenges

* **Compulsory exploration can mislead.** With a fair start and a compulsory first attempt, a memory bit raises two-round survival from $7889/16384$ to $16023/32768$. Passive receipt twice gives $49/64$, much better than either. [Replay and drift](portlesson.json)
* **A supplied bias can make a genuine gamble worthwhile.** With two stations and 7% drift, give the positive orientation probability $41613/44828$. A receiver storing one movement sacrifices immediate survival and gains $637/3276800$ by the deadline. The strongest erased receiver can only tie waiting. [Whole interval and reversed calibration](portcut.json)

## Scope

The initial belief, dynamics, goal, clock, prepared stations and policy design are supplied. The receiver uses its own consequences during one life. An external solver designs the tables. The controller does not learn the physical law from scratch. Predetermined private tickets matched the tested histories. The experiment cannot identify the fundamental source of uncertainty or establish subjective experience.

The next challenge is to make the cost of obtaining the drift calibration part of the lifetime. Give the same receiver several plausible environments, charge for observations and keep the forecast frozen until the receiver commits. A robust policy may simply wait. That outcome would constrain the value of this mechanism.
