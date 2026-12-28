# How long can a successor borrow its answer bit?

[Derivation](math.md) · [Evidence and reproduction](runs.md) · [Assumptions](inventory.json) · [Previous experiment](../continuity/README.md)

A successor needs to remember how its own body responds while it waits for someone else's answer. It has a stable three-state cell and a latch reserved for the incoming bit. Can it use the empty latch until the message arrives?

**Yes. That extra use has a finite lifetime even while the latch remains statistically informative.** In this model, with an independent flip probability of 1/16 per slot, borrowing never improves correct delivery after five or more slots. No sequence of reversible rearrangements of the six states can extend that deadline. The result holds at every calibrated probability that the two bodies have opposite wiring.

## The case a grid missed

The first 39 settings suggested the longest useful wait was three slots, with perfectly matched or exactly reversed wiring. The [continuous test](issued/limit.json) disproved that prediction. The best **relative advantage of storage** at four slots occurs when the two bodies have slightly different wiring probabilities. The gain is tiny, about six extra correct deliveries per million qualifying trials. It matters because it changes the answer to an exact question about the minimum memory needed.

| Chance of opposite wiring | When borrowing first stops improving delivery | Net latch flip at which reserved storage catches up |
|---|---:|---:|
| Zero or one | 4 slots | $41/226$ |
| $15/12614$ or its reflection | 5 slots | $41/196$ |
| One half | Already tied at arrival | 0 |

At four slots the gain is positive only between $23599/21598024$ and $37841/30068920$ or in the reflected interval. [Proof and complete interval check](math.md#closing-slot-five)

The receiver still has a noisy copy of the old bit at every finite wait. A residual correlation helps this task only if the receiver can turn it into a better choice of actuator program. While the message is in flight, the best code first changes which histories may be confused. Later, protecting just three classes is sufficient. The [full score curves](wear.json) include policies that fail badly when kept fixed after the noise increases.

## When the environment remembers

We also let the successor revisit its old switch once, for one energy unit. The switch is refreshed fairly with probability 1/16 per slot. The successor never sees its true setting. It can test it with the original noisy gate. This adds an environmental memory and a contact. At matched wiring the receiver gains from buying a recheck on some returns even after borrowing alone ceases to help.

| Slots waited | Borrowing, no recheck | Optional recheck | Fraction paying |
|---|---:|---:|---:|
| 0 | 14477/18432 | 232109/294912 | 137/144 |
| 4 | 462865/589824 | 60756233597/77309411328 | 13/96 |
| 8 | 462865/589824 | 3978872402861117/5066549580791808 | 13/96 |
| 16 | 462865/589824 | 462865/589824 | 0 |

The optional contact gives a strict improvement over borrowing alone in 38 of the 63 settings tested. None of the seven controls that replace the old switch with an independent one buy a recheck. At four slots with matched wiring, keeping only three stable classes and then buying selectively achieves the same score as borrowing plus that contact. [Rates, control programs and charged actions](reread.json)

**Denominator.** The comparisons condition on two energy returns of four and a donor miss. That occurs in $9/1024$ of births. All other births score zero here. For example, the four-slot optional score contributes $60756233597/8796093022208$ per birth. Better conditional control on this branch says little about an unconditioned population.

**Scope.** We supply the objective, timing, calibrated laws and controller. Reversible receipt exports a displaced bit on the departing carrier. The switch experiment consumes energy for the recheck but grants access to the surviving switch. A classical tape sampled before birth can supply all disturbances. The calculation establishes a resource limit for this task. It offers no test of subjective continuity, consciousness or fundamental indeterminacy.

## Next discriminating experiment

Send a receiver back to the old switch along a finite path. Allow only local contacts. Compare keeping the original trace, replaying an identically distributed trace independent of its wiring and carrying an internal copy. Charge travel, decay, backreaction, reset and dead arrivals on all three routes. This asks whether an apparent external memory survives the physical cost of using it.
