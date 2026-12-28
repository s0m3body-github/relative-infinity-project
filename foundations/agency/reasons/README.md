# When is it worth learning what you control?

[Agency](../README.md) · [First predictions](protocol.md) · [Reserve experiment](reserve-plan.md) · [Derivations](math.md) · [Runs and reproduction](runs.md) · [Assumptions](inventory.json)

**The same controller can be too depleted to afford a diagnostic, benefit from paying for it, then have no reason to investigate once both needs are met.** A diagnostic tests which of two lines actually affects the next event. Here its price comes out of the energy that must keep a memory functioning.

We supplied the criterion of returning a stored mark by a deadline. The controller learned the consequences of its options from other test cells. Nobody labelled the right line, the preferred pulse or the decision to buy. The controller, training apparatus, available interventions, empirical estimates and rule for choosing the highest estimated return are designed. A single organism acquiring its own goal remains an open problem.

## A decision before feedback

A test cell has energy and memory maintenance reserves. An ordinary pulse adds three units to one of them. A passive cell receives either pulse with equal probability. A command costs one energy unit and directs a port. A hidden switch decides which port supplies which pulse. A diagnostic costs another unit, gives a provisional report, permits an intervention and returns a movement. It uses the same hidden switch. Two steps of computation and ageing plus independent shocks follow. A depleted cell falls silent permanently.

During calibration, cells with known wiring teach how often a mark returns after each anonymous pulse at different reserves. Separate, well supplied cells teach how probe operations, movements and commanded ports predict pulses. The controller receives neither a switch label nor the shock probabilities. Freeze both records before combining **uncertain wiring and a shortage** for the first time. The examiner enumerates the hidden alternatives after commitment.

| Initial energy, memory | Best without test | Best after spending one unit | Learned choice | Best possible outcome attained |
|---|---:|---:|---|---:|
| 3, 3 | 50% | 17.578125% | Skip | 32/32 |
| 5, 3 | 62.5% | 71.875% | Buy | 32/32 |
| 7, 3 | 62.5% | 95.3125% | Buy | 32/32 |
| 5, 5 | 100% | 98.4375% | Skip | 32/32 |

Each row compares **probabilities of a returned mark**, including all charges. The last column counts independently seeded fits attaining the optimal probability at 4,096 samples per condition. A good choice still allows failure. The [smaller trials](runs.md) include incorrect choices. [All rules and exact evaluations](inspect.json)

At (5,3), a movement borrowed from an unrelated switch preserves the observable movement frequencies conditional on the report and operation. It destroys their predictive relation to the pulse. With the original policy still installed, return falls to **50%**, below skipping. Substituting an independent report at decoding gives the same loss. Relearning from the unrelated apparatus restores 62.5% by skipping. At (7,3), 28 of 32 relearned policies still bought the useless diagnostic. Both options achieve 62.5% there. An investigator scoring only the returned mark would miss that wasted expenditure.

## Does the choice follow a line or an outcome?

A separate [test](reserves.json) gives the controller the current wiring calibration. At (2,3) the best command restores energy. Refill only energy to (5,3) and the desired pulse becomes memory maintenance. Reverse the ports and the command changes again. The combined refill and exchange had never occurred in training. At the largest budget all 32 fits chose correctly on their first attempt. Across the four combinations they got 128/128. Keeping the original port map gave 64/128.

Replacing either learned record alone gave **0/128**. Replacing both gave **128/128**. Two wrong binary mappings can cancel, so the final action alone cannot establish that either internal representation is correct. Reversing sensor polarity also gave 0/128. With an independent balanced pulse for every command, matching the original marginal under balanced exploration, paid commands fell from 128 to zero. A blocked actuator separately offers only passive receipt.

## What makes a diagnostic valuable?

* [One retained bit](math.md#changes-that-cancel-in-the-average) distinguishes a changed action from a change in action frequency. Reversing the provisional report every time changes 43.75% of matched actions and leaves the frequency unchanged. Remembering the report permits 93.75% identification, compared with 50% from movement alone.
* [Commitment](math.md#how-long-must-a-choice-stand) determines how long the information pays. A learner with one unit to spend buys before three locked uses. If ordinary feedback lets it switch after every one or two uses, even indefinite repetition cannot repay that price in this model.
* [Coordinated later choices](math.md#coordination-can-conceal-replacement) can preserve a collective statistic. With poor initial visibility the cheapest way to reach a given score can discard **every** earlier choice. Requiring each choice to retain causal influence changes the bound.

## What remains of the question about free will?

Hajduch's proposed necessary conditions are genuinely open alternatives and an experiencing subject. His qualification concerns the capacity to influence an available control. With no available control the experiment cannot test that capacity. With a live control we can change a learned record and ask whether the outcome distribution changes. A disconnected control tests the link. None of these interventions identifies an experiencing subject or distinguishes intrinsic indeterminacy from a preassigned tape. The present simulations use classical pseudorandom inputs. No claim about improved intelligence from uncertainty is needed.

The next test should **charge the same individual for learning and for staying functional**. Give a learner only its own previous receipts and the risk of permanently losing its record. Hold the initial endowment fixed. Compare against a no-test policy and a controller trained on expendable copies. Count every lost learner from initialization, including those that fail before their first useful decision. That would expose the cost we currently transfer to the training apparatus.
