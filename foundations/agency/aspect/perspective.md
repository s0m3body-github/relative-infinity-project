# Why does it feel like being me?

[Experience premise](README.md) · [Individual continuity](individual.md) · [Action and return](../recognition/return.md)

**A controller that trusts a perfect echo can do worse than guessing.** Keep both indicators exactly as they were and switch the load behind them. The same controller now gets the load right **1 time in 8**, down from 7 in 8. Guessing gives 4 in 8. The controller learned a reliable way of finding its echo, then relied on a relationship that the new wiring broke. [See the controls below](#what-happened-on-stored-inputs).

That error is measurable. Why anything feels like being the one who acted is a separate question. A fingerprint may identify the actor uniquely and leave the question untouched.

## Does one world have to pick one person?

[Christian List, *A quadrilemma for theories of consciousness*, §§2–3](https://doi.org/10.1093/pq/pqae053) asks whether irreducibly first-personal facts, multiple conscious subjects, one world and jointly realizable facts can coexist. Here is a candidate answer for discussion. Hajduch has not adopted it as an axiom.

Keep the last three. Give up the first in List's strong sense. When Martin says “I am Martin” and another person says “I am someone else”, the two utterances refer to their respective speakers. A single world can contain both perspectives. The model describes a subject having a particular experience and having a particular way of accessing it. It adds no further fact selecting one subject as the unique centre of reality. This is the cost of the answer in §3.1. Anyone who regards that first-person fact as irreducible has reason to reject the proposal.

[Vincent Conitzer](https://arxiv.org/abs/2008.13207) argues for connecting a privileged present and a privileged subject. Try a world with one common update and two local observers. The update number could be shared while the origin of each action depends on the local body. A dynamics that picked out one time slice would still need a separate rule to pick one of those bodies. This example separates bookkeeping choices. It gives no account of why there is a feeling in either body.

### How this fits the simulator

For each preparation and realized history the simulator generates every observer’s local record from the same events. List’s §3.1 answer fits that design. It lets us write down both speakers’ reports without selecting a privileged speaker. The design by itself cannot decide whether those records leave something out of reality.

The [physical study](../coordination/README.md) asks which inputs can change a decision. The [interpretation](README.md) adds a condition on what could experience it. It excludes a fully predetermined subject by assumption. It gives no sufficient condition for feeling, no rule that picks one subject and no reason why either speaker asks the question. A successful prediction of control earns no evidence for that extra premise.

## When does a report count?

Take another person's testimony seriously. Record what they report, with the conditions for attention, recall and communication. Keep the report distinct from its proposed cause. Under the [matched experiment](../validation/README.md#what-follows-from-the-interpretation), changing the origin of the choices leaves the joint law of every accessible report unchanged. Every report with positive probability then has likelihood ratio one for the two origins. Asking “why me?” is itself such a report. The openness premise received no test here.

The clockwork person is a cost of the interpretation. It would deny experience even to a wholly predetermined speaker giving the same account. Discarding that speaker's evidence solely because the thesis requires the verdict, then counting the remaining agreement as support, would be circular. Keep the inference rule fixed across preparations or give independent evidence for changing it. [Kleiner and Hoel's substitution argument](individual.md#what-if-two-systems-give-the-same-report) explains the conflict if predictions are disjoint.

[How does a report get produced?](reports.md) compares three readings of one command and tests competing routes to a statement about it. A common cause, an additional physical influence and one process described from two perspectives have different explanatory commitments. The question of why anyone feels anything remains open.

## A question a machine could need to ask

Two indicators move. One echoes the controller's action and one replays a different trial. A hidden switch decides which one actually controls a later load. Assume the echo and the load share a connection. Withhold the switch position. Can the controller learn to spend a probe only when its own evidence is ambiguous?

The [existing recognition calculation](../recognition/return.md) gives a benchmark. For one fair action bit with independent imitation the indicators disagree half the time. In that case the stored action identifies the echo. On a tie each possible connection still has probability one half. One more independent probe raises expected accuracy on those ties from one half to three quarters. It adds nothing on disagreements while the switch stays fixed. At a positive cost below a quarter of the value of a correct answer, a controller with just one further opportunity should buy it only on a tie. The objective, available actions and deadline are supplied.

Freeze the controller. Swap the load independently of the indicator wiring, and substitute an imitation that sees the action before committing. A system that still trusts a perfect echo can be wrong about what it controls. Retain the same early history and change only one later physical connection. Score the actual load. A fixed verbal answer earns nothing.

## What happened on stored inputs?

The [policy calculation](../recognition/ask.py) covers all 128 equally weighted seven-bit tapes. These specify the side, two actions, two imitations and two independent values for a disconnected wire. The training table totals credits for each possible final command under each local history. Working back one step, it compares both immediate commands with the later credit minus a probe price of 1/8. It never receives the hidden side as an input. Ties in value go to the first command. The first action is supplied. This is exhaustive offline optimization in a known task environment. There is no claim of learning within one lifetime or of unseen training data.

| Frozen comparison | Extra probe | Correct load | Mean credit after cost |
|---|---:|---:|---:|
| Never ask again | 0 | 3/4 | 3/4 |
| Always ask again | 1 | 7/8 | 3/4 |
| Learned table | 1/2 | 7/8 | 13/16 |
| Give the imitation advance access to the second probe | 1/2 | 3/4 | 11/16 |
| Swap the working load behind identical indicators | 1/2 | 1/8 | 1/16 |

With no retained action even a refitted table reached only 1/2. A disconnected wire or a complete copy also gave the frozen policy 1/2. The cut can create an unseen history, which defaults to the first command. Extending transport from four to ten links preserved the answer. The simulation includes the [existing wire](../recognition/returning.py). Lookup, payment and preparation are external.

The preview test gives a reason to protect an action until the imitation commits. A well-sealed tape works here. The [light bench](../through/photons/bench.md) becomes useful if we need to establish when a signal reached the physical apparatus, whether it leaked to the imitation or whether a bypass survived disconnection. The present one-switch design would need a second indicator and an independently wired load for this proposal. Neither a request for evidence nor its correct use establishes subjective experience.

~~~sh
python3 -m foundations.agency.recognition.ask
python3 -m unittest foundations.agency.recognition.test_ask foundations.agency.recognition.test_return
~~~
