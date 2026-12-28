# Can survival look like learning?

[Agency](../README.md) · [Earlier training on expendable cells](../reasons/README.md) · [Mathematics](math.md) · [Energy as memory](refill.md) · [Evidence and reproduction](runs.md) · [Assumptions](inventory.json)

**Two controllers finish with almost identical average survival. One learns which wiring it has. The other makes survival itself depend on which wiring it was born with.** The second controller can discard its first diagnostic record. An observer looking only at the survivors could mistake the selection effect for individual learning.

Each simulated individual has one lifetime. It starts with energy, memory maintenance and an unknown fixed wiring convention. An independent switch changes the routes each round. The individual can spend energy to probe the switch and to direct a resource pulse. Its only later feedback is the pair of surviving reserves and any records it kept. Exhaustion is irreversible. Every probability below counts all births, including deaths before the first receipt.

## The cost of reaching a deadline

Start with three energy and eight maintenance units. One pulse adds six units to one reserve. A test and a directed command each cost one. The learner receives a model of possible events and computes what to do from its own evidence. It has no answer tables or experience from other individuals. For the reference case the gate opens with probability 7/8.

| Policy fixed at birth | Survive first round | Survive round seven | Survive round eight | Expected completed rounds through eight |
|---|---:|---:|---:|---:|
| Maximize completed rounds | 87.5% | 5.4432% | 3.2684% | 2.5388 |
| Skip first, then maximize survival to eight | 87.5% | 5.2574% | 3.2794% | 2.4555 |
| Test first, then maximize survival to eight | 50% | 4.8536% | **3.3893%** | **1.7734** |

The test-first strategy trails the skip-first strategy at every earlier round. The crossing at eight survives an independent forward count of the entire histories. Its gain is about **0.110 percentage points**. The expected number of completed rounds falls. The choice of what to preserve already encodes a preference. [All three survival curves](sieve.json)

There are 33 strict first-action conflicts between these two criteria at a **common horizon** among the 512 six-unit comparisons. All favour testing for the deadline and skipping for the expected count. In contrast, with the original three-unit pulse there are no strict conflicts at a common horizon. Both criteria favour testing at (8,4) through two rounds. Extending the horizon to nine changes that verdict. [Why the distinction matters](math.md#two-objectives)

## Who survived?

At the same eight-round deadline, change the first command and the record allowed to cross the first boundary. Allow complete local recall thereafter. The two wiring types are equally frequent at birth. In each column the denominator includes every birth of the indicated type.

| First paid rule and retained record | First survival by wiring 0 / 1 | Round eight, wiring 0 | Round eight, wiring 1 | Round eight, pooled |
|---|---|---:|---:|---:|
| Favour wiring 0, reserves alone | 93.75% / 6.25% | 6.769406% | 0.008831% | **3.389119%** |
| Require equal first survival, best reserves alone | 50% / 50% | 2.412761% | 2.412761% | 2.412761% |
| Command the report, keep movement | 50% / 50% | 3.610033% | 3.168621% | **3.389327%** |
| Command a fixed port, keep report and movement | 50% / 50% | 3.389327% | 3.389327% | **3.389327%** |

The first and last pooled answers differ by about 0.00021 percentage points. The underlying histories are very different. Only the scorer sees the true wiring. Every controller can condition on having survived. The reserves-only strategy uses a prior appropriate to that fact. It can still learn from later actions.

**One bit suffices at the first boundary for the full pooled optimum.** We checked all 324 paid first rules. Under equal first survival, losing the record entirely leaves even the best such rule below skipping. Charging each survivor a further energy unit for a dedicated register also changes the conclusion. Even the best balanced full-record purchase then reaches only 2.529842%. This tariff applies to every first survivor of a paid rule, with no compression or conditional discount. [Rules and controls](math.md#what-survival-reveals) · [Counts by wiring](survivors.json)

## A reserve can also be the record

In a two-round experiment with three-unit pulses, spending an additional energy unit on selected histories writes a useful mark in the reserve. Silently restoring the energy can merge those histories. We confirmed the contributed cutoff of 7/72 for a stable wiring and found a cheaper encoding that fails sooner, at 1/13. A joint bound covers both unannounced restoration and changes of wiring. [Proof and limitations](refill.md)

## What the learner brings into the world

The planner receives a prior, candidate dynamics, a clock, accurate readings and a criterion. It updates from its own local history and searches potential futures. The simulator scores those choices independently. The untrained controller can estimate both a persistent polarity and an unfamiliar device rate. Its model of the possible rates matters. Across 128 starts and deadlines, 34 admit two gate rates requiring opposite first actions before any receipt. The same birth record cannot guarantee both choices. [Calibration challenge](math.md#what-cannot-be-learned-before-the-first-action)

The model gives a reason **within the specified objective** to pay for evidence. It leaves the origin of the objective, physical construction of the planner and its own computational costs open. Preassigned private tapes reproduce the same statistics. No inference about native indeterminacy, subjective experience or free will follows. In Hajduch's terms the experiment addresses the use of an available control.

A useful next experiment is to replace the external deadline with an unpredictable future demand generated by another physical process. Compare immediate functionality, continuation, retention and demand fulfilment on the same initial population. Keep the two wiring-specific results and the price of retaining a record visible throughout.
