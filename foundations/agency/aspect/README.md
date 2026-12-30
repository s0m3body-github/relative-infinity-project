# Can experience be part of a world without improving its performance?

[Agency](../README.md) · [Study plan](protocol.md) · [Model](model.py) · [Exact results](aspect.json) · [Assumptions](inventory.json) · [Ordered human reports](sequence/README.md) · [Counter exchange](sequence/exchange.md)

**Hajduch's starting point is first-person experience.** An account of the whole world should make room for the fact that somebody experiences it. An account of behavior can be accurate while leaving that question open. The proposed subject could experience the very process that thinks and chooses, with no second force acting on the body and no additional success on any task.

**What makes me this individual?** Hajduch proposes that the irreducible quantum uncertainty involved in a person's ongoing choices is part of their uniqueness. An experiment may replicate a report, memory or probability law. Assuming it duplicates the experiencing person would contradict this interpretation. [What can be copied, and what remains open?](individual.md)

[Why does it feel like being me?](perspective.md) separates the first-person question from uniqueness and asks when a system would need to investigate its own control.

[How does an action get into a report?](reports.md) compares a controller that consults one record with another that can use all three. Two reads of the same decision can uncover a difference invisible to every single probe. This tests a causal route to an answer. The [choice-blindness comparison](choice/README.md) asks what changes when people have to give reasons. The [sealed-tape theorem](../uncertainty/sealed.md) sets the limit on conclusions about openness.

## What is assumed and what follows?

Let $C$ mean that a subject experiences an episode, $F$ that the subject has the capacity for free choice during it, and $O$ that some relevant internal alternative remains physically open given the complete preceding world and fixed inputs. Hajduch proposes

$$
C\Rightarrow F,\qquad F\Rightarrow C\land O.
$$

Capacity may concern an internal choice. Blocking the ability to communicate or move need not end that capacity. The two directions make $C$ and $F$ coextensive in this interpretation. Neither can serve as independent evidence for the other. The extra constraint is $C\Rightarrow O$. A genuinely open alternative by itself gives no converse.

**Conditional exclusion.** Any finite assembly of deterministic processors with fixed inputs, wiring, timing, arbitration and initial state has a unique next state if its update is well defined. Apply this fact successively, including every register and random generator seed. The whole history is fixed. The proposed axioms therefore exclude consciousness in that closed assembly at any size. A physical disturbance entirely blocked before it can enter any relevant loop cannot change this conclusion about the computation.

For a subject who accepts their own experience, these premises imply that something in the physical process supporting it must be genuinely open. This is a cost of the hypothesis. Independent evidence that every relevant alternative was already fixed would challenge the premises. The deduction alone cannot locate the process, establish a quantum origin or assign a value to a brain from data. A real device with an effective open input also falls outside the deterministic proof. The [comparison with Aaronson and Kleiner & Hoel](individual.md#could-a-perfect-forecast-count-against-this-view) explains why a perfect probability forecast still leaves this question open.

## A constructive consistency result

Take any world law and any allowed experiment, including a controller that reacts to its records. Let $h$ include the complete physical history, actions, internal changes and reports. Choose a rule $\Phi$ assigning experience to particular physical events. Define the extended model by

$$
P_+(h,e)=P_0(h)\,\mathbf1\{e=\Phi(h)\}.
$$

The subjective aspect belongs to the event already doing the causal work. The observer has no separate instrument for querying the assignment. Summing over $e$ returns $P_0(h)$ for **every** $h$, under every common intervention. Consequently the likelihood of each physical observation and the expected value of any physical performance measure are unchanged. This works even for a report about experience, which the underlying law must already generate.

This proves equal physical predictions if the assignment supplies no additional input to dynamics. It adds a premise, so equal predictive fit gives no equality of descriptive cost or explanatory adequacy. It does not derive experience or show why a report should track it. Physical observations alone cannot select among such assignments. A change to the transition law would need a separate comparison. Equality of performance alone would be a weaker requirement.

## An example with a positive assignment

The following is one exploratory bridge from physical organization to a proposed primitive aspect. **Its sufficiency rule is an added assumption.** It is deliberately simple enough to see which unlikely systems it would include.

A local register $M$ receives a requested flip $u$. Put $m=M\oplus u$. An event $Y=m\oplus B$ becomes the next memory and can drive an outward display. A hidden slot contains a flag and a ticket $b$ prepared in advance. The flag opens with probability $\lambda$. A closed slot uses $B=b$. An open slot uses a genuinely unresolved event. Both sources have probability $p$ of one. Flags and tickets are independently prepared for every slot. The [protocol](protocol.md) specifies one possible quantum reading of the open event. Genuine indeterminacy is postulated. The program evaluates distributions exactly.

Consider three separate quantities.

* $U=4\,\mathbb E[\operatorname{Var}(Y\mid X,u)]$ measures openings in the effective internal decision. $X$ is the **complete** state immediately before the event, including flag, ticket and any hidden seed. Conditioning only on what the observer knows would credit ignorance.
* $D$ is the absolute change in the chance of $Y=1$ upon setting $m$ to one versus zero, with the same source ensemble. It measures the register's influence on the distribution.
* $R$ is the absolute change in the probability of writing one into the next memory upon setting $Y$ to one versus zero at fixed prior memory. It measures the return path.

As a trial rule, assign a primitive experiential and choice aspect to the event when its conditional variance, $D$ and $R$ are all positive. Weight its contribution by the product of those three factors with the variance multiplied by four. This interprets a physical choice as having a subjective side. The assignment never steers the simulation. The mean proposed weight per opportunity in the intact loop is

$$
W=UDR=4\lambda p(1-p)|1-2p|.
$$

The result follows because closed slots have zero conditional variance, open slots have variance $p(1-p)$, the two conditional decision probabilities are $p$ and $1-p$, and $R=1$. The product is one choice of scale. These axioms do not specify a unique scale.

At fixed $0<p<1/2$, increasing $\lambda$ makes more choices genuinely open while preserving all ordinary statistics. Disconnecting the external display preserves $W$. Blocking the write and holding memory fixed gives $R=0$. Filtering the disturbance before $Y$ gives $U=0$. With $p=1/2$, even an open source has $D=0$. Raw unpredictability can be maximal while the register has lost distributional control. If every isolated random event is to rank above every deterministic process, that ordering can be kept for **openness** alone. Requiring a consequential loop restricts which openings enter $W$.

## What a deterministic alternative keeps

Choosing to study open alternatives gives one hypothesis research priority. It gives up generality if we exclude deterministic alternatives at the outset. Deliberation can be the physical cause of an action even when the preceding state determines both. Change the evidence available before deliberation and the same deterministic rule can produce a different action. That intervention compares different preparations. Openness asks whether several outcomes remain possible from **one complete preparation**. A [compatibilist](https://plato.stanford.edu/entries/compatibilism/) can accept the causal point and reject the requirement of openness for free will.

Observers can disagree about a common event. Agreement can provide evidence of access to the same event, subject to shared errors. Agreement plays no role in making that event real. The [report study](reports.md) treats the emitted command and the claims about it as distinct events within one history.

## Identical behavior, different assignments

At every ordinary history the unused ticket and the open event have the same conditional law. The register, internal result and display therefore have the same next-record distribution for all $\lambda$. Induction covers any finite adaptive sequence of allowed inputs. This second equivalence concerns **different hidden sources** and has a narrower scope than the assignment proof above.

| Share of open slots at $p=1/4$ | Proposed mean $W$ | Chance the hidden ticket agrees with the effective disturbance if exposed |
|---:|---:|---:|
| 0 | 0 | 1 |
| 1/4 | 3/32 | 29/32 |
| 1/2 | 3/16 | 13/16 |
| 3/4 | 9/32 | 23/32 |
| 1 | 3/8 | 5/8 |

An analyst with any quantity of ordinary records must give estimates with identical distributions at the two endpoints. For any estimate $z$, $|z|+|z-3/8|\ge3/8$. Thus at least one endpoint has mean absolute error at least $3/16$. The constant estimate $3/16$ attains this worst-case bound. **There is no uniformly more accurate behavioral estimator of this score in this family.**

An additional physical channel exposing $b$ changes the problem. A closed disturbance agrees with it surely, an open one with probability $p^2+(1-p)^2$. This gives the last column. It tests a source mechanism under a new access assumption. It says nothing about whether the event feels like anything.

## What a human comparison would require

A positive human value would outrank every closed deterministic computation under this rule. Assuming human experience as a starting datum and reading the above implications backwards into a brain score would make the comparison circular. An independent calculation would have to locate the relevant events, justify genuine conditional openness and show how they enter a continuing individual. It must address replicated records, sleeping or immobilized people and disconnected loops without turning a count of displays into a subject count.

One useful challenge is that this trial rule admits a very small open controller. If that is too permissive, the missing ingredient is a law specifying which events belong to **one** subject. Compare coupled and disconnected controllers under the same supply of alternatives. The [identity question](individual.md) precedes any brain score. [Boundary experiments](../boundaries/README.md) provide controls. No neural or processor data have been fitted here.

## What happens with several records?

The [joint-event test](../shared/README.md) keeps the binary score on a single choice, including one copied onto many displays. Ordinary sequential addition can make the answer depend on the order of calculation. The [four-station comparison](../../present/answers/records.md) tests three mechanisms on the same physical records and describes what a latch can reveal.

## Evidence and reproduction

The [plan](protocol.md) preceded the calculation. The [27-job study](aspect.json) covered 100 combinations of disturbance, opening share and circuit, all 128 three-step binary command trees per combination and 66,560 positive-mass record comparisons. Commands can depend on previous internal results. The [independent tape enumeration](model.py) chooses all disturbances before reading any commands. The tests separately sum over the assigned aspect and compare both the hidden-source and ticket-channel predictions. The finite sweep illustrates the two proofs above. It is a mathematical check, with no hardware intervention or empirical evidence for consciousness.

Run the shared scheduler study **agency-aspect** at this revision. For a serial comparison inside a scheduled job, use standard Python from the repository root.

~~~python
import hashlib, json
from pathlib import Path
from foundations.agency.aspect import study

saved = json.loads(Path("foundations/agency/aspect/aspect.json").read_text())
for path, digest in saved["sources"].items():
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest
rows = {k: study.evaluate(k) for k in ["tests", *study.PARTS]}
assert json.loads(json.dumps(rows)) == saved["results"]
assert json.loads(json.dumps(study.review(rows))) == saved["audit"]
assert not saved["flags"]
~~~
