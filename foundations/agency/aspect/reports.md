# How could an experience enter a report about it?

[First person](perspective.md) · [Physical model](reports.py) · [Controls](test_reports.py) · [Exact counts](reports.json) · [Assumptions](inventory.json)

**A controller says which action it took.** It could be reading an internal memory, watching an indicator or sensing what moved. Even if we change each of those signals independently, the distribution of answers can conceal whether individual controllers use one source or all three. Two questions about the same action can expose the difference.

[What happens after people explain a false answer?](choice/README.md) Two human experiments vary the request for reasons. A week later both contrasts favor a shift toward the displayed answer. The original memory could still be intact. Disconnecting the saved display in the simulator separates two explanations that agree on ordinary reports. The [size of the false mark](choice/distance.md) supplies a second test. Keeping only the suggested side can reproduce the group averages while missing a within-person response.

This is a small part of a larger question. [David Chalmers](https://consc.net/papers/metaproblem.pdf#page=2) distinguishes explaining experience from explaining why people say that experience is puzzling. Our circuit has a supplied question and a one-bit response. It neither invents that question nor explains a human report of feeling.

## Which claim is at risk?

* **A separate, causally inert experience.** Removing it leaves every report unchanged. A common physical cause could produce both experience and the report, so agreement need not be a coincidence. The account still owes a reason why these particular words track this particular feeling. If fitness is identical under the substitution, selection on that fitness cannot discriminate the two. See the [arguments concerning knowledge of inert experience](https://plato.stanford.edu/entries/epiphenomenalism/).
* **An extra causal contribution.** Specify the changed physical transition, the conditions under which it changes and the predicted size of the difference. It could alter a joint distribution while leaving every single frequency fixed. [Ordinary control can do that too](../coordination/README.md).
* **One process under two descriptions.** On an [identity account](https://plato.stanford.edu/entries/mind-identity/) the very process experienced can help produce the report. Removing the experience while holding that process fixed may be incoherent. The [assignment calculation](README.md) can erase an analyst’s label. It cannot implement that metaphysical intervention. An identity account needs to say *which* process it identifies with experience and why. It need not imply Hajduch’s additional openness condition.

All three leave work to do. In particular, if the clockwork speaker would give precisely the same reports without experience, the reports alone cannot establish the premise that excludes that speaker.

## A decision with three routes to a report

Use the [binary loop](model.py) with a blank register. It issues command bit $Y$ after a possible disturbance of probability $1/4$. The disturbance can come from [a sealed ticket or an open draw](../uncertainty/sealed.md). Latch three signals for later readout.

1. M is a retained copy of what the controller issued.
2. I comes from the indicator.
3. L comes from a sensor on the working load.

Each normally equals $Y$. After commitment, independently invert any subset on three [delayed channels](../through/relay/cut.py). Each channel returns a bit from a remote identity or inversion after $2d$ ticks. The load channel models a switched actuator with faithful return. The reporter receives only those three bits. A separate observer can score the result against the issued bit. Switching a reporting path does not redo the decision.

Choose the hardware once per block with equal weights within each population. Every component agrees with the record when all inputs agree.

| Population | Each individual does this | Essential inputs per individual |
|---|---|---:|
| Select | Read one fixed route, M, I or L | 1 |
| Count | Require at least one, at least two or all three ones | 3 |

An input is essential if changing it alone can matter **somewhere**. It need not matter on this trial. For any received word with $k$ ones, both populations say one with probability $k/3$. Even the joint distribution of the emitted bit, all three returned bits and the reply agrees for each single intervention. This equivalence concerns one answer per initially unknown controller. Repeated answers from one controller have a different law.

## What breaks the equivalence?

Keep the same hardware and the same original command. Flip only M, then only I, then only L on three separate reads. For $Y=0$ these produce 100, 010, 001. For $Y=1$ all three words are complemented.

| Observation | Select | Count |
|---|---:|---:|
| Correct unaltered report | 1 | 1 |
| First two reports disagree | 2/3 | 0 |
| At least one of the three differs | 1 | 0 |

Each count rule sees the same number of ones on every read. A selector sees its own route change exactly once relative to baseline. With equal prior probabilities two reads give **5/6 identification accuracy** and three are decisive in this ideal model. Resampling the slot independently before every answer destroys all distinguishing power, even for an adaptive observer.

**Two-read optimum.** For $n$ routes take uniform selectors and uniform thresholds $1,\ldots,n$. For queries with sets of ones $X,Z$, the two probabilities of answering one twice are $|X\cap Z|/n$ and $\min(|X|,|Z|)/n$. Their difference is at most $\min(|X|,n-|X|)/n$. The single-query margins agree. The total variation distance is twice that difference. An adaptive second query may differ after zero and one, but each branch contributes at most that same bound. Disjoint sets of size $\lfloor n/2\rfloor$ achieve $2\lfloor n/2\rfloor/n$. Randomization cannot improve it. An exhaustive check covered 299,584 adaptive two-read trees for two through six routes.

## Calibrate before interpreting

Let the slot persist with probability $r$ and otherwise redraw it uniformly. Let independent report flips have common probability $e$. In the three-route experiment the distance becomes $2r(1-2e)^2/3$. The redraw gives a common product law. Independent errors attenuate the remaining two-bit correlation twice.

Measure disagreement $d_0$ when repeating a unanimous word and $d_1$ when repeating 100. In either population,

$$
d_0=2e(1-e),\qquad d_1-d_0=(1-r)(1-2e)^2\,4/9 .
$$

Thus the expected contrast between moving the single one and leaving it fixed is zero for Count and $\frac23[1-2d_0-\frac94(d_1-d_0)]$ for Select. With $r=1/2$ and $e=1/8$ that prediction falls to $3/16$. If the calibration gives zero, agreement cannot distinguish these mechanisms. Correlated errors, learning between probes, destructive reads and unobserved routes need separate controls.

The physical calculation compared both commands, all eight masks, two line lengths and three fractions of open disturbances. Switching the report mechanism changes repeated answers. Switching the **origin** of the disturbance changes none of them. Identifying the mechanism of an utterance and deciding whether it accompanies an experience remain different tasks.

~~~sh
python3 -m unittest foundations.agency.aspect.test_reports
python3 -m foundations.agency.aspect.reports
~~~
