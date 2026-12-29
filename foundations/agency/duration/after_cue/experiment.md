# Can a single bit answer the next question?

**Proposed test. No participant has been scored.** The [two-interval experiment](README.md) allowed a listener to encode the entire sequence as “short first” or “long first”. A stronger design holds the total, number of tones **and** rank order fixed, while varying two pieces of timing information independently.

## Stimulus and response

Five tone onsets define four intervals. Choose one row uniformly with replacement on every trial. Durations are in milliseconds. Use identical tone waveforms. The third onset is always at 1,000 ms and the fifth at 3,120 ms.

| Profile | First | Second | Third | Fourth |
|---|---:|---:|---:|---:|
| A | 280 | 720 | 840 | 1,280 |
| B | 280 | 720 | 1,000 | 1,120 |
| C | 440 | 560 | 840 | 1,280 |
| D | 440 | 560 | 1,000 | 1,120 |
| Fixed scoring midpoint | 360 | 640 | 920 | 1,200 |

After the last onset allow the same 3.12 s retention period each time. Only then choose one position uniformly and independently of everything available to the listener. Show the position, let the listener reproduce that interval with two key presses and record their separation. Use one fixed response window chosen before testing. Count a success if the separation lies on the correct side of the midpoint for that position. Ties, missing, late and malformed responses count as failures. Preserve every assigned trial in the denominator. Record actual sound onsets and raw key times. Keep stimulus codes, random choices and the scoring computation inaccessible until the response is committed.

## Why the ceiling is 75%

The first two positions ask opposite versions of one binary question. The last two ask opposite versions of a second independent question. This implements the classical two-to-one [random access code](https://arxiv.org/abs/0810.2937).

Define the memory limit at the instant before the request. Count the **entire accessible record of this trial**, including a remaining sound, a partially prepared movement, a timing reference or an external display. The restricted model permits two distinguishable states. Previous trials and shared randomness can influence the encoding and decoding rules if independent of the current profile and request. Fix them first.

For each of two memory states the best decoder guesses each bit by the majority of the profiles assigned to that state. It can therefore answer both bits perfectly for at most two of the four profiles. Each remaining profile costs at least one error in two equally probable questions. Remembering the first bit and guessing the other attains 75%. Averaging over independent randomness preserves the bound.

| Accessible states | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| Maximum expected success | 50% | 75% | 87.5% | 100% |

[Two exhaustive calculations](design.py) agree, one assigning profiles to states and optimizing the answers, the other choosing the possible answer strings first. The proof allows unlimited computation on the retained record. A single real number can represent four states, so this test addresses distinguishable values rather than the number of physical variables.

## Decision and failure cases

As one candidate fixed design, score **256 consecutive assigned trials** for one listener. An outcome of at least **209 correct** has upper-tail probability at most 0.00720 under the two-state model. At 208 the bound is 0.01092. The ceiling applies conditional on each past history under fresh choices, so the binomial tail with success probability 0.75 bounds the count even for adaptive strategies. This follows by coupling each outcome to a uniform draw at its conditional success probability. Use one predeclared test length, with no optional stopping or post hoc listener selection. The other lengths in [the calculations](results.json) are planning comparisons. Multiple tests require a new error budget.

* If the first pair is requested 75% of the time, a bit can score 87.5%. If the queried pair is known during encoding it can score 100%. A reference carrying one extra bit can also restore 100%.
* A listener who answers only the known pair can score 100% among completed trials and 50% among assigned trials.
* With each onset displaced independently by at most 29 ms, strict ordering and the intended side of each midpoint survive every extreme combination. At 30 ms an adjacent tie is possible. At 40 ms a scoring midpoint can be reached. These are engineering limits from the proposed profiles. They do not establish achieved apparatus accuracy. Verify actual onset errors and check that residual timing cues cannot reveal the profile before interpreting a result.

Passing excludes the specified complete two-state restriction under those controls. A conventional four-state lookup table suffices for ideal performance. A miss can also reflect perception, motor noise or attention. Neither outcome identifies consciousness or a quantum input.
