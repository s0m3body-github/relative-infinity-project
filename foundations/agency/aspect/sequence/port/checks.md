# Can a reader locate the write?

[Timing experiment](README.md) · [Proofs](proof.md) · [Assumptions](inventory.json)

## A command that survives a delay

Latch the first majority $M\in\{-1,+1\}$. An independent fair challenge $C$ arrives **after** commitment. The sender requests $MC$ on every intervening slot. The final reader receives $M$ and the ordinary late word, with no view of the challenge or intermediate messages. It guesses $C$ by multiplying $M$ by the late majority. A new task has been supplied here. The earlier question was which device is present. This question asks whether an instruction reaches a reader given the updating device.

Let $p_+,p_-$ denote the expected posterior weight **aligned with $M$** after confirmation or opposition. The posterior's ordinary expectation identity in [the proof](proof.md) means an arbitrary fixed gap of ordinary reports has no effect after marginalizing those reports. This requires sufficient counter range and no other forced writes. Individual realizations can move substantially. For an odd late block of length $m$ the reader succeeds with probability

$$
P_C=\tfrac12+\tfrac12 d_m(p_+-p_-).
$$

The late word by itself has the same distribution under either instruction, since averaging over the fair first sign makes its mixture weight exactly one half. With the latch at the 882-probe design, success is 99.752% forward and 50.931% backward. In the fixed emitter the clean read is at chance. In [challenge.json](challenge.json), information_bits is the binary decoding lower bound $1-h_2(1-P_C)$, about 0.975 bits forward, using the fact that the guess and its error bit determine the challenge. Asymmetric errors can make the actual information larger.

## An exact impostor

Give a downstream display the early majority and the requested sign. This lets it recover $C$. Its calibration includes the two probabilities $p_+,p_-$ for this schedule. Draw **one** sign at commitment, matching $M$ with probability $p_C$ using the appropriate subscript. After the delay, emit each bit equal to that stored sign with probability $b$, independently. Leave the fixed device behind this display untouched.

Given $M,C$, both displayed words are mixtures of the same two product distributions with the same weights. This reproduces the full joint law of **latch, challenge and late word**, even when scored by someone who knows the challenge. Calibration and the display's own random source are additional resources. The equivalence does not include the full early word, intermediate emissions, receipt flags or the display's inner state.

A protected tap can compare the first late emission with its displayed copy. A genuine wire agrees by construction. In the specified independent replacement display the probability of disagreement is

$$
\tfrac12-\tfrac12(b-a)^2 d_n(p_++p_--1).
$$

Indeed the two signs are conditionally independent given $M,C$ with means relative to $M$ of $(b-a)d_n$ and $(b-a)(2p_C-1)$. The mismatch probability is about 50% in the forward 882-probe case. A display allowed to see the tap could evade this control. We checked the short case by summing whole words at gaps 0, 8 and 32. The mismatch there is about 29%. Mere corruption of a display confined to the ignored intervention period has no effect at all.

## Other controls

* With perfect delivery and eight total probes, the best tested opposing-message split is 1 ordinary, 4 attempted, 3 ordinary. It gives 89.86% versus 94.24% using direct counter access at the same probe budget. We enumerated odd observation blocks for 2,856 rate, acceptance and timing combinations. This is optimal within that family alone.
* With independent delivery 1/4, one initial report, one opposing attempt and one final report, agreement in the fixed case is $p=a^2+b^2$. The updating probability is $(1-r)p+r/2$. Successful opposition brings the count to zero. For repeated independent initializations compare the two binomial likelihoods, including every trial. This pays for a new preparation and fresh selector per run. It would fail as a test against a common permanently disconnected channel.
* The four-label timing comparison conditions on a fixed hidden phase and averages all four uniformly. It matches accepted opportunities, including substitutions that leave the actual sign unchanged. It does not match the number of signs altered, clock preparation, switching energy or hardware complexity. No human or laboratory effect sizes were used.

## Reproduction

The following use standard Python 3.10 or later from the project root. The full replay needs no downloads. Short trials enumerate histories. Longer comparisons evolve probability distributions without sampling. Module names after verify restrict the expensive calculations, for example wire or reverse.

~~~sh
module=foundations.agency.aspect.sequence.port
python3 -m unittest "$module.test_wire" "$module.test_calendar" "$module.test_limit" "$module.test_reverse" "$module.test_challenge"
python3 -m "$module.verify"
~~~

| Question | Frozen comparison | Implementation | Results |
|---|---|---|---|
| Ordinary port | [Design](wire-plan.md) | [Tree and exact recursions](wire.py) | [2,856 allocations](wire.json) |
| Matched opportunities | [Design](calendar-plan.md) | [Integer propagation](calendar.py) | [421,392 small calendars and longer runs](calendar.json) |
| Arbitrary policies | [Design](limit-plan.md) | [Common mass and first passage](limit.py) | [Ceilings and guarantees](limit.json) |
| Direction | [Design and failed equality](reverse-plan.md) | [Forward](reverse.py), [backward](backward.py) | [48 phase comparisons](reverse.json) |
| Private instruction | [Design](challenge-plan.md) | [Display, delay and resets](challenge.py) | [Challenge checks](challenge.json) |

**Numerical scope.** Counts and short path laws use integer or rational arithmetic. The longer calendar calculation uses integer masses on grids of step $2^{-80}$ and $2^{-144}$ and charges each rounded split one grid unit in total variation. Initial missing mass and terminal rounding are charged too. Reversal uses 80 and 128 bits, plus an independent backward expectation at 96 bits. A backward probability rounding changes a bounded expectation by at most one unit, and flooring the update costs at most one more. Matched kernels have mass at most one. For the upper accuracy bound, discarding common mass always weakens the bound. The challenge calculation uses 112 bits. Stored lower and upper endpoints for reader accuracy are in units of $10^{-15}$. Adaptive reversal ceilings use $10^{-12}$, regular and independent certificates $10^{-9}$. Rounded decimals and entropies are summaries.

The first reversal tests incorrectly expected each phase to attain exactly $D$ excess writes. In the longer design two padding messages extend the last burst to an excess of $D+2$. We retained that schedule, amended the check to require the four actual maxima and repeated all phases. The [portable verifier](verify.py) checks the released results and [figure](figure.py). The earlier [internal counter control](../exchange.md) is represented by its [source](../mirror.py) and [results](../mirror.json).
