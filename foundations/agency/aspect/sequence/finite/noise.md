# Can an uncommanded reversal reveal a writable device?

[Experiment](README.md) · [Wire protocol](noise-plan.md) · [Adverse control](blind-plan.md) · [Calculations](replay.md)

**A test that works at 95% power under independent errors can fall to its false alarm rate even when every individual error probability and every pair probability is right.** Here is an explicit device and a way to challenge the assumption.

## One experiment, two settings

Read an odd block of $m$ reports, allow $L$ more round trips, then read a second block of $m$. Count a reversal if the two majorities differ. In the middle only, an ordinary return flips the emitted sign independently with probability $e\le1/2$. In the active setting the writer can request either sign or abstain after seeing the emission and previous public events. With independent probability $r$ the requested sign replaces the noisy return. No other influence reaches the device. Error and delivery flags stay private to the channel. The event scored uses the same two public blocks and clock in both settings.

Let $p$ and $q$ denote uncommanded and commanded reversal probabilities. Rates, initial preparation and duration are the same in both runs. The writer may use feedback here. In the [three-symbol capacity question](symbol.md) the sender precommitted.

## A bound independent of the internal design

Put $s=e+(1-e)r$. Imagine $L$ independent hidden bits with rate $e$ in the ordinary run and $s$ in the active one. Simulate both experiments by the same procedure. In both, run the proposed writer locally, including in the ordinary run where its instructions should have no effect.

* For a request opposite the emission, flip it on a hidden one.
* For a matching request, flip only on a hidden zero, then with probability $e/(1-e)$.
* For a bypass, ignore the bit and flip with probability $e$.

In the ordinary run all three choices give error $e$. In the active run the respective probabilities are $s,(1-r)e,e$. Fresh bits make this true conditional on the entire past. This construction reproduces the device and public history step by step, with no restriction on the size of its memory. It would fail if receipt flags or the experimental setting reached the device by another path.

For each hidden word the reversal event has the same conditional probability in both experiments. Write $a_k,b_k$ for the binomial masses at $k$ under $e,s$. At a given count all words have equal weights within each law. Hence

$$
q\le \max_{0\le f_k\le1} \left\{\sum_k b_k f_k\ \middle|\ \sum_k a_k f_k\le p\right\}.
$$

Buy the largest likelihood ratios first, in descending order of $k$, fractionally at the boundary. This is the [Neyman–Pearson rule](https://stat210a.berkeley.edu/fall-2024/reader/hypothesis-testing.html). Reversing the calculation gives the minimum ordinary event probability compatible with an active target. [Exact calculations](noise.json)

For $e>0$ the simpler bound $q\le(s/e)^L p$ also follows. At fixed $L$ a device matching the original fixed disposition under these **noisy** ordinary returns must therefore lose the ability to reverse long majorities as $m$ grows. Under that disposition $p=2u_m(1-u_m)$, where $u_m$ is the majority error at agreement rate $7/8$. Noiseless calibration alone gives no such assurance. At $e=0$ the upper bound becomes $1-(1-r)^L(1-p)$.

[How much independence do we need?](../ordering/degree.md) The next study preserves even the complete fault histogram and every conditional pair. It also gives a [blind intervention](../ordering/probe.md) that avoids calibrating spontaneous faults.

## A test with finite observations

For $e=1\%$, $r=1/4$, $L=32$, a device capable of at least **99%** commanded reversals must reverse at least **0.28190%** of the time on its own. This is a necessary condition on a claimed capability. It does not show that a reversing device is controllable.

Use independent preparations and run only the uncommanded experiment. Flag the fixed model after any reversal. At 1,062 preparations of 25 + 32 + 25 slots, the chance of a flag is at least **95.011%** under the specified capability and **0.459%** under the fixed model. Each probability comes from $1-(1-p)^{1062}$. With one fewer trial the guarantee falls below 95%. At the same trial count the shorter 23-report blocks exceed 1% false alarms. These are minima in the stated order for this rule. The 87,084 slots are a design calculation, with no claim about physical implementation or human effect sizes.

A nearly extremal device remembers the emitted sign, counts discrepancies, then reverses its original permanent type once if the count exceeds three, or with probability 0.6833803 at exactly three. Request the opposite of **each current emission**. Accounting for both majority errors, this gives 99% active reversal and 0.28244% ordinary reversal. It needs a timer, comparison memory, a count, the old type and the fractional gate.

## An error source that defeats the test

Now use the **same simpler device** on both wires. It reverses the type once after the middle block if at least three discrepancies occurred. The sender still requests the sign opposite each emission. Replace the independent wire errors by a uniform random subset of the 32 slots. Draw its size first.

| Faulty slots | Probability |
|---:|---:|
| 0 | 456/625 |
| 1 | 138/625 |
| 2 | 31/625 |

For any slot the failure probability is $E[N]/32=1/100$. For any two distinct slots it is $P(N=2)/\binom{32}{2}=1/10000$ that both fail. This determines their full independent pair law. Yet three faults are impossible. Ordinary bursts cannot change the type, and **every uncommanded emitted word** has exactly the original fixed law. This statement excludes any additional inspection of the channel faults themselves.

With $i$ preselected errors the active discrepancy count is $i+\operatorname{Binomial}(32-i,1/4)$. If $x$ is the probability of at least three, the observed reversal rate including the two 25-report blocks is $p_0+(1-2p_0)x$ with $p_0=2u_{25}(1-u_{25})$.

| Wire | Uncommanded reversal | Commanded reversal |
|---|---:|---:|
| Independent | 0.399774% | 99.4770% |
| Pairwise independent, at most two | 0.000433% | 99.4758% |

Under the second wire the same 1,062-trial test flags this highly writable device only **0.459%** of the time. This counterexample uses higher-order dependence in an ordinary classical source. It implies no departure from quantum theory.

**A practical control.** Count entire disagreement patterns with a protected tap ahead of the display. A single verified triple rules out this particular sparse source. Matching triples alone cannot establish independence. Another option is to supply independently controlled test errors at the same port and check that the electronics reveal no trigger flag. The guaranteed power requires the joint law of the errors and independent preparations.
