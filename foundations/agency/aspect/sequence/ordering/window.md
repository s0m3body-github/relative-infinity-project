# Can a controller learn which interventions work?

[Overview](README.md) · [Matched devices](window-plan.md) · [Learning protocol](learn-plan.md) · [Replay](replay.md)

## Two devices that answer every blind count the same way

Each preparation has a fair hidden binary type. It reports this type with probability $7/8$ independently at each step. The first 25 and last 25 reports go to a majority reader. In the middle 32 slots the device compares each emission to its return. A requested sign replaces the ordinary echo with independent probability $r=1/4$. Here the ordinary echo has no errors. A writer can oppose the current report. It sees neither the delivery flag nor the set of permitted positions.

The comparator stores two flags, one for any discrepancy and one for any discrepancy outside the permitted set. After slot 32 it reverses the type once if the first is set and the second is clear. Up to that moment it gives no feedback about either flag. If the probability of a true reversal is $x$, two noisy majorities give a public reversal probability

$$
g(x)=p_0+(1-2p_0)x,\qquad
p_0=2u(1-u),\qquad u=P(\mathrm{Bin}(25,1/8)\ge13).
$$

Compare **fixed** positions 1 through 17 with **hidden** positions drawn uniformly from the 17-subsets on each new preparation. A blind writer requests independent fair signs at $J$ uniformly sampled positions without replacement. Conditional on $i$ positions in the permitted set, each request creates a discrepancy with probability $1/8$, independently even given all early and middle emissions. The trigger probability is

$$
c_J(i)=(7/8)^{J-i}-(7/8)^J,\qquad
P(i)=\binom{17}{i}\binom{15}{J-i}/\binom{32}{J}.
$$

The overlap law is the same in both devices. So is **every emitted word** given $J$, including the middle reports. Keep request positions and signs private for this comparison. With fresh preparations even choosing the next count in response to past public reports cannot separate the devices.

| Writer | Best public reversal | Reason |
|---|---:|---|
| Knows the fixed positions | 99.24788% | Oppose on all 17 and nowhere else |
| Hidden set, no receipts | 29.54615% | Oppose five times |
| Hidden set, receipts | 53.11964% | Stop on first discrepancy |

With fixed positions the true optimum is $1-(3/4)^{17}$. For hidden positions without receipts the attempted oppositions can depend on emissions but are independent of deliveries and eligibility. Condition on their count and average $c_J$ with $7/8$ replaced by $3/4$. Randomizing counts cannot improve on the maximum. With receipts the first discrepancy must land in the permitted set, with probability $17/32$ conditional on occurring. Its chance of occurring is at most $1-(3/4)^{32}$. Stopping there attains the product. [All window sizes and counts](window.json)

### Keep one bit from the scheduler

Now give the reader the two majorities, $J$ and one bit indicating whether $c_J(i)$ exceeds its average, computing $i$ against the **candidate fixed** set. For the hidden device the trigger probability given any schedule stays at the average. For the fixed device it is $c_J(i)$. Hence the bit gives the direction of the likelihood comparison for a public reversal. Agreement reverses the comparison. Symmetry of the initial type makes the actual first majority irrelevant.

With equal prior probabilities, the best accuracy is

$$
\frac12+\frac{1-2p_0}{4}\mathbb E\big|c_J(i)-\mathbb E c_J(i)\big|.
$$

This equals the accuracy with the entire list of requested positions at a single trial. It peaks at **52.11164%** for six requests, tagging at least four among the first 17. We also checked all 327,676 binary partitions of the overlap categories across counts. This bit discards likelihood magnitude, which can matter over several trials. It has no general sufficiency claim for other tasks or for readers of the actual requested signs.

## One life, no list of useful positions

Draw the 17 positions once. Keep the same body, with its current type carried across all epochs. The comparator resets its two flags at the boundary. A separate controller tests each position alone for $d$ epochs of 82 reports each. Request the opposite of the current emission at this position. Mark it after at least $h$ observed reversals. In one final epoch oppose on every marked position. The controller never reads the true type, window, discrepancies or gates.

For a given eligibility, public reversals have a constant conditional probability given the entire past. This follows because the new majority errors are independent of the current type. The probability of a mark on a valid position is $s$, and on a forbidden position $f$, where

$$
s=P(\mathrm{Bin}(d,g(1/4))\ge h),\qquad f=P(\mathrm{Bin}(d,p_0)\ge h).
$$

Independence across positions conditional on the window gives the final public probability

$$
g\left((1-f/4)^{15}\,[1-(1-s/4)^{17}]\right).
$$

For a uniform replacement at test let $j$ be the overlap of two 17-subsets. Put $a=1-s/4$, $b=1-f/4$. Before applying $g$, average $a^{17-j}b^{j-2}$ over $j$, then subtract $a^{17}b^{15}$. Permuting the flags against the old window gives the same distribution by symmetry. This control preserves the number of final requests **on each history**. If the window instead renews every epoch, both mark rates use $g(17/128)$ in the binomial tail. [All 42 comparisons](learn.json)

![Stable, permuted, repeatedly renewed and erased control, followed by a magnified view of the late decline](ordering.svg)

At $d=32,h=2$, the observer spends 1,024 training requests, causes 136 actual type changes in expectation, and uses 84,050 report slots including the final test. It issues 16.98 final requests on average. Training with the actuator disconnected and reconnecting only at test gives **0.000437%**. The preserved number of attempts after shuffling rules out extra activity alone as the explanation of the advantage.

**Indefinite training fails for either fixed threshold.** Since $p_0>0$, eventually every flag sets with probability one. The final response converges to $g((3/4)^{15}[1-(3/4)^{17}])$, about **1.33%**. There is a simple mathematical escape. For any fixed $\theta$ strictly between $p_0$ and $g(1/4)$, require $\lceil d\theta\rceil$ reversals. The law of large numbers sends $s$ to one and $f$ to zero. This uses a growing count or equivalent work storage. A fixed finite calibration period also avoids accumulating false marks indefinitely, at the cost of ignoring subsequent changes.

The implemented controller uses 32 learned flags, a position clock, an epoch count, a confirmation counter, two majority readings and an actuator. The task, thresholds, training order, independent trials of the gate and timing are supplied. Storage, power and transport have no laboratory calibration. The learning is about **where** to act within a persistent relationship. No individuals were selected by outcome. The experiment leaves open how a system would learn the strategy, choose the goal or detect later rewiring.
