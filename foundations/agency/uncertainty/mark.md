# A tag sent into the source of a future observation

[Study](README.md) · [Intervention plan](mark-plan.md) · [Routing](region.md) · [Contact](mark.py) · [Evidence](mark.json)

The fixed moving queues reproduced a display after changing only the initial contents. At width five, clearing one initial bit or breaking the phase update changed the central reading two ticks later. An external verifier sees the counterfactual. How could a **single** embedded observer learn that such a path exists?

## A failed intervention and a working one

Install one local attachment at each site $j=4,\dots,n-1$. At tick zero the visible bit is $x_j$. In the proposed storage model the next bit $z_j$ of that same left-moving queue will be displayed at $(j-2,2)$. The instrument can couple to this slot but cannot read its value. This access and the known routing are new assumptions. Use independent uniform payloads.

* Leave the slot alone. The protected display is uniform.
* Invert the slot. Every targeted future bit changes relative to the same preload. Yet this permutes uniformly distributed preparations, so **even the entire visible history has exactly the original distribution**.
* With a fresh zero blank, swap the slot into the blank, then XOR the visible bit into the slot. In local coordinates $(x,z,b)\mapsto(x,b\oplus x,z)$. It is reversible on all inputs. The old bit departs. A separate copy of the visible bit travels left for two steps and meets the actual reading. The detector stores the coincidence. All targeted outputs should equal their visible predecessors.

At the first comparison site $i=2$ the two signals arrive at tick two. A counter travelling right from zero at one site per tick sees each comparison in turn, ending at site $n-3$ at tick $n-3$. Require all $r=n-4$ matches. No seed, question about another history or hidden slot value reaches the receiver. Time is counted from tick zero, with deposition before reading on the same tick.

## Exact power and its limit

Under the alternative, independently XOR each post-initial reading with a fresh fair bit at delivery. This retains the other hardware. More generally one needs jointly fair target outputs conditional on the earlier record and interventions for the match calculation. Then every pattern of matches has probability $2^{-r}$. In the intact preloaded mechanism all $r$ comparisons match. A single disconnected attachment reduces this probability to $1/2$ under the same uniform preparation.

With the independent XORs the **full** protected record is uniform. For the preloaded tagged system it is uniform conditional on all matches. Indeed the $r$ replaced bits are distinct, and the initial row stays free. Thus the total variation distance is $1-2^{-r}$. All matches is an optimal event attaining it. With equal prior weights on these two specific models, the minimum classification error is $2^{-r-1}$. These conditional probabilities are not posterior beliefs about determinism.

The [calculation](mark_study.py) checked all 1,118,720 protected preloads of widths five through eight. At width eight all four tags returned in 1,048,576 of 1,048,576 intact trials, 524,288 trials with one severed contact and 65,536 trials each for the passive and blind flip controls. At widths five and six a second enumeration compared the whole visible distribution with post-initial innovations against a separately prepared tape. At width 23 the deterministic transport check delivered all 19 tags to the moving reader by tick 20. The independent alternative gives probability $2^{-19}$ for that event by calculation. The wide run checks routing on selected inputs.

Two counterexamples delimit the result.

1. Supply the delivery XORs from an independent concealed tape instead. The full law is unchanged. The tag tests whether the named path controls the outcome. It cannot distinguish this other hidden generator from a fresh innovation.
2. Let an ordinary signal from the marking apparatus set the outcome directly. That can reproduce every match. Excluding such feedthrough is required before identifying a *pre-existing* storage route. The intervention itself has created a correlation.

An apparatus also needs a reference copy or comparison carrier for each tag, sockets, a clock, a counter, and $r$ fresh blanks with $r$ expelled bits. The contact is reversible. The queue discards delivered bits and the comparison keeps only a count. No closed energy, reversible reset or replenishment claim follows. If no such pre-event contact can be built, the passive equivalence remains intact.
