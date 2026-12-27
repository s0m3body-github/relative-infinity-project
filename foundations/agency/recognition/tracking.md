# Can an observer stop creating alternatives once it knows enough?

[Study](README.md) · [Plan](tracking-plan.md) · [Controller](tracking.py) · [Complete evidence](tracking.json)

## The apparatus

Keep a single local decision bit, initially zero. Run 12 encounters. The true side can repeat or change according to the [earlier schedules](../regulation/control.md) and their complements. Use constant repeat or flip rules and switch between them every 1, 2, 3, 4 or 6 epochs, with both starts. The observer knows neither side nor schedule. These are balanced design conditions, including some repeated histories. No action table was fitted.

Within an encounter the side stays fixed. On each enabled probe the observer retains the emitted bit until it sees the pair. If both readings agree it learns nothing decisive. Otherwise it writes the side matching its bit. Every unequal pair in that encounter supports the same answer because exactly one side is genuine. On a completely ambiguous encounter, retain the previous decision. No correctness feedback is supplied. This is the ordered comparison at the [verified terminal interface](return.md), with a new return allowed before the next binary launch. The tracking model does not resolve the interior flight again.

| Device in this experiment | Alternative source | Control |
|---|---|---|
| A | Fixed zero | All slots |
| B | High bit of the register updated by $x\gets(5x+1)\bmod16$ | All slots, one of 16 starting states, no resets between encounters |
| C | Balanced qubit measured in the computational basis | All slots |
| D | Two locally measured balanced qubits, independent, combined by XOR | All slots |
| E | Same two local sources as D | Send a stop signal to both sources at the first discrepancy |

These letters follow the new proposal. The [earlier comparison](../regulation/controller.md) used a different last device. The fresh source laws use ideal Born probabilities. The program checks the single and product preparations, then enumerates their effective words. For each XOR word the first site's word can be arbitrary and the second is fixed by the XOR. There are equally many decompositions. Two decompositions are tested per word. A pair with perfectly correlated outcomes produces the same all-zero XOR as A.

Each device has a retained bit, decision bit, stop state, four reserved source bits, a slot counter and matched return and comparison ports. Unused slots are padded. The distributed case requires two measurements, parity communication and time for a return and stop message per active slot. The controller controls whether a prospective measurement is used. Computation enumerates potential inputs in advance. Saving physical preparations requires the corresponding switch on the actual source. The experiments count enabled probes, without assuming that wall time, power or subjective duration falls in proportion.

## What E saves

Let $T$ count enabled comparisons, with a cap $b\ge1$. With independent fair imitations the first $j$ alternatives have probability $2^{-j}$ of being inconclusive. The tail sum gives

$$
\mathbb E T=\sum_{j=0}^{b-1}2^{-j}=2(1-2^{-b}).
$$

For the same raw streams, C, D and E give exactly the same decisions at all tested caps 1 through 8. This follows for any cap from the fixed orientation and reliable return. At eight the mean for E is $255/128$ probes, just under two. D takes eight. With two sources this means an average $255/64$ enabled local measurements for E against 16 for D and eight for C. If all returns coincide the entire budget is consumed. A faulty genuine side, reversed orientation mid-word or a slow stop signal could invalidate the saving.

## Equal expected exposure, unequal consequences

Couple the exposure process to a potential eight-bit word before stopping. One device leaks an entire word on a random half of trials. Another leaks each potential bit independently with probability one half. Otherwise the imitator draws an independent fair substitute. The expected number of disclosed positions in the full potential word is four in either case. Actual disclosures before stopping need not match.

| Imitation | Probability the whole word matches | Fresh decision with memory reset | Mean E probes |
|---|---:|---:|---:|
| Independent | $1/256$ | $511/512$ | $255/128$ |
| Half of complete words revealed | $257/512$ | $767/1024$ | $1279/256$ |
| Half of positions revealed independently | $6561/65536$ | $124511/131072$ | $58975/16384$ |
| Perfect copy | $1$ | $1/2$ | $8$ |

Each independent bit matches with probability $3/4$, giving collision $(3/4)^b$ and mean probes $4[1-(3/4)^b]$. Whole-word disclosure instead gives collision $(1+2^{-b})/2$ and mean $b/2+1-2^{-b}$. **The difference between about 74.9% and 95.0% recognition comes entirely from the grouping of the leaks.** The single disclosure fraction does not describe the access available to the other system.

A delayed copier starting with zero and copying the preceding bit matches the first $j$ probes only if all are zero. With fresh fair probes it has the same collision curve as the blind source. With known all-zero probes it copies perfectly. An adversary that can observe the current bit before committing each imitation also wins every tie opportunity.

## Continuity and changes of side

Let $c_t$ be the collision probability given the source state and history model, and $d_t$ indicate a real change of side since the last encounter. For fresh independent encounters the previous error probability $e$ becomes

$$
e'=c_t[(1-d_t)e+d_t(1-e)].
$$

On a decisive reading the new error is zero. On ambiguity a correct old memory is useful when the side stays put and harmful immediately after a swap. With constant side and a fair initial orientation the error after $j$ encounters is $c^j/2$. Perfect imitation leaves the initial guess in place throughout. The [record](tracking.json) retains every stage by regime, memory reset, and both starts. For B it propagates each starting state separately before averaging. Substituting a marginal collision probability across dependent words could change the result.

Against the fixed-zero imitation at width eight, A and the correlated pair score $1/2$. B scores one. But all 16 possible starts of B have distinct first words. A predictive imitator that knows the program and acquires the previous completed words guesses the first with probability $1/16$, then matches every later word. B's mean tracking score falls to $53/96$. This competitor maximizes current word agreement. It has no access to the hidden orientation.

Replaying a raw tape preserves the decisions when subsequent inputs and source access match. Changing the orientation while retaining the same previous decision changes the recomputed output on every noncollision and on no collision. Simply replaying the old answer therefore disagrees on a fraction $1-c$. The gate regulates whether additional alternatives can enter and whether a previous decision is overwritten. Fresh intrinsic randomness, optimal control and subjective experience are separate claims.
