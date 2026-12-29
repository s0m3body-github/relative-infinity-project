# Can time replace access to a quantum reference?

[Agency](../../README.md) · [Earlier audit](../imprint/README.md) · [Proof](bound.md) · [Devices](blocks.md) · [Errors](risk.md) · [Evidence](runs.md) · [Dependencies](inventory.json)

**At a fixed fractional precision below half, even a travelling meter with unlimited memory loses almost all chance of restoring the complete coherent computation.** For sufficiently coarse counts, a sequence of two-level meters can make that chance approach one. The difference is determined by the required accuracy.

## What must the observer do?

Each of n signals comes with a matching quantum reference that the meter cannot reach. It can interact before and after each operation, retain a physical memory and pass it to the next site. Each operation can be used once in a fixed order.

1. Give any arrangement of identity and flip operations. The meter must report the number of flips within b and preserve every intended signal and reference pair exactly.
2. Keep the same installed meter and replace each operation with an equal coherent rotation. Undo the intended rotations alone. Measure the probability J that **the entire collection** of original pairs passes the return test.

These are separate trials. The observer never gets a label saying which operation occurred. No classical trajectory of realized flips is assumed in the coherent trial. The [previous study](../imprint/sequence-results.md) solved a special case requiring a distinction only between two extreme words. This study asks what happens as the required precision increases.

## At 1,024 operations

| Allowed error in the count | Achieved J with travelling blocks | Best possible J, upper bound for any fixed order |
|---:|---:|---:|
| 511 | 99.52% | $2^{-0.002815\ldots}$ |
| 508 | 92.63% | $2^{-0.04504\ldots}$ |
| 128 | $5.44\times10^{-211}$ | $2^{-466.794\ldots}$ |

For the last row a simultaneous [Hamming ball meter](blocks.md) improves the achieved probability to $8.80\times10^{-143}$. It already attains the best possible exponential rate. With access to **all** the matching references the [earlier paired meter](../imprint/bounds.md) instead reaches 96.62% at the same tolerance of 128. The new ceiling strengthens the earlier no-access bound and applies even when the probe can use its memory between sites.

Let $J_*$ be the optimum over the permitted meters. The [two-sided estimate](blocks.md) gives
$$
-\ln J_*=\Theta\left(\frac{(n-2b)^2}{n}\right).
$$
Near-perfect recovery is possible precisely when $(n-2b)/\sqrt n$ tends to zero. At fixed fractional tolerance p below half the leading loss in bits per site is $1-h_2(p)$, with $h_2$ binary entropy. This is a probability cost in this model. It does not measure consciousness, entropy production or memory size.

## The easiest way to pass a bad audit

Always answer 512. The meter needs no contact and preserves every signal. With equally likely words it misses the tolerance of 128 with probability only **$6.82\times10^{-16}$**. It fails on every all-flip or no-flip trial. Average agreement can therefore rate a completely uninformed observer almost perfectly.

Even a 1% failure budget **on each word** changes the problem. A meter can skip the audit and blindly guess among four reports on one trial in 75, using an exact counting device otherwise. Its joint return is at least 1/75. For a fixed per-word budget, the [limiting threshold](risk.md#when-can-j-approach-one) for recovery approaching one at this fractional precision is 75%. We have bounds rather than the finite optimum below that threshold.

## What this tells us about a proposed measure of consciousness

[Hajduch's interpretation](../../aspect/individual.md) singles out alternatives that actually participate in computation. Three questions are separable here. Did the signal remain usable? Did a record of the event persist? Could it change a later action? No one of these scores answers all three. In a noisy example, joint return stayed above 97% while the meter failed on more than 99% of all-flip trials.

A useful next test would isolate the original signals, retain the meter, then supply a fresh challenge whose answer depends on the earlier history. Compare a working meter with a blind device matched on common cases. Charge the later action, transport and reset. The present result constrains ideal circuits. No link to intrinsic randomness, intelligence or subjective experience has been established.
