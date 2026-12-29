# Can an observer keep a record without spoiling a later computation?

[Agency](../../README.md) · [Uncertainty in a loop](../README.md) · [Evidence and reproduction](runs.md) · [Assumptions](inventory.json)

An observer wants to check how many operations reversed a signal. A second experiment asks whether installing that observer prevents the signals being used coherently later. The same count accuracy can be compatible with almost perfect return or force almost complete loss. **Which physical partners the observer can reach matters.**

This is a mathematical result about quantum circuits and a specified future use. The [earlier classical controller](../keeper/README.md) motivates the audit. It supplies no evidence that a brain or processor realizes this coherent experiment.

## One task with different access to the reference halves

Prepare 1,024 entangled pairs. Use one member of each pair in a gate. Allow a single parallel use. For any assignment of identity or flip, leave the intended pair outputs intact and give a separate observer a count accurate to within 128, without exception. Now use that identical observer on independent coherent rotations. Undo each intended rotation and ask whether **every pair together** passes the original Bell test.

| Matching reference halves available to the meter | Achieved joint return | Proven upper bound, rounded up |
|---:|---:|---:|
| 0 | $6.44\times10^{-232}$ | $2.89\times10^{-60}$ |
| 768 | 2.04% | 73.58% |
| 800 | 48.53% | 93.01% |
| 832 | 73.09% | 99.30% |
| 896 | 89.78% | 100% |
| 1,024 | **96.62%** | 100% |

These are constructions and bounds. The table uses the [same simple design](imprintpartial.json) throughout. At zero access a different [collective meter](restricted.md) does better, reaching $8.80\times10^{-143}$ and still falling far short of the ceiling. At full access, a phase change invisible on every counting trial cuts joint return from 96.62% to about $2.54\times10^{-9}$.

**The asymptotic threshold is sharp.** For n a multiple of eight, tolerance $n/8$ and r accessible partners, joint return can approach one exactly when
$$
(r-3n/4)/\sqrt n\longrightarrow+\infty .
$$
Exactly three quarters is insufficient. A fixed fraction above it suffices. A fixed number of extra square roots of n leaves a nonvanishing gap in the limit. The [proof](bounds.md) uses the isolated partners to constrain what can be recorded, then constructs a finite pointer with a smooth amplitude profile. The target is a product of coherent operations. An equal superposition of the two extremes still gives only 50% return.

## What does the signal tell us about the observer?

The original compensated controller can be audited by [two contacts on a moving sign](contact.md). The measured path agreement ranges from 40% to 100% with completed task performance fixed. Extending the wire to a coherent process makes recording consequential.

With every partner isolated, an [uninformed device](restricted.md#an-observer-or-an-uninformed-disturbance) can duplicate the full returned channel of any transparent parallel history meter for the specified rotations. It chooses correlated sign changes before any operations take place. An examiner limited to the signal and its references cannot tell whether somebody acquired a record.

Here is a separating intervention. Choose all I or all X with equal probability independently of the meter. Remove the signals and references after the trial. A later actuator has access only to the meter's report. Ask it to move left below half the possible count and right above half. With $2b<n$ the exact meter can always select the right direction. Any action based only on the preselected signs succeeds half the time. This tests a specific retained capability. Both devices can still give identical answers on the original task.

For Hajduch's proposed link between experience and unfiltered alternatives, this is a constraint on an instrument. A disturbance reading alone cannot tell us whether an uncertain event was recorded, retained or used. Nor does an observed record identify the objective origin of the uncertainty. The study assigns no consciousness score and assumes no intelligence benefit.

## The order of contacts is a resource

On a [separate, coarser test](sequence-results.md) only the all-flip and no-flip words require different answers. With isolated partners the single parallel round still has a 50% ceiling. A travelling two-level meter reaches **99.88% at 1,023 sites** in the ideal calculation. Retaining 99% of its off-diagonal coherence per site reduces that return to **7.70%** and the all-flip report fails about 45.56% of the time. This mechanism consumes transit time and precise control.

The next discriminating question is whether ordered local contacts can keep the tighter one-eighth guarantee without the partners. Both the worst count error and the coherent return must be tested. A device that quietly stops reporting difficult events can look exceptionally gentle.
