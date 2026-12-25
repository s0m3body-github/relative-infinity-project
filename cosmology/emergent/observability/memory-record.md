# Two changes read from one fresh detector

**Relative Infinity™ · Prospective numerical result · 25 December 2026 UTC**

**One velocity reading recovered the two sign changes on all 64 tested histories.** The observer received no previous detector record. It had a fixed table from earlier model runs. Only the local angle and angular momentum fields passed from shot to shot in the experiment. A common half-turn ambiguity still hid every individual sign.

Martin Hajduch proposed tracking the physical reference and its reuse. OpenAI Codex designed this last transfer test after the [archived untreated comparison](sequence-record.md#what-remains-when-earlier-records-are-discarded). We inspected all 66 late coordinates before choosing this one on nominal records. We [registered the choice and the new waits](https://github.com/s0m3body-github/relative-infinity-project/blob/fa84ff58aa1e47c91fbe8512c43745d7c4548a69/cosmology/emergent/observability/memory-forecast.md) at 11:33:03 UTC before simulating the timing changes. [Local protocol](memory-forecast.md) · [Receipt](public_memory_push.json)

## The physical memory

Start with the angle $\phi(x)$ and momentum $\ell(x)$ left after one positive calibration wave. The relation between the old and new sources adds either $+\pi/2$ or $-\pi/2$ to the retained angle. Wait 66.375 model units. Run three six-unit shots with independent signs. Between shots coast for either 72.125 or 72.375 units, chosen separately on both gaps. The original training histories used 72.25. With inverse inertia one, every free gap updates the fields by

$$
\phi(x)\leftarrow\phi(x)+\Delta t\,\ell(x),\qquad \ell(x)\leftarrow\ell(x).
$$

During a shot the field and the rotor exchange torque and energy through the [local interaction](rotor-forecast.md). Remove and replace the matter, signal field and oscillator states on every use. The rotor fields carry over. There is no aligning spring, pilot drive or active controller. Fresh actuator energy, installation, timing and the original calibration are supplied. The receiver is given only $v=q_t(1,6)$ from the third shot. It knows neither gap, the source offset nor any source sign.

If $S_i=\pm1$ denotes a sign, the target is $(S_1S_2,S_2S_3)$. A plus denotes agreement. A decoder which knows the final sign separately can reconstruct the second and then the first sign. Without that additional label, the two strings related by global inversion remain equally likely. The [symmetry proof](physical-references.md#2-a-persistent-orientation) includes backreaction.

## How to read the scalar

The frozen rule selects the product class of the nearest nominal velocity among the 16 earlier untreated histories. Sorting those fixed numbers and placing cuts halfway between neighboring classes gives the following equivalent decision rule. The boundaries below are rounded for display. A tie is unresolved.

| Velocity interval, in increasing order | Change from shot 1 to 2 | Change from shot 2 to 3 |
|---|---|---|
| Below −0.06154038859 | Same | Same |
| Between −0.06154038859 and −0.03935125270 | Changed | Changed |
| Between −0.03935125270 and −0.01827091279 | Changed | Same |
| Above −0.01827091279 | Same | Changed |

For example, the most vulnerable history had signs $-,-,+$, the positive old offset, a long gap and then a short one. The final velocity was −0.01782933229. It indicates agreement followed by change. Flipping the frame and every sign gives the same answer for $+,+,-$. The observer can predict either earlier sign **conditional on the last one**, without seeing either earlier detector. An independent future sign remains unpredictable.

## Registered decisions and checks

| Test | Result |
|---|---:|
| Correct product vectors with robust margins | 64/64 |
| Missed or blocked fine histories | 0 |
| Minimum distance advantage after twice the error radius | 0.000881109 |
| Tightest cross-class scalar gap after both radii | 0.000933124 |
| Maximum first-shot difference from archived fine records | $1.25\times10^{-16}$ |
| Maximum paired trace difference over five implementations or grids | $6.26\times10^{-15}$ |
| Maximum third-shot trace discrepancy from the separate 96-cell solver | $1.524\times10^{-10}$ |
| Decisions differing in that solver | 0 |

The closest pair was `a_i_d_nnp` minus `a_d_d_pnn`, with signed difference +0.00093516218. The two gap letters indicate longer (i) or shorter (d). The four original grids use the allowance in the [sequence record](sequence-record.md#reading-the-numbers), including the spread on both channels and all 49 third-shot samples. The separate solver was excluded from that allowance. The scalar was chosen from the prior experiment. No tap or threshold was moved after transfer.

An [additional check](closing_audit.py) recomputed distances, allowances and decision boundaries using rational arithmetic on the stored floating-point values. The smallest remaining distance to a wrong-class boundary after the registered radius was 0.00044055438. Thus any **additional** scalar error strictly smaller than that distance preserves the fixed-table result on these records. Allowing every training centre to move by the largest nominal radius, 0.00000103586 rounded up, still left a positive sufficient distance advantage of 0.000879037 using the stored radius. The rational check covers the stored numbers. It does not certify continuum errors, arbitrary clock jitter or instrument noise.

[All 64 decisions, signed flows and wave samples](memory_results.json) · [Independent arithmetic and reset groups](memory_audit.json) · [Solver and grading](memory.py) · [Assignments](memory_jobs.csv)

## Erasing the memory

As a control, exchange the used rotor immediately before the third shot for a copy in its first-shot installation state, with the same old offset. By uniqueness the resulting velocity is the first-shot velocity for the new sign. This is a counterfactual replay of already calculated first shots. The unknown earlier signs no longer enter. Even conditional on the offset and third sign, every pair of changes is equally likely. Every scalar group in the replay contains equal counts of all four patterns. The best exact product-vector success is $1/4$. The intervention removes both accessible bits.

The required signed replacement flows into the rotor subsystem, integrated over the line, range from −0.00716321 to −0.00572865 in energy, −0.00313743 to −0.00138377 in translation momentum and −0.12887345 to +0.11943628 in angular charge. The discarded rotor can carry energy out. This balance omits the cost of making a copy, storing the removed state and operating the switch. No minimum energetic price follows.

## Scope

The 64 histories enumerate two offsets, two binary waits and eight sign strings. They share prefixes and the same source model. Each oscillator is fresh, while the remaining memory is distributed over a spatial field. One scalar can encode multiple classes because the specified resolution suffices to separate their intervals. Neither a single microscopic memory element nor indefinite storage has been demonstrated. The coarse calculations failed translation checks on all 64 third shots. The fine Fourier calculation passed them. The [numerical review](numerical-review.md) records the failed coarse checks, the independently coded calculation and the separate conservation problem in the earlier pilot study.
