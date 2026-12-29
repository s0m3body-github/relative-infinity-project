# Can an observer afford to calibrate itself?

A receiver must send one correct pulse through an actuator that may reverse it. It can pay for a measurement, but the measurement uses a drifting reference. **Remembering what the instrument last showed and learning how reliable it is can both improve the same final action. They do so under different conditions.**

[Previous experiment](../drift/README.md) · [Calibration and learning](math.md) · [Lifetime proof](lifetime.md) · [Prospective plans and replay](runs.md) · [Assumptions](inventory.json)

## The most useful short memory was a backup

At three energy units and eight maintenance units, allowing one paid input reading before two compulsory ones raises correct delivery by **about 12 per million births**. The first reading on its own conveys exactly zero information about which of two instrument models is installed.

| Intervention on the early reading | Correct deliveries per birth |
|---|---:|
| Wait, erase the reading or replace it with an independent sign | $562143/16777216$ |
| Retain it for all later decisions | $112468731/3355443200$ |
| Retain it only if both compulsory readings fail | $112468731/3355443200$ |
| Reverse it without warning the receiver | $112388469/3355443200$ |

Only four of 64 initial reserve pairs benefit from buying this one early reading. In all four the backup alone captures the full gain. From these starts, any history that can reach the last choice has already recovered the first payment. [Why the energy paths coincide](lifetime.md#one-earlier-sign)

## When can the receiver learn the price of a measurement?

One instrument has a fast drifting reference and clean contacts. The other drifts more slowly and has noisier contacts. Every possible pair of adjacent readings follows the same law under both. At reserves $(2,6)$ after two agreeing input readings, paying to inspect the output **lowers** correct delivery by $1/320$ under the first law and **raises** it by $1/320$ under the second.

A receiver that saves only disjoint adjacent agreement bits can collect them forever without identifying the law. Comparing signs **two ticks apart** distinguishes the laws statistically. Even the middle sign matters when two three-reading records are combined. [Exact calculations](math.md#what-survives-a-change-of-memory)

A controller without a catalogue of instruments can practice by predicting its next input sign. Its worst-case loss against a calibrated controller decreases as $1/\sqrt n$ in the number of three-slot practice opportunities under the [specified access limits](math.md#learning-without-a-catalogue). The price rule, common input and output noise law and practice opportunities are supplied. An extra output fault can defeat the inference completely.

## A long wait can reverse the purchase decision

Keep only a pilot comparison, so the observer cannot fall back on the earlier absolute sign. With three pilot slots, separate power helps at 56 starts. Paying for a fixed pilot schedule beats waiting at none. An attempted proof that this remains true forever **failed**. It suggested the following policy.

From full reserves, read the input, skip one tick and read again only if the first head returned and the energy balance is even. When both readings arrive, retain whether they agree. Then let both the observer and the waiting control face the same number of additional idle supply rounds before their common task.

| Extra idle rounds | Change in correct delivery per birth against waiting |
|---:|---:|
| 39 | $-3.253\times 10^{-17}$ |
| 40 | $+2.200\times 10^{-17}$ |
| 41 | $+3.219\times 10^{-17}$ |
| 96 | $+5.889\times 10^{-29}$ |

At 41 idle rounds only about $4.98\times10^{-10}$ of births even reach deployment. The result is a mathematical counterexample to a proposed exclusion. Waiting longer reduces absolute success in this example. The comparison holds the deadline fixed between policies.

The [indefinite bound](lifetime.md#an-indefinite-certificate) proves an advantage for every finite wait of at least 40 ticks in this example. The gate works because of the particular supply law. Restricting payment to even energy keeps the same survival histories during practice while allowing a refill to erase the deficit. Removing that restriction eliminates all wins across the tested starts and spacings, including arbitrarily long waits.

**A small change to the supply rule matters.** Move a little probability from zero and two units of extra drain into one unit, keeping the mean unchanged during the idle tail. At 4.25 one-unit drains per million slots, the first win is at 51 extra ticks. At 4.5 per million the same policy loses for every finite wait. These are [discrete challenges](lifetime.md#changing-the-drain-while-keeping-its-mean). No universal threshold or optimality over arbitrary controllers is claimed.

## Limits and next test

This is a finite classical experiment. The goal, clock, measurement interfaces, controller and reserve dynamics are installed. The memory register has no modeled maintenance cost. A private tape fixed at birth reproduces every observation. The study distinguishes uses of experience and cannot decide whether randomness is fundamental or whether an observer experiences its actions.

**Next test.** Can a receiver learn when to protect a fading record without being told which tasks, faults and payments will recur? Give it the same observed signs and reserve histories under two possible output faults, withhold a direct model label and charge the first action that can reveal the difference. Compare its first unaided choice to an earlier-sign backup, matched replay and a supplied controller. Count everyone from birth.
