# When does one observer have the answer?

**Relative Infinity™ · Universal physics simulator · 25 December 2026**

[Derivation and clocks](collection-math.md) · [Isolated predictor](collection-program.md) · [Evidence and reproduction](collection-runs.md) · [Resources](collection-inventory.json) · [Previous calibration result](cost.md)

**An observer can already give the correct identity to another instrument and still be too early to use that identity reliably in its own next experiment.** Our test turns off further calibration at a chosen instant, preserves the observer's actual modes, then lets the specified apparatus finish. Changing only what it must do with the modes changes the first successful interruption time.

Consider the last of 353 calibrated gains. Near the end of one contact, all nine mode pairs are on the correct side of their binary read thresholds. One pair still has a small amount of rotation to go. If we ask for nine target velocities, the output is right. If we supply 2,478 identical writes and ask for a single prediction through the programmed contacts, the target can stay still when it should move. The second apparatus uses the continuous populations directly. It has no stage that first restores them to ideal binary levels.

This is a property of the prepared hardware and the allowed future operations. A different readout, regeneration of reliable levels or another source of calibration could change it.

## Four events in a physical history

Let a moving body carry either a single mode pair or nine pairs. Probes from separated stations can overtake it. A probe that never catches the body makes no change. A successful passage turns one pair. A subsequent exchange lets an initially empty carrier drive a target. Every link in the unmodified track is present at initialization. Nothing reads a station label to switch a contact.

All times below use the prepared laboratory frame and free unit-speed markers. The first two columns of times are infima over common times that work for **every** permitted preparation. Availability uses a fixed local velocity threshold with bounded error. Possession uses an ideal cut and eventual separated target states. Equalities at critical barriers give no finite exit. Decision and action are completion events on the uninterrupted tracks.

| Task and layout | Local bits available | Observer sufficient | Last contact ends by | Output transfer complete | Targets separated by |
|---|---:|---:|---:|---:|---:|
| Stop 3,072, eight adjoining stations | 17.20344 | 283.67435 | 285.67435 | 309 | 330 |
| Same eight, original slots | 17.20344 | 10,203.67435 | 10,205.67435 | 10,229 | 10,250 |
| Nine-bit identity, 352 stations | 17.95138 | 11,292.15135 | 11,294.15135 | 11,317 | 11,338 |

Times are rounded. [Integer enclosures](observer-readiness.json) give the endpoints. All probes physically separate by 18.663 for the eight stations or 19.411 for the full bank. The station readings are a diagnostic. In the actual history the moving probes deliver their own records. Quiet intervals allow natural isolation after the last possible contact. Early interruptions inside contacts are interventions on the equations. We have no physical shutter for those cuts.

For the **subsequent prediction** task, replace the nine output carriers and targets by [a prepared physical program](collection-program.md). Keep the same collector, calibration, velocity and nine received pairs. Require correct target motion for any stopping count from zero to 3,072, with no later access to the stations. We obtain

$$
11293.89465 < T_{\rm possess}^{\rm program} < 11293.89469.
$$

This apparatus needs about 1.7433 additional units after the nine-bit readout first suffices. There is still about a quarter unit before natural separation. The time of the eventual question is up to the supplier of the writes. Relative to the centre of its stop encounter the target has its answer by 80 and completes its response by 101 in the guaranteed regime. We check the velocity again at 115 and 130.

## Which stations matter?

The gain is one of the reduced fractions $w=18p/q$ in $[0.99,1.01]$ with $q\le1024$. Each station gets a physical sample within one quarter of the minimum catalogue gap. The query asks whether the original [register](writer-math.md) would launch its target after a specified number of writes. A bit at index $j$ indicates that the true gain has rank at least $j$, counting ranks from zero.

| Requested writes | Answer at rank 0 | Indispensable fixed thresholds |
|---:|---:|---|
| 18 | 1 | None |
| 35 | 0 | None |
| 36 | 0 | 19 |
| 54 | 0 | 72 |
| 72 | 0 | 99 |
| 91 | 1 | 125 |
| 108 | 0 | 127, 293 |
| 3,072 | 0 | 3, 8, 108, 113, 202, 211, 312, 318 |

All proposed lists agreed. Each listed threshold flips the answer once. Across all 3,073 questions the mean was 3.26294, the maximum eight first occurred at 2,781, and 419 questions needed no gain information. Reserving the question until after acquisition requires the union of **all 352** thresholds on this fixed interface. The full answer fits in nine binary readings of a single body. That is the initial identity. The [18-bit minimum](cost-math.md) for a digital predictor that must keep updating its state through future writes concerns another task.

There are two different savings here. Specifying the question removes 344 comparisons. Keeping the remaining stations in their old places saves comparatively little travel. Moving them together reduces the last required meeting time from about 10,204 to 284. Locality makes the layout part of the cost.

## What survived the challenges?

* With eight turns in the same direction, a common five-degree excess gave population 0.413176 and the right answer. Six degrees gave 0.552264 and the wrong answer. Alternating the signs cancelled the common scale error. Six degrees added in the same laboratory direction to each signed turn still caused a failure.
* The nine moving pairs distinguished all 353 identities. The isolated program gave the right target in all 1,084,769 nominal rank and stop combinations, including 62,935 launches. These are exhaustive reduced evaluations of a single model. Direct trajectory checks cover selected histories. The smallest population margin was only about $6.44\times10^{-9}$.
* A separate relativistic point model preserved delivery, ordering along the receiver and the tested output across five frames. The original force has finite range and acts instantaneously. Relativistic production of the signals and a local relativistic realization of the predictor remain open.
* The [microwave discrepancies](../reflector/microwave.md) and both measured comparison registers remain in the evidence. There is no new empirical agreement, independent replication or simplification credit here.

**The next physical test** is to restore the nine binary levels using the arriving outputs themselves, then make the same stop prediction. Count the extra bodies and time, and challenge the tightest cases at ranks 127 and 352. This tests whether the cost of reliable regeneration offsets the earlier availability of a binary record.
