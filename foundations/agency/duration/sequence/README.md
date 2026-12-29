# Which timing differences survive a delay?

**Follow-up.** [Can one bit carry both the duration and the order?](../credit/README.md) uses partial credit for near misses across the whole block and asks how many exceptionally informative reports could explain the result.

Move just the second of four tones. The first, third and last tones stay put. Can a listener still tell which way the second tone moved when asked to tap out the rhythm several seconds later?

**The first two press intervals gave the right answer on 1,167 of 1,656 assigned decisions (70.5%).** Thirteen of 23 listeners cleared the individual threshold against a decoder that knows the entire past and everything about the present rhythm except the move. A second comparison found information about total duration even when the decoder knows the exact order. The harder test of complete order left a one-bit explanation open when scale was given.

This is an **exploratory recovery** from [Herbst et al.'s event records](https://doi.org/10.18112/openneuro.ds006720.v1.0.0). We stopped the [planned 20-person analysis](https://github.com/s0m3body-github/relative-infinity-project/commit/e23eaf0b83610d5bbe44ad4259f1de29d1a9a29f) when trial identities proved insufficient. We [specified the recovery](https://github.com/s0m3body-github/relative-infinity-project/commit/ff732b1d02503a2119bcd864d4c052b2f10e940b) before computing these scores. The test assumes a fresh uniform shuffle of first presentations within each block and no other clue to the withheld answer.

## Three ways to simplify the record

In the [experiment](https://doi.org/10.1016/j.isci.2025.114212), listeners knew they would reproduce the whole sequence. Half a second after the last tone, a 4.2 s retention period began. A visual prompt then invited four presses. For example, intervals of 0.8, 1.2 and 1.6 seconds place the second tone at 0.8 s. Swapping the first two places it at 1.2 s. Both rhythms end at 3.6 s with the same final interval.

| Information allowed to the decoder in addition to the past | What a correct report gets right | Assigned hits | Cut per listener | Listeners reaching cut |
|---|---|---:|---:|---:|
| Everything except the swap | Which of the first two intervals was longer | 1,167 / 1,656 | 50 / 72 | 13 / 23 |
| Exact interval set plus one bit about order | All three ranks | 1,267 / 3,312 | 110 / 144 | 0 / 23 |
| Exact order alone | Nearest of three total durations | 645 / 1,104 | 28 / 48 | 14 / 23 |

Each cut uses a one-sided tail at most $0.05/(23 \times 3)$. For the swap and total we use only the first encounter among matched alternatives. A second attempt can carry the answer from a previous failure. The [marker audit and proof](methods.md) explain the denominators and the dependence on randomization.

**Why is one bit so hard to exclude?** For each total the six orders appear once per block. With six left a bit can select two of them, giving a ceiling of one third. With two left it can answer perfectly. The sharp average ceiling is **65%**. The observed complete-order rate was 38.3%. Failure to cross this ceiling leaves open how well a specific one-bit mechanism could reproduce the other features of the reports.

## Where a follow-up could be decisive

Require both the scale and the order on the same response, with neither given away. A listener who knows the entire past has fewer clues early in a block. In an [exploratory split chosen after seeing the overall scores](diagnostics.md), listeners got **413 of the first 1,656** such trials right across blocks (24.9%). The two-state ceiling for those positions is 14.8%. In the last half the ceiling rises to 51.8% and the observed rate is 23.4%. Allowing each press timestamp to move by up to 20 ms leaves only 243 early hits guaranteed, below the early ceiling. This stress test sets an engineering question about timing accuracy. It does not measure the actual error.

A fresh experiment could draw each of the 18 rhythms independently with replacement. This would keep the two-state joint ceiling at 2/18 throughout. For a test of what survives until a listener learns **which interval** matters, use the separate [late-question design](../after_cue/experiment.md).

An ordinary stored motor plan or a sensory trace can preserve these distinctions. An 18-entry lookup suffices for ideal reports. The observations constrain which distinctions a proposed mechanism may discard. They leave the physical medium, subjective experience and any role for quantum unpredictability unresolved.

[Methods and reproduction](methods.md) · [Main scores](results.json) · [Additional checks](checks.json) · [Physical assumptions](inventory.json) · [Agency studies](../../README.md)
