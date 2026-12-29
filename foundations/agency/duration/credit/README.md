# Can one bit carry both the duration and the order?

**In three published samples, a single bit fell short when it had to carry both features of a rhythm.** Giving the decoder the exact total first left a one-bit explanation for order open in two samples. The distinction matters for a physical clock. A device that can read elapsed time elsewhere has access to a second record.

This is a retrospective analysis of [Herbst et al.'s delayed reproduction task](https://pmc.ncbi.nlm.nih.gov/articles/PMC12757647/) and [two earlier behavioral experiments](https://doi.org/10.1037/xlm0001449). The conclusion depends on a fresh uniform shuffle of first presentations, the trial indices and the information granted to the decoder. We knew the earlier exact scores when we [fixed the partial-credit test](https://github.com/s0m3body-github/relative-infinity-project/commit/35676c00b57cd03fe0a06ddb6db340fe636fa1e4).

## What a near miss reveals

Four tones divide a rhythm into three intervals. After a delay the listener taps four times. Suppose the intervals were 0.8, 1.2 and 1.6 seconds. A report of 1.01, 0.99 and 1.60 seconds reverses the first pair, yet gets the total exactly right. An exact match test discards the whole answer.

Instead, each report distributes one unit of credit among the rhythms still possible. The closer the match, the larger the share. At each step we give the decoder every previous stimulus and response, and let it choose new answers. The only restriction is how much information about the **current** rhythm reaches the presses.

With one bit it can choose between two answers. Each answer has one unit to distribute, so even the best encoder can collect at most two units across all remaining rhythms. If each is equally likely and there are 18 left, average credit is at most 2/18. With only two left the limit rises to one. The [calculation](methods.md) uses each trial's own remaining set and averages 27 fixed scoring rules.

## What the recordings require

These are **conditional lower bounds on the number of listeners whose reports need an exception to the one-bit restriction**. For example, in the first row the test still crosses the reference threshold after setting aside the ten strongest records. It falls below after setting aside eleven. The procedure does not identify which individuals are exceptions.

| Sample | People counted | Joint one-bit test | Allow 20 ms per press | Give the total away, test one bit for order |
|---|---:|---:|---:|---:|
| Recording markers | 23 | **11** | 6 | 0 |
| Behavioral experiment 1 | 22 | **20** | 17 | 3 |
| Behavioral experiment 2 | 14 | **9** | 7 | 0 |

Only the joint test in the first results column sets the planned decision. Other columns are sensitivity checks. Zero means the restriction survived. A successful implementation would still have to generate the reports. The earlier [exact-order result](../sequence/README.md) and its loss of the early joint advantage under the timestamp stress stand. Partial credit uses a different observation from the same press times.

* **Missing attempts.** The marker analysis keeps 3,312 assignments, including failures. In the behavioral tables we stop each block at the first missing trial number, charging a possible failure. Charging every remaining position as a failure instead leaves bounds of 18 and 5 for experiments 1 and 2.
* **A few extraordinary answers.** In a [later challenge](challenge.md), an adversary could replace even the most informative answers. In the marker sample the crossing survives up to 13 replacements per listener out of 144. With 14 the bound no longer suffices. Under both a 20 ms timestamp allowance and 0.05 extra expected credit for other clues, just one replacement per listener removes the crossing. These limits describe the test. The number of actual replacements is unknown.
* **A predictable list.** Simple predictors based on the previous rhythm failed to detect a pattern in any sample. More informative cues or a known schedule could invalidate the comparison. The source material does not establish uniformity conditional on everything the listener could use.

## What this changes for the project

When simplifying the simulated observer, count any accessible total-time reference, sensory trace and prepared sequence of movements. A binary label can do more when such a reference remains connected. A classical record with 18 distinguishable states would suffice for the ideal task. Even one continuous variable could encode all 18 profiles.

The test constrains reports. It cannot say whether people experienced the durations they produced, how many clocks they used or whether any uncertainty was quantum. The most useful next separation is a [late request for one interval](../after_cue/experiment.md), with total time and rank held fixed and profiles drawn independently.

[Methods, source selection and replay](methods.md) · [Results](results.json) · [Challenges](challenge.json) · [Assumptions](inventory.json) · [Agency studies](../../README.md)
