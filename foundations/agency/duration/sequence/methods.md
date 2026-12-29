# Reading a rhythm from the first attempt

[Results](README.md) · [Frozen tests](protocol.md) · [Amendment](event-plan.md) · [Additional checks](diagnostics.md) · [Source links and digests](sources.json)

## Which attempt counts?

The [MEG article](https://doi.org/10.1016/j.isci.2025.114212) analyzed 20 of 23 participants. The [behavioral table](https://osf.io/p6m7s/) has no block column, trial indices from 0 to 306 and incomplete response triples. In the [earlier deposit](https://osf.io/guk54/), the MEG table includes 187 blocks for 23 people. The published import code excludes error trials. A complete set of responses in such a table can conceal a repeat. We could not recover the planned first attempts by dividing trial indices into blocks of 36.

We therefore kept all 23 participants and 184 runs in the [event archive](https://openneuro.org/datasets/ds006720/versions/1.0.0), including records potentially implicated in the exclusions. The results answer a different sample question. We used the event files alone, with no neural signal analysis.

1. Within each run take the first presentation of each three-interval code, in recording order. Every one of 73 extra presentations followed a missing-response marker for that code. The marker [audit](events.py) finds all 18 codes in 182 runs. The stricter [reconstruction](trials.py) gives zero hits for four runs with ambiguous assignments and one further incomplete run. Those 90 slots remain in the denominator.
2. Use nominal interval proportions 2, 3 and 4. Check the three gaps between `stim/2`, `stim/3`, `stim/4` and `rp_on` with 500 ms subtracted from the last. They must agree with the coded permutation at its total to within 10 ms per interval. The short variable first marker gap does not follow the target durations. These are digital triggers, with no independent acoustic calibration.
3. Require four consecutive press onsets in order after the retention period and before feedback. Among 3,222 remaining slots, 22 failed the stimulus check, 68 more had a missing response and 12 more failed the press check. This leaves 3,120 valid first reports. An invalid report earns zero. An unscorable run earns zero for every question. Replacing first presentations with final ones gives 1,193 swap, 1,289 rank and 658 scale hits. We retain the first-attempt scores.

## What history buys

Fix independent noise and past history. Grant the relevant interleaving of conditions, with no advance information about order within the remaining alternatives. For `r` equiprobable alternatives a decoder of `K` accessible states can produce at most `K` distinct exact answers, so its chance is at most `min(K,r)/r`. Choosing that many remaining alternatives and encoding their identities attains the ceiling. This is a restriction on the entire target-dependent record reaching the action. A timer, a motor plan or a returned signal counts if it can carry the answer.

* For the swap, condition on total and final interval. Each pair has two orders. The first is fair under the shuffle. There are nine pairs per block.
* For scale, condition on ranks. Each order has three totals. Score the first by nearest total to the reproduced sum, with ties failing. There are six decisions per block.
* For order, condition on total. Twenty-four sets of six orders per listener give the two-state probabilities $2/6,2/5,2/4,2/3,1,1$. [Enumeration](test_bounds.py) checks all 720 lists for each state budget.

These conditional bounds remain valid for adaptive responses. Couple each success to a uniform draw and replace its conditional probability by the ceiling. This gives independent Bernoulli upper bounds on the sum after fixing the exogenous interleaving. [Integer polynomial multiplication](bounds.py) computes the tails exactly. A missing decision scored as zero can only lower the count. The family correction requires no independence between people. Unique observed order lists cannot establish uniform shuffling. The calculation requires retries to reveal nothing about future first presentations.

## Attempts to break the result

| Change | Swap crossings | Order crossings | Scale crossings |
|---|---:|---:|---:|
| First attempts | 13 | 0 | 14 |
| Add 0.05 to each conditional chance bound, capped at one | 10 | 0 | 9 |
| Add 0.10 | 8 | 0 | 7 |
| Require success for every press displacement up to 5 ms | 12 | 0 | 14 |
| Up to 20 ms | 10 | 0 | 12 |

For a timestamp error bound $e$, a difference of two intervals can move by $4e$ and the total by $2e$. Require positive intervals and strict decisions beyond those margins. Reversing the expected sign gives 379 hits and reversing all ranks gives 152, each with zero crossings. Among the [additional checks](checks.json), the upper bound on the probability of the observed early joint mean under a two-state decoder is 0.0294 for a fixed split, rising to one under the 20 ms stress. The split was chosen after seeing the full scores. This value has no adjustment for exploratory selection.

## Do the archives agree?

Match triples one to one without subject identities. Require the same total, rank code and a maximum discrepancy in every press interval. The [matching calculation](checks.py) maximizes the number paired at each tolerance. At 0.5 ms, only 992 first reports match the earlier MEG table and 35 the later one. At 5 ms, **3,120** match the earlier table and **2,512** the later one. With reversed ranks at 5 ms both counts fall to zero. Using releases instead of press onsets gives only 22 and 26 matches. Compatibility at this resolution neither identifies individual trials nor supplies a device error bound.

For [behavioral experiments 1 and 2](https://doi.org/10.1037/xlm0001449), the exported completed trials contain all 18 labels per block. They also include indices beyond 54. On 126 and 84 blocks, respectively, first encounters **within the export** give 945 and 592 swap hits, 1,261 and 657 full orders and 628 and 339 correct scales. With the authors' strict three-standard-deviation screen counted as misses the corresponding pairs are 927 and 571, 1,250 and 650, and 609 and 325. These comparisons are descriptive. A first completed trial need not be the first assignment.

## Reproduce from the project root

Use Python 3.12 with its standard library. The download caches the original OSF archive, the behavioral tables, a pinned GitHub file index and the event files under `build/sequence`. It checks hashes before scoring. No brain images are needed.

```sh
python3 -S -m foundations.agency.duration.sequence.fetch build/sequence
python3 -S -m unittest foundations.agency.duration.sequence.test_data foundations.agency.duration.sequence.test_trials foundations.agency.duration.sequence.test_bounds foundations.agency.duration.sequence.test_score foundations.agency.duration.sequence.test_checks
python3 -S -m foundations.agency.duration.sequence.score build/sequence
python3 -S -m foundations.agency.duration.sequence.checks build/sequence
```

Compare parsed JSON with [results.json](results.json) and [checks.json](checks.json), respectively. Require identical counts and absolute differences below $10^{-12}$ for floating-point outputs. The last command checks the split against the issued joint total. The isolated replay also used the regenerated total.
