# How to audit the one-bit comparison

[Findings](README.md) · [Plan before computing partial credit](protocol.md) · [Later challenges](challenge.md) · [Sources and hashes](../sequence/sources.json)

## Records and eligibility

The [recording study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12757647/) used four tones, a half-second wait, 4.2 seconds of retention, and four presses. The listener knew the whole rhythm would be requested. We reused the [event reconstruction](../sequence/methods.md) on the [OpenNeuro markers](https://doi.org/10.18112/openneuro.ds006720.v1.0.0). Of 184 runs, five are unusable and take the lowest possible score at every position. The other runs contain 3,222 first presentations. Of these, 3,120 have valid responses. The stopped analysis of the 20-person behavioral release stays stopped.

In [behavioral experiments 1 and 2](https://doi.org/10.1037/xlm0001449), retention lasted 3.5 seconds and responses used a keyboard. [The deposited tables](https://osf.io/guk54/) contain completed trials. We checked positions and stimulus identities against the earlier reader. Each block contains 54 distinct trials, 18 each with one, two or three intervals. We use **all** trial indices when checking continuity and score only the three-interval rhythms. The method assumes one-based attempt indices and no unrecorded restart. Missing numbers can signal a failure before a successful repeat.

| Behavioral sample | Complete indices | Blocks with a gap | Three-interval reports before any gap | Unused slots |
|---|---:|---:|---:|---:|
| Experiment 1 | 78 blocks | 48 | 1,759 | 509 |
| Experiment 2 | 45 blocks | 39 | 1,060 | 452 |

At the first gap, take the minimum factor for a possible three-interval attempt, then stop that block. If the hidden attempt concerned a different task its factor would have been one. Paying the smaller amount guards against preferential loss of poor responses. A gap after the last relevant trial has no effect. If a condition is given away, use the largest remaining group for this charge. The more severe control charges every unused slot. The stopping argument requires that a gap is knowable at the time of the failure. It would fail if the export selected trials using later outcomes.

Experiment 1 excluded one person for low correlation. Include a zero e-value for that person. The experiment 2 table covers the 14 reported participants. As in the original import we exclude the experimenter. We do not add the older MEG export as another group. These are sample-specific results.

## What the bound assumes

Let `H` be the permitted history and independent shared randomness, and `X` the next rhythm, uniform over the `r` remaining candidates conditional on `H`. A decoder with at most `K` messages can produce at most `K` reports once its independent randomness is fixed. For any one of these reports `y`, let the credits `q(x | y)` be nonnegative and sum to at most one. For invalid reports use all zeros. Whatever the encoder does,

$$
\mathbb E[q(X\mid Y)\mid H]
\le \frac{1}{r}\sum_x \max_{j\le K}q(x\mid y_j)
\le \frac{1}{r}\sum_{j\le K}\sum_x q(x\mid y_j)
\le \frac Kr .
$$

This is a finite [communication task with a bounded message](https://arxiv.org/abs/1304.5723). Counting messages places no bound on local computation. For nonuniform choices, the sum of the largest `K` assignment probabilities also bounds expected credit. To see it, the maxima across candidate messages sum to at most `K` and each is at most one. A deviation of at most 0.05 in total variation therefore raises the uniform ceiling by at most 0.05. This is a hypothetical allowance.

The [score](witness.py) makes each factor nonnegative with conditional expectation at most one. Multiply within a listener and average the 27 balances at the end. Any whole run replaced by the product of its factor minima can only lower the score, even if its exclusion depended on the responses. For press perturbations the squared distances share the same quadratic term. Their differences are affine in the four timestamps. The negative log of credit is a log-sum-exp of affine functions, hence convex. Every point in the box is a convex combination of vertices. Evaluating all 16 corners suffices for the lowest credit. Eligibility stays fixed.

### Reading the evidence

An [e-value](https://arxiv.org/abs/1912.06116) has expectation at most one under the restriction. A mean of these values over people satisfying the restriction has the same guarantee without independence. Markov's inequality bounds the probability of a mean at least 60 by 1/60. Adding the three bounds gives 0.05 for the fixed joint tests.

For the conditional lower bound, suppose the actual number of exceptions is `j`. The mean after removing the `j` largest e-values cannot exceed the mean over the people satisfying the restriction. Overstating the count would require this particular trimmed mean to cross 60. This argument uses a fixed set of people subject to the restriction. It supplies no individual diagnoses. The rule was fixed after earlier analyses of these data, so these numbers are reference levels for the calculation. A new experiment would have to fix the analysis before collecting data.

| Sample | Joint mean | Median | Mean without the largest | Mean when both timing and extra credit are allowed | Same, without the largest |
|---|---:|---:|---:|---:|---:|
| Recording markers | 1.01 × 10¹³ | 166 | 6.12 × 10¹¹ | 86.0 | 12.9 |
| Experiment 1 | 9.66 × 10¹⁶ | 2.53 × 10¹¹ | 1.09 × 10¹⁵ | 2.72 × 10⁸ | 3.55 × 10⁶ |
| Experiment 2 | 1.05 × 10⁹ | 54,487 | 2.78 × 10⁸ | 80.2 | 39.4 |

The combined stress allows 20 ms per press and 0.05 extra expected credit on each trial. The two means just above 60 fall below it upon deleting one person. Reversing all target ranks gives joint means below 0.002 in all three samples. The assignment-only mixture gives 0.126, 0.132 and 0.471, while a forced cyclic list gives over $10^{27}$. It only inspects the preceding three-interval label. Failure to detect these patterns leaves other schedule dependencies open.

## Reproduction

Run from the root with Python 3.12. The first command reuses cached files when available. It retrieves the four behavioral tables and the 184 event files specified by the previous study. The main computation uses the standard library.

```sh
python3 -S -m foundations.agency.duration.sequence.fetch build/sequence
python3 -S -m unittest foundations.agency.duration.credit.test_prefix foundations.agency.duration.credit.test_credit foundations.agency.duration.credit.test_challenge
python3 -S -m foundations.agency.duration.credit.score build/sequence
python3 -S -m foundations.agency.duration.credit.challenge build/sequence
```

Compare the last two outputs with [results.json](results.json) and [challenge.json](challenge.json). Require exact counts and relative differences below $10^{-9}$ for nonzero floating-point values. The [separate calculation](crosscheck.py) uses NumPy, raw distances in seconds and log products. It shares the verified source histories. It checks the joint score, the 20 ms version and the combined stress against the issued results.

```sh
python3 -m foundations.agency.duration.credit.crosscheck build/sequence
```

The clean replay passed 15 tests, reproduced both records exactly and had maximum relative discrepancy below $1.1 \times 10^{-14}$ in the second calculation.
