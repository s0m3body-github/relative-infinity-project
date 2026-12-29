# Can we put a number on how much the light itself mattered?

[Study](README.md) · [Derivation](bound.md) · [Analysis plan](protocol.md) · [Reproduction](runs.md)

In [Kilpeläinen et al.](https://www.nature.com/articles/s41467-024-48750-y), dark-adapted participants selected the stronger of two intervals. The study also examined ON and OFF retinal responses in separate nonhuman primate tissue. We ask a different question of those records. If we could hold the rest of the response device fixed and replace only the random count of incoming events, how often would its binary answer change?

The answer depends on the optical law and on access to other cues. **No individual count redraw was observed.** The [archive](https://doi.org/10.6084/m9.figshare.25737099.v1) supplies human keys and nominal stimulus settings. The retinal experiment supplies spike times. There is no matched chain from an individual photon through a person's retina, recurrent computation and experience report.

## From voltage to a pair of probabilities

Use the [authors' calibration](https://doi.org/10.5281/zenodo.10459936) as written, including the individual pupil areas, conversion polynomials, neutral density $10^{-5.95}$, 100 square millimeter sensor reference, 500 nm, 20 ms, 18 degrees eccentricity and ocular factor 0.45. [Implementation](choice.py). Convert watts at the cornea to expected photons, and separately to expected whole-stimulus rod activations using the collecting area and rod density. Each scale describes a different proposed input boundary. Treat the two activations as independent Poisson counts conditional on their prescribed means. Calibration uncertainty, fluctuations in delivery, other photoreceptors and unmodelled cues could break the premise.

For each participant, pedestal and voltage, the archive codes the stronger interval as 1 or 2 and the responses as 49 or 50. The minimum voltage in each folder gives the reference, with a dark reference in detection. The first-interval response contrast $d$ is twice the side-balanced accuracy minus one. For a table of counts $(a,b)$ on first-bright trials and $(c,d_0)$ on second-bright trials, use $(ad_0-bc)/[(a+b)(c+d_0)]$. Ordinary accuracy is $(a+d_0)/(a+b+c+d_0)$. We keep both, with no fitted threshold or bias correction.

[Primary reduction](lightvision.json). The 176 files have distinct digests. The 28 folders yield 196 strata, including 28 equal-level controls. Of 22,106 rows one has an invalid response, leaving 22,105 valid keys and both sides in every pooled stratum. The largest deviation from one-half in the side-balanced frequency of pressing the first key was 0.225. None of the equal-level controls or next-key comparisons cleared the contrast cutoff. Among different levels 97 did.

With $m,n$ reports on the two sides, use

$$
d_L=\max(0,|\hat d|-\sqrt{(1/m+1/n)\log(2\cdot196/0.05)/2}).
$$

This is a simultaneous Hoeffding limit assuming independent reports conditional on fixed design and the stated common contrast per stratum. It accounts for scanning levels. It does not account for stopping with fatigue, correlated reports or reusing the archive to design new tests. The shifted-key control uses the same cutoff descriptively.

| Largest per-stratum lower bounds | Dark comparison | Two nonzero flashes |
|---|---:|---:|
| Half nominal activation rate, bits | 0.0009962 | 0.25633 |
| Nominal, bits | 0.00001013 | 0.14579 |
| Nominal, change probability | 0.00000123 | 0.05957 |
| Twice nominal, bits | $5.99\cdot10^{-10}$ | 0.06821 |
| Corneal photons, bits | unresolved | 0.00401 |
| Nominal, using complete files per stratum, bits | 0 | 0 |

Maxima for different quantities are taken separately. All five participant folders gave a larger maximum nominal entropy floor for discrimination than detection under trial independence. In the strongest discrimination condition the nominal means were 13.951 and 20.447, with 72 trials on each side, balanced accuracy 77.08%, $d_L=0.18876$. In the strongest detection condition the bright mean was 10.384, the two sides had 85 trials each and balanced accuracy was 68.24%. The comparison concerns what the data force under the model. It does not rank the underlying amounts or establish a within-person ordering of true sensitivities.

The [corrected finite-support check](lightsupport.json) found seven raw discrimination contrasts above the nominal ceiling. At half scale there were fourteen, at double scale five and at the cornea four. Each scale also had one perfect detection contrast beyond the ceiling. No simultaneous lower limit exceeded its ceiling. A perfect empirical contrast can occur by chance. The [historical summary](lightvision.json) missed some raw violations due to [rounding at one](runs.md#retained-failures-and-authoritative-comparisons). Tiny positive values can reflect roundoff near $V=1$.

## Treating an entire file as one unit

The primary per-stratum check averaged complete file contrasts with both sides represented. Their range is $[-1,1]$. With $s$ files the half width becomes $\sqrt{2\log(2\cdot196/0.05)/s}$. Every floor vanished. A file can be shorter than a laboratory session.

The [exploratory follow-up](challenge.md) changed the question to the **average** across different strengths. [Results](lightpool.json). First weight eligible levels equally inside each file, then weight eligible files equally. Count the missing answer against the intended contrast. Consider each task, the subsets with nominal $0.2\le V\le0.8$, equal levels and the next-key control for discrimination. Let $Y_i\in[-1,1]$ be the file score and $m_i$ its conditional expectation before that file. Arbitrary dependence among answers inside a file is allowed provided the marginal command and optical assumptions for the contrast still hold.

For six groups and two bounds per group use $\alpha=0.05/12$. The one-sided Hoeffding bound subtracts $\sqrt{2\ln(1/\alpha)/n}$ from the file mean. For $s=0.75$, the product of $(1+sY_i)/(1+s m_i)$ has mean one by conditional expectation. Markov's inequality and the arithmetic-geometric mean inequality therefore give the second lower bound

$$
\bar m \ge
\frac{\exp[(\sum_i\ln(1+sY_i)+\ln\alpha)/n]-1}{s}.
$$

Use the larger bound or zero for positive contrast. The design, groups and file counts are treated as given in advance. For each cost, allocate the required average contrast by filling the convex segments in order of increasing slope, with segment widths weighted by their design shares. This relaxation permits different responders at every level.

| Comparison | Files | Trials | Mean | Hoeffding | Product | Nominal bits | Change |
|---|---:|---:|---:|---:|---:|---:|---:|
| Detection | 51 | 5,436 | 0.47560 | 0.01200 | 0.28977 | unresolved | unresolved |
| Discrimination | 125 | 13,512 | 0.54483 | 0.24870 | 0.46123 | 0.01402 | 0.00359 |
| Moderate discrimination | 118 | 4,968 | 0.22418 | 0 | 0.14293 | 0.11500 | 0.04745 |
| Equal | 176 | 3,158 | 0.01885 | 0 | 0 | 0 | 0 |
| Next key | 125 | 13,512 | −0.03980 | 0 | 0 | 0 | 0 |

No detection levels qualified for the moderate group. For moderate discrimination a shortcut carrying the command on 5% of trials per setting reduces the nominal floor to 0.07154 bits, and at 20% it reaches zero. At the cornea with no shortcut the same design gives 0.00230 bits. These results depend on the assumed boundary.

## Giving the observer the past

[Schedule control](schedule.md) · [Estimates](lightsequence.json). Balance itself could leak the correct side. Grant the device all earlier true labels, including any feedback that real participants lacked. Within each file at one voltage, fix the number of first-side assignments. Hypothesize that all orders with those counts are equally likely, with no other incoming label information. Alternatively grant these margins every four or every two presentations at that voltage, in archive row order. These are sensitivity models. We have no verified trial generator or external chronology. A fixed sequence known in advance can invalidate them all.

Given the margin and previous assignments, the remaining first-side fraction $\pi_i$ is predictable. Write $X_i=1$ for first brighter and $Y_i=1$ for a first response. For each history let $d_i$ be the difference of the two first-answer probabilities, and define

$$
Z_i=(2Y_i-1)(X_i-\pi_i),\quad w_i=2\pi_i(1-\pi_i),\quad
E[Z_i\mid\text{past, design}]=w_i d_i.
$$

Unknown responses receive the worst possible sign. The result remains conservative for any completion. Trials where the answer is already predictable receive zero weight. Allow arbitrary dependence on past outcomes. The conditional score range is inside $[-b_i,b_i]$ where $b_i=\max(\pi_i,1-\pi_i)$ on uncertain assignments and zero otherwise. Hoeffding's exponential inequality, multiplied conditionally with fixed $\lambda=1/8$, bounds the weighted mean contrast below by

$$
\frac{\sum Z_i-\ln(80/0.05)/\lambda-\lambda\sum b_i^2/2}{\sum w_i}.
$$

Use zero as the floor when there is no weight or the numerator is negative. The 80 comparisons cover ten groups, four schedules and both the actual report and a forecast from the more probable remaining label. The latter never cleared the cutoff. Neither did the equal-level control. A positive aggregate does not imply a positive result for each participant. For example, with whole-file margins four of the five moderate groups cleared the cutoff, and with shorter blocks none of the five did separately.

For 3,984 discrimination trials the analytic upper bound on $V$ was at most 0.8. No convolution or hull solver is needed in this test. Multiply the weighted lower contrast by $h_2(0.8)/1.6$ or $0.2$. Both limits apply to **side-balanced decisions weighted by the remaining assignment uncertainty**. For 5% leakage subtract 0.05 before multiplying, with a floor at zero.

| Margins revealed | Predictable | Lower contrast | Bits | Change | Change with 5% leakage |
|---|---:|---:|---:|---:|---:|
| Whole file at voltage | 415 | 0.13316 | 0.06008 | 2.663% | 1.663% |
| Blocks of four | 1,780 | 0.09473 | 0.04274 | 1.895% | 0.895% |
| Pairs | 2,896 | 0.06797 | 0.03067 | 1.359% | 0.359% |
| Every label | 3,984 | 0 | 0 | 0 | 0 |

For pairs, 1,088 first members of mixed pairs carry all the weight, equally. This is a hypothetical redraw probability. No participant was tested twice in an identical state. A preloaded random tape indexed by the physical intensity reproduces all behavior without any fresh fundamental choices. An unrestricted command bypass also makes the floor zero, even for replacement sensitivity.

The three analyses reuse observations. Their intervals are conditional calculations within each specified family. The participants paced the task themselves and fatigue affected session lengths. A replication should log randomization, block order and stopping, measure optical drift independently, physically isolate timing and electrical cues, and retain every failed and missing trial. No clinical or consciousness inference follows here.
