# Does the order of the shots matter?

23 December 2026 · [Single shots and coordinates](../protocol.md) · [Overstreet, pp. 87–90 and 94](https://purl.stanford.edu/sr449qv1699) · [Kovachy et al., extended data](https://www.nature.com/articles/nature16155)

The red and grey panels are examples of experimental trials. The authors report mirror motion producing large phase changes and a cycle time of roughly 22 s. Each shot supplies one first-port count divided by both counts. Use position in the displayed sequence. The actual time stamps, gaps, selection of examples and correlations between panels are unknown. Never bridge two traces or treat the trials at the same horizontal position in different panels as simultaneous. Keep all eight series, including 18 displayed shots of each colour at two recoils.

Test exchangeability conditional on each unordered set. Compare the observed order with 16 independent batches of 8,192 uniform permutations per trace, using common permutations for the independent coordinate readouts. Use the same signed threshold for numerical ties to 10⁻¹⁰ in each dimensionless statistic. Rank by (1 + number at least as extreme)/(1 + permutations). Preserve both halves separately. Calibrate the following four measures in each trace.

1. With deviations y from the group mean use the squared adjacent differences divided by Σy². Its expectation under shuffling is two. Score the absolute departure from two and retain the signed value. This detects smooth and alternating records.
2. Use absolute Pearson correlation with displayed position for linear drift. Keep the sign and the slope in fraction per trial.
3. For every contiguous block of length k from three to half the series, take the absolute sum of y in the block divided by its permutation standard deviation √[k(m−k)Σy²/(m(m−1))]. Keep the largest across all positions and widths. The permutation tail includes the search.
4. Repeat the block test on centred squared deviations. This measures a concentration of excursions which may include local drift.

Also use the exact two-sided number of runs about the median, ranked by absolute distance from 1 + m/2. For m = 2h, strings of h high and h low with 2j runs number 2 binom(h−1,j−1)². With 2j+1 runs they number 2 binom(h−1,j) binom(h−1,j−1). The denominator is binom(2h,h). Require an unambiguous median split.

Report all individual tails, and apply Holm adjustment across five measures on each of eight traces. The alternative coordinates are an extraction sensitivity on the same observations. Keep both. A non-detection does not establish independence, uniform phase, a common phase process across orders or stationary noise between separate exposures. Clustering within a shot group cannot by itself predict the gravity phase. The [range and noise tests](../README.md) retain their separate assumptions.
