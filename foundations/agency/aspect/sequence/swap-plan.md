# Can we detect a memory write while preserving the number of reports?

Two independent physical devices of the same design each have one input and one binary output. Both receive the same repeated probe. Compare stable individual propensities with a counter updated by previous reports. Choose the initial mixture once, independently in each fixed device. Give each updating device the same initial probability. Use the Bayesian predictive probability after each prefix as its next emission rule.

In each pair, let each device write its own first n bits into a feedback counter. Pass the completed counters through straight or crossed return wires once. Keep an external record of which unit emitted each bit. Use straight wiring for the next m probes. Do not select particular pairs by their outcomes. No test can read the hidden propensity or the counter. Fixed schedules, exact binary reads, independent innovations, matched clocks, instantaneous wiring within a step and costless arithmetic are supplied.

Predictions before calculation, for two possible propensities with high weight w:

* Ordinary labelled histories agree. Even with crossed wires, the aggregate continuation is unchanged. Do not update from the other unit during production of the first block.
* Write D(k) for the total variation distance between high/low and low/high ordered pairs of k-probe blocks. The distance between the labelled crossed and straight continuations including the prefixes should be 2w(1−w)D(n)D(m). For a fixed number of probes, try equal amounts of observation before and after the exchange. Count all pairs, including the ones with identical histories.
* Exhaustively compare the two mechanisms on short binary paths, then compare binomial and random walk formulas on longer ones. Include unequal priors, a very small propensity difference, deterministic endpoints, identical propensities, a collapsed prior, one missing block and pair totals alone. The rates are design points, not human estimates.
