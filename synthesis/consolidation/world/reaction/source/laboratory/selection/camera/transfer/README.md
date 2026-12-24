# Which atoms survive both halves of the Stanford experiment?

23 December 2026 · [Earlier camera results](../README.md) · [Calculations, failed checks and reproduction](runs.md)

**A repeated optical filter favours the same atoms on both passes.** Its count contains both the squared mean transmission and the variance of transmission across the cloud. Removing the correlation helps. At the independently measured central loss rate even fully independent passes leave too many atoms. A second discrepancy comes from the laser control. A smooth beam gives much too little phase variation across the two paths to account for the measured change in contrast.

The evidence comes from the [Stanford single-cloud experiment](https://www.nature.com/articles/nature16155) and [Overstreet's dissertation, chapter 3](https://purl.stanford.edu/sr449qv1699). The tests concern the response of the instrument. The [later dual-cloud tungsten phase](../../README.md#start-with-the-two-actual-runs) stays open.

## What the independent transfer measurement says

The experimenters applied a half pulse and 44 full pulses. They report two peaks of similar height with the transferred one narrower. Spontaneous emission affects both peaks. They measured its loss scale L separately with an off-resonant train, obtaining 75 ± 10 recoils.

The [figure extraction](protocol.md) gives a narrow-to-broad height ratio of 0.976 and an apparent width ratio of 0.701. The width ratio spans 0.667–0.750 across the edge corrections, thresholds and floor placements. Fitting a free edge intercept gives 0.649 centrally and becomes unstable at a dark setting, even giving 1.58. The drawing combines 36 exposures. Its silhouette, unknown blur and transverse projection cannot supply an integrated atom ratio with an uncertainty. The text provides no numerical ratio. [Raw measurement protocol and sensitivity results](split_results.json)

For an initially balanced split, fixed per-atom full-transfer probability Q, common ensemble and inert waiting arm, the actual integrated ratio would be r = E[Q⁴⁴]. The [power-mean bound](protocol.md#independent-count-consequences) gives E[Q⁸⁹]/E[Q] ≥ r². The same lower bound applies if the initial fast fraction P is at most one half for every velocity, because E[P Q⁴⁴]/E[1−P] ≤ E[Q⁴⁴]. For the two-state pulse this upper limit on P follows by integrating the amplitude equation |d arcsin √P/dt| ≤ |Ω|/2 over an area π/2. Additional momentum states and absorption of the waiting atoms require a new check.

| Loss scale L | Largest r consistent with the generous 90-recoil count limit | Also allow phase-independent extra counts | Also lower the two-recoil denominator |
|---|---:|---:|---:|
| 55 | 0.6550 | 0.6796 | 0.8274 |
| 75 | 0.5292 | 0.5490 | 0.6684 |
| 95 | 0.4677 | 0.4852 | 0.5908 |

The middle column uses the lower bound on the intended fraction at two recoils from the measured contrast. The comparison allows two reported errors and the [earlier extraction provisions](../envelope.md). A calibrated value for r would make this test decisive. Treating the apparent width as r in a Gaussian selection example would give 0.17793 at 90 recoils for L = 75 or 0.11613 for 55. Those predictions depend on the assumed conversion from the picture.

## Additional momentum states

The [calculation](ladder.md) allows a momentum class to transfer to either neighbour during a laser pulse. It tracks the waiting atom as well as the accelerated one. It retains only the intended histories between pulses. No atom counts, coherence times or tungsten readings selected the resonant settings. The multistate Hamiltonian follows the conventional [Bragg description](https://iopscience.iop.org/article/10.1088/1367-2630/aceb15) as an independent instrument assumption.

For a 2 mm/s launch RMS, the earlier model gives a one-way peak ratio of 1 and population ratio of 0.60851. Maximizing the resonant full transfer and balancing the half pulse gives 1.00021 and 0.59897 respectively. Both reproduce the qualitative observation. The latter requires a full-pulse area of 1.01067π and half-pulse area of 0.50757π. The calculated survival of the waiting arm changes the 90-recoil normalized count by at most 0.000114 in this convention at L = 75.

| 90-recoil optical model | Count at L = 75 | Lowest count at L = 55 | Timing crossing in µs |
|---|---:|---:|---:|
| Original areas with extra states | 0.14318–0.19764 | 0.09345 | 9.19–10.72 |
| Same peak drive on both pulses | 0.14635–0.20207 | 0.09552 | 9.20–10.73 |
| Maximum full transfer and balanced splitter | 0.14635–0.20207 | 0.09552 | 9.20–10.73 |
| Shorter effective pulses | 0.13464–0.21187 | **0.08788** | 6.68–8.66 |
| Longer effective pulses | 0.14773–0.18196 | 0.09642 | 12.88–14.01 |
| Printed comparison | 0.06255 | — | 6.900 |
| Observation | 0.06632 ± 0.00998 | — | 5.876 ± 0.741 |

Ranges cover the six prior incident spreads. The observation is a fitted Gaussian time. The 0.08788 case is +2.16 measurement errors and remains above the 0.08662 upper reading with extraction allowance. It brings the 90-recoil time within +1.08 errors but misses the 30-recoil time by −6.25 errors. The contrast remains above 0.9994 across all 90-recoil examples against 0.285 ± 0.040. None gives a joint recovery. [Complete cases](ladder_results.json) · [Independent numerical audit](accuracy_results.json)

## Changing which atoms survive the return

Write X for the one-way survival factor of the extra links, including the waiting arm. The distribution is weighted by the two-recoil response. It differs from the one-way peak measurement. At fixed velocities the survival factor is E[X²]. Replacing the return by an independent draw gives E[X]². The [difference is exactly the variance](return.md). The following example retains the balanced maximum calibration, 2 mm/s input and measured central L.

| Recoils | Repeated | Independent | Lowest over all pairings | Upper reading at two errors | Printed reference |
|---|---:|---:|---:|---:|---:|
| 16 | 0.66959 | 0.65499 | 0.64641 | 0.82612 | 0.64340 |
| 30 | 0.47805 | 0.44859 | 0.42822 | 0.39678 | 0.41400 |
| 60 | 0.25672 | 0.21858 | 0.18633 | 0.21626 | 0.16091 |
| 90 | 0.14763 | 0.11503 | 0.08455 | 0.08629 | 0.06255 |

The lowest pairing sends the most transmissive atoms on the outward pass to the least transmissive conditions on return. It is an extreme mathematical assignment. At L = 75 it allows the three reference-passing counts in 15 of 30 preparations when allowed to vary freely by order. The 30-recoil count excludes all 30, and the printed reference itself misses that count by +2.27 errors. [All pairings and conditional examples](return_results.json)

Reversing the velocity leaves an even transfer probability unchanged. The [velocity calculation](association.md) allows the exact simulated marginal distribution on each pass and every correlation between two underlying normal velocities, including negative correlation. The asymmetry in the velocity response can subtract at most 0.000013 from the unattenuated independent factor at 90. The smallest lower bound at L = 75 over all 30 preparations is **0.10289**. This still exceeds 0.08662. Arbitrary joint distributions lie outside this argument.

With two reported errors, the largest loss scale compatible with the three reference successes is 65.22 in the independent model. The outer limit for normal correlations is also about 65.22. Only the shortest pulse convention at the widest incident spread overlaps the one-error calibration 65–85 for independence. Requiring all four counts lowers the independent endpoint to 62.79. At L = 55 independent selection reaches all four counts in 16 preparations. In the 2 mm/s balanced example at 55, fitting the first three counts allows a repeat fraction 0–0.200 and hence a 90-recoil count of 0.07508–0.07933. These examples select the loss or association after seeing the counts and supply no mechanism for velocity changes or contrast.

Adding 0.5% for extraction changes the three-count outer limit for normal correlations to 65.41. Allowing the two-recoil denominator to vary separately for each reading weakens the comparison substantially. Its outer limit then reaches 92.45, and independent returns become possible at the central loss. The actual covariance of the normalized counts matters. [Continuous loss intervals and refinement](association_results.json)

## Phase variation from the laser

At fixed blue power the 30-recoil scan varies the sideband balance x. Assume fixed detected weights and a spatial phase change xY. For any baseline phase distribution the change of visibility cannot exceed |x| times the standard deviation of Y. The positive readings require at least **0.573 radians per unit asymmetry** at fixed normalization or **0.347** with the common normalization moved favourably within two errors. The negative point, taken with half the carrier power, separately requires 0.945 or 0.321 under the authors' effective-asymmetry convention.

For the reported 20 mm waist and nominal detunings, the [smooth Gaussian beam calculation](smooth.md) gives an upper bound of **0.00650** for a collinear beam without using the cloud size. At a 0.5 mrad tilt from a later setup, allowing 1 mm RMS per coordinate, the upper bound is 0.08136. Even doubling the nominal light-shift coefficient leaves this example short. The upper bound becomes inconclusive at 5 mrad. Across the explicit Gaussian examples, including that tilt, the smallest predicted fractional contrast at x = 0.530 is 0.96387 against 0.33871 ± 0.11291. The scalar detuning response, tilt examples, common trajectory offsets and unchanged atom populations are assumptions. This result leaves small-scale intensity structure and changes of transfer or readout open. [All six readings and bounds](smooth_results.json)

## Consequence for the world model

Keep the original 8.95 cm upper phase at +2.341 combined errors against +1.075 for the published midpoint, both runs, the 4.31 cm failures, six wide controls and both population changes. The single-cloud contrasts do not determine the sign of a phase on tungsten. No registered prediction or public release was changed.

The [individual shot and timing study](../shots/README.md) now checks Fig. 3.4 and the noise model on pp. 96–98. A common detector gain can cover the four off-peak means in many finite-camera examples. The narrow near-peak ranges at 60 and 90 recoils remain unexplained under independent uniform phases. Keep the 60-recoil variation in off-peak noise and the 30-recoil trace discrepancy. A proposed change must predict the independent transfer and detector controls before being applied to the signed gravity phase. [Regression](regression.json) · [Node handoff](runs.md)
