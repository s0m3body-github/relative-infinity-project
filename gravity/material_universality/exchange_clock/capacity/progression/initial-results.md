# What changes when the surroundings keep evolving?

**Correction to the apparatus interpretation.** The short inverse below is a counterfactual control. [Karski's full sequence and new results](transport/README.md) show that the full inverse is the relevant comparison. Keep the numerical replay below as a regression test.

**19 December 2026 · Interim results.** Three of the [seven studies](studies.json) finished, along with both earlier [rounding studies](../followup.json). Four S2 comparisons are still running. All five completed reductions have diagnostic verdicts. No registered reference-only discrepancy has been closed. [Study design and physical assumptions](README.md) · [Selected results and job IDs](initial-scores.json) · [Full caesium return check](return-check.json)

## Caesium has one retrospective solution for part of the distribution

In the [earlier grid](../precision-and-return.md#can-one-forward-calibration-predict-the-reversal), none of 36,135 choices recovered the central bin of the reversal while preserving all 21 readings the ideal reference already explained. The current [walk](vibration.py) keeps track of axial vibration throughout all steps. The commanded motion reverses while the vibrational phase keeps advancing. The trial shared rate multiplies both the spin rotation and the oscillator phase rate by $1/(1+\lambda n)$ at occupation $n$. The drive remains prescribed. This approximates a demand on the apparatus using occupation. It does not derive the response of an arbitrary region.

One of 159,936 settings meets the same two goals. It uses the short inverse pulse. The long version gives 0.50843 at this setting and fails the central test. The centre of Figure 4B is **0.421319 ± 0.027597** including background. The authors' estimate of the coherent fraction refers to a different quantity. The comparison uses twice each digitized statistical error. The ideal reference predicts 1 at the centre, so this is a shared failure. The protected readings comprise 19 forward bins and the two extreme return bins at ±6. They do not include every measured bin. [Karski et al., Figure 4 and supplement](https://arxiv.org/pdf/0907.1565#page=5)

D1 checked the original 448 packets and identified grid entry 223, trial 206. The full pulse duration is 16.25 µs, the displacement parameter 0.18, the fractional rotation offset +0.015 and $\lambda=0.05$. The first three rows hold the apparatus parameters fixed. The last row uses the shared setting chosen from the forward histogram and first five widths alone.

| Short inverse at 64 vibrational levels | Centre | Signed difference in statistical errors | Protected readings kept |
|---|---:|---:|---:|
| Ordinary spin and vibration | 0.707026 | +10.35 | 10/21 |
| Slow spin alone | 0.598147 | +6.41 | 13/21 |
| Slow spin and vibration together, selected after seeing the return | 0.450810 | +1.07 | 21/21 |
| Slow both, selected from forward data | 0.504703 | +3.02 | 15/21 |

The retrospective central return changes from 0.451773 at 10 levels to 0.450832 at 16. The 48- and 64-level results agree to eleven decimal places. The 21 controls survive at all six resolutions. These checks address numerical truncation at this setting. They supply no independent experimental confirmation.

Three constraints remain.

* **Shape.** At −1 and +1 this setting predicts equal probabilities of 0.151058. The observed probabilities are 0.094033 ± 0.013023 and 0.146512 ± 0.016280. The signed differences are +4.38 and +0.28 statistical errors. Bins −5, −4, +4 and +5 also fall outside the two-error windows. At +5 the prediction is 0.000588 for 0.012637 ± 0.004767. These are individual residuals without a joint significance calculation.
* **Calibration.** The one successful setting was located by looking at the reversal. The predeclared forward choice uses a 12.75 µs pulse and $\lambda=0.035$. Its failures remain in the comparison.
* **Excitation.** With the larger displacement the calculated probability of changing the initial thermal oscillator number is 10.18%. No simultaneous solution appeared in the subset below 3%. The [paper's transport estimate](https://arxiv.org/pdf/0907.1565#page=5) for its 19 µs ramp motivates that cut. The model statistic includes both upward and downward transitions. Its equivalence to the experiment's excitation estimator is unverified.

**Next discriminator.** Reconstruct the shift from the measured ramp and the initial motional populations. Separate upward from downward transitions and constrain the inverse pulse independently. Compare the signed left and right neighbours and the outer bins before accepting any change in the centre. Retain the same no-competition and spin-only controls. This would test whether ordinary imperfect transport and readout can account for the apparent advantage of coupled rates.

## Hydrogen trades one agreement for another

The [primary change](README.md#repeated-hydrogen-encounters) retains the unresolved electron energy across repeated encounters in positive-energy s channels on both return paths. The original weights and coupling are fixed. The four targets are different representations of the same experiment. The counts below use the original 64 priority readings with the previously adjudicated merged integral.

| Target | Original passes | New passes | New failures among original passes |
|---|---:|---:|---|
| A4 | 64 | 63 | 40° 2s/2p |
| H4 | 63 | 61 | 15° magnetic population fraction and 20° normalized 2p |
| A7 | 61 | 63 | 40° 2s/2p |
| H7 | 63 | 62 | 20° normalized 2p |

A7 recovers the 10° total, 90° 2p and 90° ratio. H7 moves the 40° ratio from 0.470149 to 0.464684. The accepted interval is 0.380–0.464 and the reference gives 0.408. At 2,048 subdivisions it is 0.464684 to six decimal places, on the same side of the threshold as the analytical integral. Keeping the energy only on the short path gives 0.463024, inside the interval. That choice predicts 0.412424 at 20° for the normalized 2p measurement with range 0.413–0.429 and reference 0.414. The original prediction there was 0.413456.

The H7 primary result retains both 20° 2s reductions (0.121599), the 100° sum (0.006151) and the 100° ratio (1.71938). Its total 2p yield of 2.50797 passes the [merged interval](../../../../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) and misses the original Williams interval of 2.55–3.03. Do not select one path or target by inspecting these results. The treatment of the angular distribution and its normalization still needs a common explanation.

## Microwave reflection barely changes the delay at zero competition

The reported shifts are +18 ± 1 and −14 ± 4 ns. Applying the same Gaussian fits to the published simulation gives +17.764 and −15.158 ns. With the new line model and no extra competition, the zero-storage control gives +21.631 and −22.106 ns. Assigning half the round-trip scale to the terminal current gives +21.631 and −22.105 ns. Changes at this scale are smaller than the observed step-refinement differences. The bare reference and weak coupling were recalibrated under the [same protocol](README.md#a-driven-terminal-current).

Across the tested storage fractions, demand rules, drive calibrations and eleven coefficients, none of the 220 retained paired parameter draws per setting reproduced the positive delay within two errors. The negative delay can pass separately. This rules out a repair on the sampled grid. The draws are sensitivity tests, and the grid gives no continuous exclusion. A next check should constrain the frequency-dependent phase and detector response independently using both waveforms. The compact microwave score arrays contain coefficient, retained draws, separate pass counts in frequency order, and joint passes.

## Numerical controls and remaining work

Both [rounding studies](../followup.md) finished. The selected reversible rule beats the older left-first rule on both reserved sets at 16, 20 and 24 bits with apparatus spacing, and only at 20 bits with fixed area gain. No selected rule beats direct rotation in the same units on both sets. This is a numerical comparison. S2's joint astrometry and spectroscopy verdict still depends on the four complete calibration ensembles.

## Evidence and collection

The [additional check](return_check.py) ran on D1 as `a37bedeccf2042e0ad69bc4402fe0e94` at revision `0e65f3b93267b72ac4c9c95b268ca172f8fc36f3`. The [input list](return-inputs.json) preserves the archived packet hashes and the forward choice. To fetch the original receipts from the project root, run

```sh
d=gravity/material_universality/exchange_clock/capacity/progression
jq -r '.[].run.id' "$d/initial-scores.json" | while read -r job; do
  python3 -S -m rip_queue.client fetch "$job"
done
python3 -S -m rip_queue.client fetch a37bedeccf2042e0ad69bc4402fe0e94
python3 -S -m rip_queue.client status db2454bd5126460ab6195cdeefc585c2
```

[Collect all seven scores after the S2 studies finish](README.md#collection).
