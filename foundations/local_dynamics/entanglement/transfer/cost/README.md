# Does maintaining a connection cost local work?

22 December 2026 · [Restoring the rejected photons and withholding detector readings](local/README.md) · [Scheduled checks and collection](local/runs.md)

[Completed comparison and follow-up on the two links](results.md) · [Verified scheduler record](runs.md#completed-review)

21 December 2026 · [Scheduler handoff](runs.md) · [Early packets](early.json) · [Previous measurements and discrepancies](../results.md) · [Full study grid](grid.json)

Hajduch proposes that an encounter can leave an additional connection between two systems. A region can then have competing local demands even when the spatial paths are long. We test which parts of that idea leave distinct records. The storage experiments measure a physical memory. They do not establish that an extra edge exists. There is no separate experimental handle on an idle cost shared equally by all arms.

## First finding from the receiver

The [D2 phase calculation](bounds.json) holds both optical links, all gates, acceptance rules and other noise fixed. It replaces the coherence of Bob's memory with an arbitrary real factor s from −1 to +1. For a fixed sign, unnormalized accepted successes and all accepted trials are each affine functions of s. Both endpoint denominators are positive. Their ratio is monotone or constant, so its endpoints enclose the entire interval. Check against [33 complete circuit evaluations per input](readout.py).

**Pooled X stays at 0.715761** across that range on the optical source. The measurement is 0.752416 ± 0.017400. This restricted change cannot reach the original two-width cut. The average of the two measured link characterizations gives 0.703886 across the same range. All four individual herald combinations also miss. For 0 ≤ s ≤ 1, optical Y spans 0.49650–0.68441 and Z spans 0.49650–0.71561. Both pooled centres are inside their respective ranges. Separate enclosures do not guarantee simultaneous agreement at one s. The X miss is marginal under the optical model and the widths exclude apparatus uncertainty. This bound applies to the specified dephasing channel. It does not cover coherent rotations, changing acceptance or a different preparation.

## Can one additional interaction explain retention?

[Exposure calculation](exposure.py) · [Previous archive](../README.md#how-long-does-the-connection-last) · [Hermans et al., supplement IV and Table IV](https://arxiv.org/pdf/2110.11373#page=19)

At each matched contact use elapsed slots n and the measured transverse or longitudinal Bloch vector length. The objective state in this reduced model is the accumulated loss L. The detector predicts A exp(−L). Each pulse and axis group has an independently fitted idle envelope with u = n/N and L₀ = uᵖ. The initial storage overhead is absorbed into A. This is a statistical model for ensemble coherence. L is neither dissipated energy nor a literal count of updates.

| Rule | Active loss | Distinguishing assumption |
| --- | --- | --- |
| Equal background | L₀ | Any common maintenance cost already enters the idle curve |
| Local slowing | [u/(1+f)]ᵖ | A common fixed external wait contains fewer local changes |
| Adverse acceleration | [u(1+f)]ᵖ | Reverse the direction of the clock change |
| Cost at each use | L₀ + f n/1000 | Independent phase kicks multiply the surviving transverse component |
| Continuous extra loss | L₀ + f Δt / 4936 μs | The same additional decay per elapsed drive time |
| Redistribution | (1−f)uᵖ + f u | Shift a fraction of accumulated log loss to a term linear in attempts |
| Isotropic cost | L₀ + f n/1000 | Apply that extra attenuation to Z as well |

The transverse rules leave Z unchanged unless explicitly isotropic or a clock change. At this cadence Δt = 4.936 n μs for the variable portion. Extra continuous exposure and a per-use cost are exactly equivalent. The unchanged and slowing controls test an observer whose clock stays external to the driven memory. For p > 1, redistribution predicts less retention for 0 < n < N and more for n > N, at the same characteristic count N. This is a proposed shape constraint. Identifying its f with a fraction of physical work requires an additional mechanism. Ordinary changes in the temporal correlations of phase fluctuations can also change the shape.

Fit a single f in [0,1] per law to four active pulse-protected points at 1, 250, 500 and 750 attempts. Keep it fixed for the eleven later readings, the other pulse choice and both longitudinal controls. The 1,000-slot operational cutoff is excluded from all active training. Late, interleaved, single-axis and pulse-reversed calibrations are adverse checks. Idle envelopes use all idle delays. Prior data and curves were known, making these retrospective transfers.

The 324 packets vary calibration direction, training times, X/Y pooling, errors shared between states at each wait, correlations across waits and resolution. Use 61, 121 and 241 points on each scale and power grid and the same number for f. Refit 768 perturbed calibration sets per packet. Cross-wait correlation 0 or 0.5 changes the perturbation bands. The central objective keeps the same diagonal weights. Signed errors are prediction minus measured value. Report both the central two-width test and disagreement of the 95% calibration band with the target's two-width band. Overlapping bands are not a central pass.

### Early transfer on the pulse-protected X and Y inputs

| Conditional mean absolute error in quoted target widths | 61 points | 121 points | 241 points |
| --- | ---: | ---: | ---: |
| Equal background or fitted slowing | 3.19 | 3.22 | 3.18 |
| Additional independent loss | 2.40 | 2.38 | 2.35 |
| Redistribution | 0.91 | 0.90 | 0.87 |

These [early results](early.json) assume full correlation across state errors at each wait and independent waits. The optimum slowing parameter is zero. On the fine grid redistribution fits f = 0.825 with a wide calibration band [0.367, 1]. At 1,000 attempts it predicts 0.751 against 0.778 ± 0.028. The 3,500-slot centre misses by +2.64 widths even though its calibration band overlaps. At the reduced state-error correlation of 0.5 the mean errors are 4.02, 2.98 and 1.10. Without the protective pulse the fine-grid redistribution error is 1.30 compared with 1.12 for the additive loss. Four late unprotected readings miss even with the calibration band. There is no common winner yet.

[Length sensitivity](length.py) asks how large a length an isotropic Gaussian error on the three measured components can produce. For true length m, component error σ and x = m/σ, the mean is σ√(2/π) exp(−x²/2) + (m+σ²/m) erf(x/√2) with the central limit handled separately. Use the printed width as σ or solve for σ assuming it describes the length standard deviation. Preserve the same latent prediction for each sign, including all earlier errors. This check is conditional on equal component variances, zero component bias and a true signal equal to the existing prediction. The calibration used measured lengths, so this sensitivity can also count some bias twice. Component-level measurements are needed to turn it into a correction.

**The four late unprotected misses are sensitive to the readout.** [Brain's length check](length.json) uses the frozen 241-point redistribution prediction. Noise on three components makes a short vector look longer on average. The table shows predicted minus measured length in each model's widths at the fixed calibration centre.

| Attempts | Original | Printed width per component | Printed width for length |
|---:|---:|---:|---:|
| 3,500 | −2.34 | −1.42 | −0.21 |
| 4,000 | −2.20 | −1.06 | +0.05 |
| 4,500 | −2.10 | −0.83 | +0.21 |
| 5,000 | −2.93 | −2.02 | −0.59 |

Both interpretations reduce the discrepancies. Only the length interpretation brings all four inside two widths. The protected 3,500 point goes the other way, from +2.64 to about +2.72 in both models. Four protected longitudinal centres also remain outside. Preserve the original scores until the component covariance and estimation procedure can be checked. The opposite signs make this a useful test of whether a readout change can explain both pulse protocols together.

## Change time per operation on a different apparatus

[Bradley et al., Fig. 2c and Table 2](https://doi.org/10.1038/s41534-022-00637-w) · [Strong pulse and Fig. S5](https://arxiv.org/pdf/2111.09772#page=16) · [Transfer](duration.py)

The reported weak-pulse equatorial lifetime is 190,000 ± 8,000 attempts at 9 μs per primitive under the stringent charge check. The strong sequence lasts 6.3 μs. Use the predicted scale N/w in A exp[−(n w/N)ᵖ]. Compare per-attempt loss (w = 1), time exposure (0.7), variance of independent phase errors proportional to duration squared (0.49), and microwave exposure alone (0.1/2.8). Use 1 and 3 strong-pulse points for amplitude calibration in separate runs. Use powers 0.9, 1, 1.09 and 1.25, 4,096 perturbations and the six-state 207,000-attempt alternative. The Table 2 replay and the printed 419,000 ± 96,000 strong-pulse lifetime reuse the underlying data.

In the first exponential transfer with one amplitude point, the respective stringent-cut mean absolute errors were 2.65, 1.68, 1.25 and 2.20 reported widths. The squared-duration case still leads with three amplitude points. Pulse strength, possible heating, input state and estimator change. The strong test measures an equatorial length for +X, while Fig. 2c averages six signed input projections. These protocols omit the optical excitation pulse. This is an external check of scaling under repeated operations, not a simultaneous fit to the two devices. The three nested verification thresholds overlap. Model the extra accepted trials either as equally coherent or as completely depolarized using the measured survival fractions. The latter assumes aligned mean components. Both are sensitivity limits.

[D1's completed comparison](cadence.json) gives a useful counterexample. At the strictest charge cut, with three amplitude points, equatorial calibration and power 1.25, elapsed time gives 1.17 widths and squared duration gives 1.25. With the six-state calibration and power 1.09, elapsed time also leads, 1.12 against 1.17. A fixed penalty per attempt performs worse than elapsed time throughout this strict-cut grid. The evidence supports testing how long the operation takes. It cannot yet determine the power of duration or isolate the effect of pulse strength.

## Check the full local record

[Model and exact enumeration](probe.py) · [Previous joint signal](../results.md#a-local-spin-and-a-local-clock-must-be-checked-together)

Let x be a new input after setup, h an unbiased hidden sign, and r a receiver spin with conditional mean x h V. V uses the earlier optical calculation. Two binary local probes have conditional success probabilities p + αk and p + αl. Their errors and the spin error are independent conditional on the hidden variables. Test four pairs (k,l).

* Balanced work (0,0) gives no information.
* Repeated work (h,h) exposes the same sign twice.
* A return (h,−h) preserves the distribution of the total count but the ordered probes can expose opposite signed changes.
* For h positive choose either (1,−1) or (−1,1) uniformly. For h negative use (0,0). All single and pairwise distributions then agree between the two inputs. The spin times both probe signs still has a probability contrast of −2 V α².

Compare exact joint probabilities with four paired seeds per axis, probe baseline and coupling. Each seed has 1,048,576 trials per rule. The total variation estimate has finite-sample bias. Check signed estimates instead. No observation here detects a hidden signal. These are constraints on a candidate's complete accessible readout, including any external clock.

## Check the remaining receiver discrepancy

[Device calculation](device.py) · [Detector score grid](direction.py) · [Joint comparison](joint.py) · [Measured protocol and error budget](https://arxiv.org/pdf/2110.11373#page=23)

The second study keeps Bob's and Charlie's memory depolarization settings d = 0.12 and 0.14. A channel with probabilities (1−3d/4, d/4, d/4, d/4) for I, X, Y, Z reproduces the original isotropic rule. Vary only the distribution among the three nonidentity errors. Nine corner combinations give a bound for any independent mixtures per sign. Scan common weights on triangular grids with 30, 60 and 120 subdivisions. Report survivors and failures at every level. A successful scanned mixture would be an inferred possibility, never an independent calibration.

Combine the six frozen source descriptions with five timing settings and five readout treatments. The timing settings include the original error budget, endpoints of the protocol timing ranges, an average using the normalized Table V decays and an alternative retaining their absolute amplitudes. Use the notebook's 8.8–18.7, 1.1–6.0 and 4.8–9.8 ms ranges. Enforce complete positivity by limiting the transverse factor to (1 + longitudinal factor)/2. Report any adjustment. The absolute version may double count preparation errors. Keep the two-repeat readout fidelities, state-dependent rejections, rounded control and two-width extremes. Charlie's unconditional check uses the first read only. Keep Bob's preparation selection fixed. Missing charge-check correlations limit this comparison.

Use the same joint state for all six signs, pooled axes, four conditional detector labels and the separate 15 ns unconditional sweep. Average unnormalized states before selection. The final job also substitutes the calibrated survival history at each slot 1–999 before that average. It tests equal and three fixed directional error choices on the optical and measured-link sources. No receiver result tunes the memory parameters.

## Input attribution

[Bradley, de Bone, Möller, Baier, Degen, Loenen, Bartling, Markham, Twitchen and Hanson, 4TU ResearchData v3](https://doi.org/10.4121/16887658.v3) supplied [Fig. 2c](data/data_2c.json) and [Fig. S5](data/data_s5.json) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The two JSON files are unchanged members of Shared Data.zip inside the research data archive, whose repository MD5 is `0e1fb4500688659f9dcca3123831e4f3`. The [Hermans et al. v1 archive](https://doi.org/10.4121/16645969.v1) supplied the [four readout and rejection tables](device/) under CC0. Import removes instrument comments and trailing spaces and normalizes line endings. The previous [source manifest](../README.md#inputs) identifies the other 29 tables. All calculations run through the scheduler.
