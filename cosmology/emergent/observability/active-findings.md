# What a pulse revealed about a hidden state and its interaction

**Working results, 25 December 2026 UTC.** [Protocol](inference-forecast.md) · [Predictions](blind-predictions.json) · [Opened keys and measurements](draws.json) · [Scores](reveal_results.json) · [Execution ledger](runs.md)

**A noisy reading on a probed copy identified the preparation and interaction coefficient well enough to predict motion and clock rate in a different simulated experiment.** This result assumes a known family of wave equations, a calibrated current, reproducible copies and high precision in two complex contrasts. The light source, controller and receiver have no demonstrated laboratory realization. Independent human replication is outstanding.

## Who knew what, and when?

Separate Codex sessions wrote the [state](draw_states.py) and [coupling](draw_laws.py) selectors. Each used a separate system random draw in a scheduled job. The instrument had both keys. The [observer](inference.py) received only the current estimate and the real and imaginary parts of two calibrated log contrasts at $1/1024$ and $1/512$ in shuffled trial order. The state and law were constant between copies of a trial. The [scheduler graph](../../../rip_queue/studies/observability-identify.json) gives each observer job the instrument as its only direct parent.

| Event on 25 December | UTC | Evidence |
|---|---|---|
| Protocol publicly posted | 00:29:29 | [GitHub](https://github.com/s0m3body-github/relative-infinity-project/blob/79cb68165a05c2c739a6aeb35304b2207bcdd18b/cosmology/emergent/observability/inference-forecast.md) · [Push receipt](public_inference_push.json) |
| Selectors submitted | 00:30:58 | [Nine assignments](identify_jobs.csv) |
| Observer packet finished | 00:32:27 | Job ccc5c9d81c16462499a4a7f9a6ed2073 |
| Forecasts posted before collecting the selectors | 00:32:40 | [GitHub](https://github.com/s0m3body-github/relative-infinity-project/blob/49a7a421307cc52e373476a0f49bd3257dd1cfb5/cosmology/emergent/observability/blind-predictions.json) · [Push receipt](public_blind_push.json) |
| Withheld target jobs submitted using the keys | 00:33:08 | [Six assignments](reveal_jobs.csv) |
| Scoring finished | 00:37:21 | Job 0478153706684f91ab299d3693a6623c |

The GitHub files were compared byte for byte with their local counterparts. This is procedural blinding within one project. Access to the cluster was not restricted by an outside custodian. Separate programs and AI sessions share assumptions. Both prediction and target use the vector equation. The trials cannot identify an unrestricted dynamical law.

## What was predicted?

Twelve ordinary trials used independent continuous draws of occupation $p$ in [0.25, 0.875], coupling $\lambda$ in [0.18, 0.48] and pulse angle in [0.11, 0.15] rad, with random branch sign. The bounded errors were 0.05% on current and $10^{-9}$ per final contrast quadrature. The maximum measured absolute slope bias before adding noise was below $5.96\times10^{-7}$ versus a $2\times10^{-5}$ budget.

* All twelve branches were correct and the conditional intervals covered both parameters on every ordinary trial. Maximum absolute errors were below 0.00004266 in occupation and 0.00014121 in coupling. Maximum interval widths were below 0.002623 and 0.006533.
* The estimator abstained on trial 7 (weak coupling), 10 (zero coupling) and 13 (empty second component). These controls were ineligible for a claimed prediction. A blank signal from the common rotation cannot distinguish these causes reliably.

The withheld intervention removed the directional pulse, applied a new negative mass gradient and measured both centroid and central phase rate at time 1. Arm A reused the original preparation. In arm B the preparer multiplied the hidden difference port by $-i$ without disclosing its value. This makes the occupation $1/2+h$ and tests sensitivity to the sign of the recovered phase. Position and rate are contrasts against an unmodified empty-component calibration. They are in wave-model units. The observer used Fourier evolution. The [scorer](reveal.py) used a separate characteristic method with the true inputs.

| Maximum absolute forecast error including refinement allowance, rounded up | Arm A | Arm B | Allowed |
|---|---:|---:|---:|
| Centroid | $2.644\times10^{-7}$ | $3.108\times10^{-7}$ | $2\times10^{-6}$ |
| Normalized phase rate | $1.878\times10^{-7}$ | $1.555\times10^{-7}$ | $4\times10^{-6}$ |

For example, the arm B centroid forecast for trial 0 was −0.000811116. The opened characteristic target was −0.000811421. The provisional fixed-coupling forecast for the same preparation was −0.000886242.

**All 48 correlated target readings passed on 12 trials.** Substituting $\lambda=1/3$ with the same inferred states passed nine and missed 39 under the comparison's numerical margins. This fixed coefficient is one specific baseline. The strict convergence check applies to the actual forecasts. The fixed-coefficient diagnostic uses their margins. A zero contrast failed on at least one channel in all twelve A trials and nine B trials. Arm B just met the registered discrimination criterion. Some successful predictions are therefore compatible with very little signal. The refinement allowances do not certify a continuum error bound.

## Precision is part of the result

The [retrospective audit](robustness.md) holds each noiseless simulated response fixed and allows every error in the specified current and contrast boxes. At $10^{-9}$ the worst point errors over these boxes are at most 0.000150 and 0.000436 for the twelve occupations and couplings. At $10^{-6}$ **none of the twelve** retains the guarantee on both parameter tolerances. The worst errors reach about 0.164 and 0.390. This does not imply failure on every noise realization. The limiting trial is 12. The common per-quadrature ceiling is about $2.012\times10^{-8}$ for these point tolerances, signs, current error and estimator. It is not a bound for other estimators, trial populations or prediction errors. [Precision job](precision.json)

## An obstruction for every decoder

The [next protocol](ambiguity-forecast.md) fixed three pairs after the precision audit. The [public record](public_ambiguity_push.json) is at 00:46:54 UTC. The study entered the queue at 00:47:54 and finished at 00:49:17. These were designed comparisons, separate from the blinded draws. Use the same two-time receiver, $b=0.115$ rad, known current and positive branch. Each task restricts the possible inputs to one specified pair. Assume other trials cannot provide the missing label.

All numerical entries in this table are in **millionths** of the relevant model quantity. Column two gives the largest absolute difference over the four measured quadratures. Columns three and four are signed position differences, second input minus first. The last column subtracts the numerical allowance from the absolute arm B difference before halving, rounded down.

| What differs | Largest pulse gap | Arm A | Arm B | Arm B minimax lower estimate |
|---|---:|---:|---:|---:|
| Both state and coupling | 1.201355 | −2.71978 | +67.12230 | 33.56088 |
| Coupling alone | 1.659518 | −2.19852 | −27.65523 | 13.82743 |
| State alone | 1.073642 | −2.18818 | −4.09600 | 2.04788 |

With one millionth absolute error per observed quadrature, the midpoint of each pair's pulse records is feasible for both inputs. With two millionths allowed on position, any single prediction must cover a separation of at most four millionths. All three arm A pairs meet this condition. All three arm B pairs violate it, including after the registered numerical margins. The [returned values](ambiguity_results.json) include the actual common records and both signs of the discrepancies. The entire statement is conditional on the tested numerical accuracy.

**For each two-input task the additional fixed-length information cost is zero bits in A and one bit in B in the worst case.** One bit identifies the correct member. The midpoint example rules out zero for any decoder restricted to these data. At $10^{-9}$ instrument error the records are disjoint in each pair, so the extra label is unnecessary for either arm. No claim follows that a single bit covers the continuous family.

The smallest margin occurs for $p=0.260$ and $0.268$ with the same $\lambda=0.19$. Even knowing the law leaves an ambiguity. Conversely, $p=0.26$ with $\lambda=0.260$ or $0.272$ leaves an ambiguity even knowing the preparation. Holding the leading response modulus fixed while changing both produces the largest split of these three examples. The extra information becomes valuable because of what the preparer does **after** the observer's reading, on a fresh copy.

## Threshold and intervention cost

The [independent derivation](resolution-review.md) confirms the proposed gap for all $2M$ preparations, $d_M=\sqrt{M-1}/M^2$. The leading time factor is $1/d_M$, or $64/\sqrt7$ for sixteen states. The [finite test](threshold_results.json) brackets time and angle separately at 98% and 102% of the leading threshold, for both signs and $M=4,8,16$. All twelve lower settings had overlapping error boxes. All twelve upper settings separated every pair. Zero and a first nonzero occupation were closest. Including the numerical margins the largest relative departure of the noise ceiling from its leading estimate was below 0.229%.

For sixteen states and $\epsilon=10^{-6}$, both signs failed full identification at $t=0.000202033$ and passed at $0.000210279$ with angle magnitude $\pi/24$. At time $1/256$ both signs failed at angle magnitude 0.00669332 rad and passed at 0.00696651 rad. Values are rounded. These pairs of samples do not locate the first crossing exactly.

At time $1/256$ the backwards cone of the centre lies inside a pulse that is flat to $|x|=1/256$ and tapers to zero at $2/256$. Replacing a uniform rotation by this pulse left the computed contrasts identical on both grids for all sixteen states. Including the mesh margin, the localized pulse used less than **0.430% of the integrated squared change** and **0.490% of the absolute system work** of the uniform pulse. At unit occupation the signed system work was −0.113523 versus −0.000556261. The wave released energy in both cases. The narrower pulse requires finer spatial control and may impart momentum. No corresponding saving in wall-plug energy, reset work or total experimental cost has been demonstrated.

[Derivation of the cost bound and the role of finite propagation](intervention.md) · [Physical alternatives and criteria for changing the theory](alternatives.md) · [Outstanding field-energy accounting](energy-findings.md)

## Reproduction within the project

Read the frozen packets and the returned records first. The original draws and noisy readings are archived. Running the selection jobs again makes a different experiment. The deterministic observer maps each archived sensor row through `inference.forecast`. The five score jobs use `reveal.run` on those original draws and the published predictions. The [ledger](runs.md) identifies the pinned revisions and receipt IDs for the queue. A fresh prospective replication needs new draws, a fresh prediction lock before opening and independent implementation. All failed earlier forecasts and unsettled energy checks remain in the [research report](README.md).
