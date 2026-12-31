# Fixed-law transfer, link pitch, torque order and the 100 eV ratio

30–31 December 2026 UTC. [New binaries](../../synthesis/relativity/individual/binaries/README.md) · [Link pitch](../../synthesis/consolidation/world/reaction/source/isotropy/pitch.md) · [Torque result](#does-the-unassigned-source-torque-vanish-under-refinement) · [Frozen forecast](../../synthesis/consolidation/world/reaction/source/isotropy/order.py) · [100 eV reducer](../../rip_queue/ladder_100.py) · [Memory and feedback](#memory-and-feedback)

**31 December update.** All 26 torque jobs are complete. The [finest mesh](../../synthesis/consolidation/world/reaction/source/isotropy/order_finest_results.json) separates the full rule from the mean rule. The [hydrogen comparison](#does-a-larger-hydrogen-target-move-the-100-ev-ratio) gives the archived ratios and the larger targets to check. The table records the state of each study at collection.

~~~sh
python3 -S -m rip_queue.client studies 7a789ffaec16489c878a4a53009fc918 --json
python3 -S -m rip_queue.client studies 266a8657ff5b4b70a517693c6ae010ed --json
python3 -S -m rip_queue.client fetch REDUCTION_ID
~~~

| Study | Pin | Study or job ID | State at handoff |
|---|---|---|---|
| world-binary-transfer | c06159ff4132ab3c92340e55c0fef27cfb18ffea | 7ef898f0aad146f281b5efa5203651e7, job 37c603c0d298495db0c7cf037956250a | Completed, diagnostic, archived |
| world-pitch | c06159ff4132ab3c92340e55c0fef27cfb18ffea | 6a1376845ca84f5c8b8334784e3f2e0b, reduction 00658073f0034e00a0e1890bb5c13b2c | 16 completed, archived |
| world-pitch-magic | a0648b182c2b9c0c991a4e7f4ea697cd88282685 | bcb4fd31d51a47a4b6d52a3b6510f098, reduction 8131065b131147ebaa1d3a2bc0a14357 | 4 completed, archived |
| hydrogen-ladder100-ratio, radial 46 | c06159ff4132ab3c92340e55c0fef27cfb18ffea | f01166f7cc1f47dd9bdef4c1f530a825 | Completed, archived |
| hydrogen-ladder100-ratio, angular 46 | c06159ff4132ab3c92340e55c0fef27cfb18ffea | 514c2bd9b5794576855cf05febd6ce91 | Completed, archived |
| world-pitch-positive | d2eb87bb6ab9feac89868c4622b4e9bb95da4b1b | f2bf308cad524612bc921906a94988d2, reduction 8f054bdda468472d98ba66638f02285a | 11 completed, archived |
| world-pitch-positive, first attempt | 3ac9f73ba5756a134df2fba0c13c01606a994a69 | 7645e5d758e748ef941928fca8bbf4d1 | 10 failed. The evidence held a NumPy boolean |
| world-torque-order | c06159ff4132ab3c92340e55c0fef27cfb18ffea | 7a789ffaec16489c878a4a53009fc918 | 26 jobs, completed and collected. Forecast met for the full rule, missed for the mean rule |
| hydrogen-ladder100 | c06159ff4132ab3c92340e55c0fef27cfb18ffea | 266a8657ff5b4b70a517693c6ae010ed | 88 jobs, running. Stage `ratio` scores both targets |

The two 46-orbital reductions used the 86 waves submitted at `b80572d553db643b358a1e52454246c21770800e`. Their job IDs are in [the suspension record](suspension-experiments.json) under `waves-cosmos`. All 86 had completed and had never been reduced to this ratio.

## Does a larger hydrogen target move the 100 eV ratio?

**No. Four targets from 34 to 46 orbitals stay between 16.70 and 16.82 at 45° and between 16.81 and 17.04 at 60°.** The measurement is 14.5 ± 0.8 and 14.8 ± 0.8. Every one of these targets is inside three quoted errors and outside two.

| Target | 45° | In quoted errors | 60° | In quoted errors |
|---|---:|---:|---:|---:|
| 24 nominal, registered | 16.921 | +3.03 | 17.458 | +3.32 |
| 34 seeded | 16.703 | +2.75 | 17.042 | +2.80 |
| 46 radial, 13/12/11/10 | 16.822 | +2.90 | 16.807 | +2.51 |
| 46 angular, 10/9/8/7/6/6 | 16.744 | +2.80 | 16.955 | +2.69 |
| Published reference | 16.1 | +2.00 | 15.0 | +0.25 |

At 30° the two 46-orbital values are 10.638 and 10.452 against 11.4 ± 0.7. The largest flux defect is 1.5 × 10⁻¹¹. The registered 24-orbital case and its verdict are unchanged. The series is not nested, so the plateau is evidence against a truncation explanation and no bound on omitted channels. The remaining gap to the published reference at 60° is about 1.8. Compare the reference calculation's own target and its treatment of the continuum before another basis increase. [Radial](../../quantum/electron_current/collision_light/response/ratio100-radial46.json) · [Angular](../../quantum/electron_current/collision_light/response/ratio100-angular46.json)

The running ladder adds g states to the radial target (13/12/11/10/6, 52 orbitals) and two i states to the angular target (10/9/8/7/6/6/2, 51 orbitals). Each contains one 46-orbital target. If both stay near 16.8, treat basis size as excluded for this discrepancy.

## Does the fixed orbital law carry to binaries we never used?

**Yes for all seven readings of six systems, for prompt and stored emission alike.** Masses come from the periastron advance and Einstein delay alone. Nothing was adjusted. The B1913 regression reproduces the archived stored value exactly and the reference to 10⁻¹⁰ fs/s. The kernel also reproduces the two printed GR values to 4 × 10⁻¹⁷ and 2 × 10⁻¹⁷.

| Binary | Intrinsic derivative | Prompt minus observed, in errors | Stored minus prompt, in errors |
|---|---:|---:|---:|
| J1756−2251 | −2.34 (+0.09, −0.06) × 10⁻¹³ | +1.91 | 0.00002 |
| J1141−6545 | −4.01 ± 0.25 × 10⁻¹³ | +0.59 | 0.00001 |
| B2127+11C | −3.95 ± 0.13 × 10⁻¹² | +0.07 | 0.0067 |
| J1946+2052, two distances | −1828.8 and −1828.4 ± 1.6 fs/s | +0.05 and −0.20 | 0.0003 |
| J1913+1102, conditional | −4.8 ± 0.4 × 10⁻¹³ | +0.49 | 0.000003 |
| J1829+2456, conditional | −4.4 ± 1.2 × 10⁻¹⁴ | +1.70 | 0.0000004 |

This is a retrospective transfer. The values were public, so it is a candidate for level 3 and makes no level 4 claim. The transcription was automated and needs a human check. J1913 has no printed kinematic term. For J1829 the authors report a discrepancy above three errors, while our subtraction of their printed kinematic total gives 1.7. That difference is unresolved. Keep J1829 as conditional.

**No measured binary can separate stored from prompt emission.** The most sensitive is B2127+11C, where the two laws differ by 0.0067 quoted errors. Its error would have to shrink about 300 times. Storage stays a distinct prediction that timing cannot test today. [Inputs](../../synthesis/relativity/individual/binaries/inputs.json) · [Returned evidence](../../synthesis/relativity/individual/binaries/results.json)

## How fine must a link rule be?

**Every tested rule lags at second order in pitch over wavelength, in all directions equally.** The 574-link rule improves the directional error from fourth to sixth order. It leaves the mean lag in place, and that lag sets every bound.

| Rule, continuous time | Mean lag coefficient | Directional order | Pitch allowed by gravitational waves | Pitch allowed if light shares the rule |
|---|---:|---:|---:|---:|
| old, 62 links | −0.061 | 4 | 49 µm | 8.2 × 10⁻²⁸ m |
| full, 574 links | −0.152 | 6 | 31 µm | 5.2 × 10⁻²⁸ m |
| mean, 574 links | −0.153 | 4 | 31 µm | 5.2 × 10⁻²⁸ m |

The gravitational column uses the published 90% bound on quartic dispersion from the third transient catalogue. It applies to this field directly. The light column uses the published quadratic photon limit from GRB 221009A and assumes light propagates on the same rule. It corresponds to 3 to 8 × 10⁷ Planck lengths. The rotating resonators allow 7 × 10⁻¹¹ m for the fourth-order rules and 1.1 × 10⁻⁹ m for the sixth-order rule, some seventeen orders weaker than the photon delay.

A time step of 1.21 (old) or 1.91 (full, mean) pitches cancels the mean lag. **None is stable.** The largest stable steps are 1.04, 1.63 and 1.53 pitches. If the lag were cancelled, the light bound would relax to about 1.3 × 10⁻²³ m by our rescaling of the published delay, which is an estimate and no published limit. [Limits and quotes](../../synthesis/consolidation/world/reaction/source/isotropy/pitch_limits.json) · [Rules at their steps](../../synthesis/consolidation/world/reaction/source/isotropy/pitch_results.json) · [Cancelling step](../../synthesis/consolidation/world/reaction/source/isotropy/pitch_magic_results.json)

### Is the lag avoidable with positive links?

**In continuous time, no. With a stable explicit step, no rule within five pitches avoids it.** Write the operator as a sum of nonnegative link weights times one minus the cosine of the phase across each link. Normalize the wave speed. The direction-averaged frequency is then k(1 − M₄k²/240 + k²/(24a²)), where M₄ is the weighted sum of fourth powers of the link lengths and 1/a is the step in pitches. Every link is at least one pitch long, so M₄ ≥ 6 and the continuous lag coefficient is at most −1/40. Equality needs the six nearest links alone.

A stable step can cancel the lag exactly when M₄ times the largest symbol is at most 40. A linear programme over every cubic link orbit inside a cube of half-width 1 to 5 minimized that product, with and without an isotropic fourth moment.

| Half-width | Orbits | Smallest product | Lag at the largest stable step |
|---:|---:|---:|---:|
| 1 | 3 | 48.10 | −0.0084 |
| 2 | 9 | 44.42 | −0.0136 |
| 3 | 19 | 44.07 | −0.0220 |
| 4 | 34 | 43.99 | −0.0408 |
| 5 | 55 | 43.90 | −0.0403 |

The six-link control returns 72 exactly. The values approach 43.82, which is 36 times the maximum of 1 − sin(x)/x for a single thin shell of links. No counterexample appeared. This is a numerical search on a 96-point wedge of the zone and no proof that the infimum is 43.82. The isotropic half-width-1 row is flagged because its single admissible fourth moment fell between scan values.

The smallest lag found, 0.0084, belongs to the 26 nearest links at a step of exactly one pitch. If light used that rule the photon delay would still require a pitch below about 2.2 × 10⁻²⁷ m. So a positive, explicit, single-field link rule for light cannot hide a pitch much above 10⁸ Planck lengths. Escaping needs negative weights, an implicit or multi-field update, or a rule that is not a sum over fixed links. This parallels the [one-dimensional obstruction](../../gravity/material_universality/exchange_clock/capacity/lorentz.md). [Search](../../synthesis/consolidation/world/reaction/source/isotropy/positive.py) · [Results](../../synthesis/consolidation/world/reaction/source/isotropy/positive_results.json)

The [proposed proof](../publication/drafts/positive-links/README.md) addresses the infimum and the lower bound on mean lag. The [independent calculation within the project](../../synthesis/consolidation/world/reaction/source/isotropy/bound_results.json) and [search for counterexamples](../../synthesis/consolidation/world/reaction/source/isotropy/attack_results.json) check finite cases. Independent mathematical review remains open. A short-range force test could constrain the same pitch through a separate observable.

## Does the unassigned source torque vanish under refinement?

The [forecast](../../synthesis/consolidation/world/reaction/source/isotropy/order.py) called for the part of the peak angular impulse that reverses with the kick to decrease at fifth order or faster as the grid was refined beyond 512. The [instrument](../../synthesis/consolidation/world/reaction/source/isotropy/higher.md) integrates the extra torque and reports the peak in units of MΩ per unit kick. The 26 jobs completed without flags. The two reductions cover [meshes through 768](../../synthesis/consolidation/world/reaction/source/isotropy/order_results.json) (`372044979c0a48d09cc10e410c982059`) and [through 1024](../../synthesis/consolidation/world/reaction/source/isotropy/order_finest_results.json) (`36f8e9f3e38a481ea22a8dc7cd29f20d`).

| Extended eight-site measurement | Series meeting the forecast | Observed order from 512 to 1024 | Peak magnitude at 1024 |
|---|---:|---:|---:|
| Full rule | 16 of 16 | 5.35 to 7.1 | 3 × 10⁻¹¹ to 1 × 10⁻⁹ |
| Mean rule | 0 of 16 | 3.9 to 4.1 | 2 to 8 × 10⁻⁹ |

At radius 1/16 the first 640 meshes gave 6.06 × 10⁻¹⁰ for the sphere and 2.93 × 10⁻¹⁰ for the product, orders 6.0 and 6.5 from 512. One full-rule product series changes sign between 512 and 1024, which affects the fitted order of 5.4. No series levelled off over the tested meshes. This favours a finite-grid explanation for the measured residual. The [earlier rotation measurements](../../synthesis/consolidation/world/reaction/source/isotropy/findings.md) used different definitions and remain separate controls.

## Memory and feedback

In the [network simulation](../../foundations/agency/aspect/index/edge_results.json), two copies can diverge after one event is reversed. We also asked whether the network retained a pattern it had received. Across 79 settings the two effects coexisted in a narrow region that shifted with noise. The [earlier study](../../foundations/agency/aspect/index/carry_results.json) showed why counting returns alone can mislead. A network can respond repeatedly to a changed event while retaining little about the input. The [interpretation](../../foundations/agency/aspect/index/README.md) remains a hypothesis.

## An index calibrated on known systems

[Protocol and anchors](../../foundations/agency/aspect/index/README.md) · [Toy study](../../foundations/agency/aspect/index/toy.py) · [Results](../../foundations/agency/aspect/index/toy_results.json)

The author fixed the anchors on 30 December 2026: awake human brain 1 as a scale, empty vacuum 0, a deterministic processor at most a small tolerance. No value is imposed elsewhere. A language model with a quantum sampler stays undecided and is read off after the fit.

Study `agency-index-toy`, pin `79c81c889e8d4780fae13023192bbb976b9eeaf0`, ID `859fd11c1f0b4fa3bc56a03964f26b58`, reduction `42e0db78a91143b2bc216f4b70ffa884`. All 19 jobs completed. Each job flips one open outcome in a 256-unit threshold network and follows its use, spread, return to its origin and lasting coarse effect, over 400 trials and six networks.

| Candidate | Vacuum with fluctuations | Noiseless loop | Forward wiring only | Outcome |
|---|---:|---:|---:|---|
| Source alone | 1.04 | 0 | 0.48 | Rejected by the vacuum anchor |
| Source × spread | 0 | 0 | 0.0064 | Meets both anchors, counts forward wiring |
| Source × return | 0 | 0 | 0 | Meets both anchors |
| Source × return × lasting change | 0 | 0 | 0 | Meets both anchors |

Values are relative to each candidate's best noisy loop. That unit is a toy stand-in and no estimate for a brain. The 10⁻³ tolerance is our choice. Both surviving candidates peak where the recurrent drive and the noise are comparable, at gain 0.75 to 1. They fall toward zero when noise dominates, since outcomes are used and never return, and when the loop dominates, since outcomes are rarely used. A stored tape gives the same trajectories and scores zero by definition. One network family at one size supports these statements.

The anchors cannot choose between the two survivors. The proposed graded points can: anaesthesia and dreamless sleep in the same brain, the cerebellum and the macaque. A literature transcription of perturbational complexity by brain state, single-spike amplification in cortex, cell and synapse counts, release probability and logic error rates was requested for the substrate estimates. Next: confirm the graded points with the author, then estimate the three factors for cortex awake and anaesthetized, cerebellum and logic hardware from those published numbers.

**Length-weighted loops.** The author then refined the quantity: count calculation loops that contain an open outcome, weighted by their length, so that the vacuum's many short loops earn nothing. He accepted anaesthesia and dreamless sleep as calibration points. Study `agency-index-loops`, pin `5ef769fa8e7866f0a423ab8248a8a02ede4b3ee4`, ID `7c652dc793144db9a7cf579b063f3b87`, 18 jobs, completed. It measures the first-return length and breadth of one flipped outcome in self, pair, ring, forward and recurrent wiring. The ring only passes a difference on and is the adverse control for length without calculation. The [published brain-state values](../../foundations/agency/aspect/index/calibration.json) are archived as ordered constraints.

~~~sh
python3 -S -m rip_queue.client studies 7c652dc793144db9a7cf579b063f3b87 --json
~~~

**Collected.** Reduction `f5db8870df80422dba5bd778d2e522af`, all 18 jobs completed. Values are relative to the best noisy recurrent network.

| Weight on a returning loop | Self and pair loops | Noiseless loop | Forward wiring | Passing ring |
|---|---:|---:|---:|---:|
| None, any return | 0.21 | 0 | 0 | 0.05 |
| Its length | 0.028 | 0 | 0 | 0.10 |
| Its length beyond four links | 0 | 0 | 0 | 0.11 |
| Its length times the units it passed through | 0.0003 | 0 | 0 | 0.02 |

Counting returns without weight fails the vacuum anchor. A weight proportional to length still leaves short loops 3% of the unit. The real vacuum has vastly more short loops than this toy, so any positive weight on a short loop would let the vacuum win by count. The weight must vanish below a minimum length, or the index must not add over separate loops. A ring that only passes a difference around scores 2% to 11%. Length alone credits transport. Breadth reduces that and does not remove it. What makes a step a calculation is still undefined. [Results](../../foundations/agency/aspect/index/loops_results.json)

Next: collect it, then build a modular network in which the drug analogue cuts only the coupling between modules, and check that the length-weighted candidate falls there, stays high for the dreaming analogue and gives a large forward-wired module little weight.

**Brain-state analogues.** Study `agency-index-modules`, pin `5c86358ae18351ede32bca2b5abb60261352ee22`, ID `ca1e7871dd3f474a90da4eabf04d1228`, reduction `e0b20a975bf347938a48de2686177e91`, 11 jobs completed. Eight modules of 64 units. The drug analogue scales only the links between modules. The dreaming analogue removes the external drive. The cerebellum analogue is a forward appendage of 1,024 units that receives from the core and projects back. The unit is the intact driven network with the appendage. The three thresholds are ours: fall to a quarter or less, keep 80% without input, and stay within 0.8 to 1.25 when the appendage is absent.

| Candidate, per unit | Links fully cut, relative to intact | No input, relative to input | Without appendage | All three |
|---|---:|---:|---:|---|
| Length beyond four links | 0.62 | 1.02 | 0.87 | No, barely falls when cut |
| Length × units passed | 0.10 | 1.02 | 0.30 | No, depends on the appendage |
| Length beyond four × further modules reached | 0 | 1.02 | 0.76 | No, just outside our band |

Summed over units, every candidate gives the network without the appendage 0.10 to 0.29 of the unit and fails that constraint clearly. **No tested form meets all three constraints.** Length counted in links barely notices the cut, since a loop inside one module is as long as one across modules. Extent is needed. Every form that rewards extent also credits a forward structure that sits on a return path. A cut to 10% coupling keeps about half of the value, so the fall is gradual. Removing the external drive changes nothing. The author fixed the unit as the average human and asked for life-cycle, disease and surgery observations. Three literature transcriptions are out: development and ageing, lesions and operations, and body loops with anaesthesia of single cells. [Results](../../foundations/agency/aspect/index/modules_results.json)

Open alternatives to carry next: count molecular steps inside each cell along a loop, weight re-entry at each stage above relay length, and let convergence average an open outcome away. Score them against all returned observations together.

**Lesions and the dreaming anchor.** Study `agency-index-lesions`, pin `1b9053c798e761763d7b76e967230f5ce95fb572`, ID `17488cd407ed49699e2c90d0cb896d59`. Collect with `python3 -S -m rip_queue.client studies 17488cd407ed49699e2c90d0cb896d59 --json`; the reduction is the job in stage `constraints`. One network of two hemispheres and a hub receives a hemisphere removal, callosal cut, hub lesion, low gain and seizure drive. Clinical readings require the first two to preserve the value and the last three to abolish it. Archived transcriptions: [lesions and operations](../../foundations/agency/aspect/index/lesions.json), [development and ageing](../../foundations/agency/aspect/index/lifecycle.json). A third on body loops and anaesthesia of single cells is still out. The author fixed dreaming at no more than about 0.1, against the published complexity of 0.48. The earlier "survives without input" constraint is withdrawn. Every tested form gave 1.02 there and now fails the dreaming anchor.

**Lesions collected.** Reduction `5ac3c38bd55d4004a2b998411bacef96`, 12 jobs completed. Values per unit, relative to the intact network.

| Lesion | Clinical reading | Length beyond four links | Length beyond four × further modules | Late returns × further modules |
|---|---|---:|---:|---:|
| One hemisphere removed | Preserved | 1.22 | 0.61 | 0.39 |
| Callosal links cut | Preserved | 1.09 | 1.08 | 0.97 |
| Hub removed | Abolished or impaired | 1.18 | 1.01 | 0.76 |
| All gains × 0.5 | | 2.31 | 2.30 | 0.64 |
| All gains × 0.25 | | 0.054 | 0.048 | 0.001 |
| All gains × 0.1 | Abolished | 0 | 0 | 0 |
| Common drive × 1 | | 1.07 | 1.07 | 0.49 |
| Common drive × 3 | Abolished | 0.002 | 0.002 | 0.0001 |

Hemisphere removal and the callosal cut preserve the per-unit value. A strong common drive removes it, since the drive fixes every outcome. Lower gain removes it between 0.5 and 0.25, a sharp loss with the noise unchanged. **Removing the hub as a relay does not remove the value. No form meets all five readings.** In this model a thalamic or brainstem lesion can only act by lowering cortical gain. The archived observations fit that: paramedian thalamic impairment is mostly transient and central lateral stimulation restores arousal under anaesthesia. The author's rule that the indeterminacy never sleeps is now protocol: no candidate may explain a state by changing the noise. Summed forms give the single hemisphere 0.22 to 0.68. Anaesthetics also stop organisms without nervous systems within a tenfold concentration range (Kelz and Mashour 2019), so the drug acts on cells as well as on links. [Results](../../foundations/agency/aspect/index/lesions_results.json) · [Body loops and cells](../../foundations/agency/aspect/index/body.json)

Next: add a slow memory store and an action-sensation loop, weight loops by duration, and test waking, dreaming, lucid dreaming, low gain and amnesia against the anchors. A transcription of REM physiology is out.

**Waking and dreaming.** Study `agency-index-states`, pin `9c99d8e723b59551c6a30f95cb74fab2e65c1768`, ID `b6c1258c12ef4c45a4df60cd5c58368b`, 20 states and one reduction. Collect with `python3 -S -m rip_queue.client studies b6c1258c12ef4c45a4df60cd5c58368b --json`; the reduction is the job in stage `anchors`. The core gains a slow store with a write gate and a delayed path from its last module to its first. Dreaming closes both. Anchors: awake 1, dreaming at most 0.1, low gain no higher. Memory-only and world-only states are read off the fit. Core gains 0.4 to 1 test whether a difference must die out in the core for the slow paths to matter.

**Waking and dreaming collected.** Reduction `a7d45748078341c689a3ccd57f3b8bff`, 21 jobs completed. Duration-weighted returns over 512 steps, relative to waking at the same core gain. The noise is identical in every state.

| Core gain | Dreaming | Memory loop only | World loop only | All couplings × 0.25 | Core differences still alive at the end, dreaming |
|---|---:|---:|---:|---:|---:|
| 0.4 | 0.015 | 0.81 | 0.21 | 0.002 | 0.6% |
| 0.5 | 0.31 | 0.91 | 0.42 | 0.002 | 19% |
| 0.6 | 0.44 | 0.91 | 0.55 | 0.003 | 21% |
| 1 | 0.64 | 1.03 | 0.71 | 0.013 | 19% |

Duration weighting puts low gain at 0.2% to 1.3% and dreaming between 0.015 and 0.64. The dreaming value is set by whether the core alone can keep a difference alive. The author's range of 0.1 to 0.6 corresponds to core gains from just below 0.5 to about 0.9. Within a state the outcome is all or nothing: a flipped outcome dies within 32 steps or persists to the end, with equal fractions at 32, 128 and 511 steps. The mean is the fraction of outcomes that win. First-return length fails here. It ranks low gain above waking, up to 19.6 times. The author widened dreaming to a range after this study was scored against 0.1, so the `meets_anchors` flags in the archive use the old threshold. Readings off the fit, not anchors: memory alone carries 0.8 to 1.0 and the world loop alone 0.2 to 0.7. People who cannot form new memories are conscious, so the low world-only reading at small gain is a possible conflict. Toy limits: the store never forgets a difference, and the world path only transports it. [Results](../../foundations/agency/aspect/index/states_results.json) · [Dreaming physiology](../../foundations/agency/aspect/index/dreaming.json)

Next: give the store a finite lifetime and a recall gate, grade dreams by frontal re-entry, report the distribution over moments, and place development and ageing on the same axis using the archived synapse, myelin and fibre-length curves.

**Graded states and the life cycle.** Both at pin `ae3fea26e761cca6a2d8dd76a90e8c6ef940c57b`.

| Study | ID | Jobs | Reduction |
|---|---|---:|---|
| `agency-index-graded` | `2eaa9a59917246db895c8c748f50851c` | 32 + 1 | Its own `compare` job fails by our error: it expects a state missing from the grid. Use run `e4b4051f841a48e49e393f944d1ae1d8`, recipe `agency-index-graded-compare` at `3249dfb33f3cabf27af27b6f62761d6dd12ccdf1`, which reads the same 32 runs. |
| `agency-index-life` | `572ea8619cee4c17add5fe79522435ef` | 168 + 1 | Job in stage `ages` |

The graded study adds frontal deactivation, a lucid state, amnesia, sedation and a doubled transport delay as an adverse control. Each state also receives a strong pulse, and the phrase count of the response is compared with the published complexity, which stays high in dreaming. The life study varies synapse number, long-range fibres and a factor on every coupling. It places childhood, age 80 and dementia on that grid from the archived anatomy and compares the dose at which the index collapses with sevoflurane requirements: 1.45% at 76 against 2.6% at 25, and Mapleson's 6% per decade. The dose law and the placement are our assumptions.

**Publication.** The author asked on 30 December 2026 to keep GitHub updated. Working selection `3249dfb33f3cabf27af27b6f62761d6dd12ccdf1` reached public main at [b6f85944](https://github.com/s0m3body-github/relative-infinity-project/commit/b6f8594433944723f8d6e8f8738fb73e0a656aa1). All 78 changed files matched anonymous readback. The [GitHub structure check](https://github.com/s0m3body-github/relative-infinity-project/actions/runs/52859590869) passed. The public continuity README carries the dated paragraph without the private collection section. `ladder_100.py` reads `results/measured.csv`, which the public tree lacks.

**Outside review of the index, 31 December 2026.** A reader of public b6f85944 raised six points. Accepted: the anchors moved twice during scoring, so they are now frozen as [fit-2](../../foundations/agency/aspect/index/anchors-fit-2.json) and earlier scores are exploratory. The index has not been shown to predict anything the published perturbational complexity does not on cases with ground truth, and the protocol now says so. The complexity ladder of Casarotto 2016 and the within-dream communication of Konkoly 2021 (verified in PubMed, PMID 33607035) enter as ordered observations. The weather case is declared undecided before scoring. The author's dreaming anchor stays as his premise, marked as the weakest. The author set weather aside on 31 December: expected almost 0, not fixed, not the focus.

**Size and arms.** Study `agency-index-scale`, pin `6092279ce805e70f14482f9ea8e3d1d1628dd6a2`, ID `aa3280b960854538afe535118acc481e`, 22 networks and one reduction in stage `scaling`. Exploratory, outside fit-2. Networks from 64 to 2,048 units at fixed inputs per unit, awake and at a quarter of the coupling. An arm layout puts two thirds of the units in eight arm modules linked to a four-module centre at five coupling strengths. It reports the size exponent per outcome and summed, and whether outcomes arising in an arm return through the centre. A transcription of neuron counts across species, complexity in animals, anaesthetic potency across species and octopus anatomy, sleep and anaesthesia is out.

**Second outside review, 31 December 2026.** Accepted in full. The complexity ladder is split into rows with behavioural ground truth and rows that rest on delayed report (REM, ketamine). The fit-2 file gains a constraint derived before scoring: the unconscious brain below 0.1 of waking, about five times sharper than the published complexity. Serial awakenings (Siclari 2013, 2017) enter as a within-stage ordered observation. Priority moves to pinning the dreaming value with graded many-subject data. A transcription of rated dream scales by stage is out. The minimally conscious median of 0.40 (0.27 to 0.55) and the delayed-report labelling of REM and ketamine are confirmed from Casarotto's Methods and Table 1 by our transcription and by the reviewer.

**Graded states collected.** Corrected reduction `e4b4051f841a48e49e393f944d1ae1d8`, 32 runs. Exploratory, designed before the fit-2 freeze. Ranges are over core gains 0.45 to 0.8, relative to waking.

| State | Loop index | Evoked complexity |
|---|---:|---:|
| Dream, frontal module quiet | 0.04 to 0.45 | 0.66 to 0.92 |
| Dream, frontal module active | 0.15 to 0.51 | 0.84 to 1.00 |
| Lucid dream, memory write on | 0.91 to 0.95 | 0.97 to 1.00 |
| No memory write, world loop on | 0.31 to 0.56 | 0.90 to 1.00 |
| Half coupling | 0.06 to 0.41 | 0.21 to 0.49 |
| Quarter coupling | 0.002 to 0.004 | 0.11 to 0.16 |
| Awake, world delay doubled | 0.94 to 1.00 | 0.95 to 0.99 |

In one model the evoked complexity stays near waking in a dream while the loop index falls. The published complexity gives 0.48 against 0.53, a ratio of 0.91. Quarter coupling lies below 0.1 as the derived constraint requires. Doubling a pure transport delay does not raise the index. The index separates lucid from ordinary dreams by a factor of two or more where the complexity differs by under a third. Adverse: a waking state without memory write scores 0.31 to 0.56, and people who cannot form memories are conscious. The normalised complexity rises as the response shrinks and is not usable. The study's own `compare` job failed by our error, as recorded above. [Results](../../foundations/agency/aspect/index/graded_results.json)

**Life-cycle grid collected.** Reduction `ee6d5edb97aa4933a01480db8eb1d490`, 169 jobs completed. Exploratory. The placement of ages and the dose law are our assumptions.

| Placement | Index awake | Collapse dose relative to adult | Published sevoflurane requirement relative to adult |
|---|---:|---:|---|
| Adult | 1 | 1 | |
| 80 years: synapse density 0.875, long fibres 0.55 | 0.74 | 0.62 | 0.56 (76 against 25 years), 0.73 (6% per decade over 51 years) |
| 1 to 2 years: synapses 1.5, fibres 0.8 to 1 | 1.17 to 1.20 | 1.58 to 1.70 | 0.96 against 25 years, 1.2 to 1.5 against the two adult studies |
| Synapses 0.64, fibres 0.55 | 0.29 | 0.28 | |
| Synapses 0.5, fibres 0.55 | 0.14 | 0.08 | |

The old-age dose falls inside the two published values. The childhood dose is too high against the 25-year reference. The adult index falls from 0.50 at 0.65 coupling to 0.035 at 0.4. Adverse: the last two rows apply hippocampal synapse losses of mild dementia to the whole network and give 0.14 to 0.29, although such patients are conscious. The toddler value above the adult is unsupported, since no memory, conduction or neuromodulator development is modelled. [Results](../../foundations/agency/aspect/index/life_results.json)

**Graded dream reports.** [Archive](../../foundations/agency/aspect/index/reports.json). Relative to waking, dreaming sleep reads near 0 on reflective consciousness (Siclari 2013, 7 subjects, figure-read) and 0.03 on rated metacognition (Perogamvros 2017, 69 participants), 0.57 on diversity of experience (Aamodt 2022, one REM report), 1.3 on richness and 0.91 on evoked complexity. The author's range of 0.1 to 0.6 is bracketed by reflection and diversity. Lucid against ordinary dreams differ about eightfold on insight and sevenfold on control (Voss 2013, inconsistent tables). Casarotto's delayed-report labelling and the minimally conscious median of 0.40 are confirmed from the full text. Open for the author before fit-3: which rated dimension the index is meant to track.

**Species.** [Archive](../../foundations/agency/aspect/index/species.json). Neuron counts from worm to elephant, unnormalised complexity in rats and mice under anaesthesia, anaesthetic potency across species and octopus anatomy, sleep and anaesthesia. The octopus vertical lobe is feedforward with feedback cycles below chance (Bidel 2023).

**Fit-3, 31 December 2026.** The author answered which dimension the index tracks: a dream in which the person reports 'myself' is conscious experience, above 0.5. [Fit-3](../../foundations/agency/aspect/index/anchors-fit-3.json) replaces the dreaming range. Fit-2 closed with no candidate scored under it. Consequences recorded before scoring: the unconscious brain must lie below 0.5, a dream with a self must exceed 0.5 on loops inside the brain alone, and the index no longer disagrees in order with the published complexity on any measurable state. A transcription of self-presence in dream reports by stage, selfless sleep experience and children's dreams is out.

**Size and arms collected.** Reduction `bdc61f7552b8415396e0bae72be5fad4`, 23 jobs. Exploratory. From 64 to 2,048 units at fixed wiring per unit, the value per outcome stays within 0.96 to 1.02 of the 512-unit network (exponent -0.013). The sum over units grows in proportion to size (exponent 0.99). At a quarter coupling the value per outcome is 0.002 to 0.004 from 128 units up. In this model size does not set the value. Wiring and gain do. Whether a larger brain has more depends on whether the index adds over units, which hemispherectomy argues against. In the arm layout, outcomes arising in an arm carry 0.54 of a centre outcome at full coupling and 0.23 with the direct links cut. Centre outcomes fall from 0.97 to 0.60 with that cut, since the path through the world leaves by an arm. Arms take part mainly through the body and world loop. Only the centre has a store. [Results](../../foundations/agency/aspect/index/scale_results.json)

**Order across states.** Study `agency-index-ranking`, pin `2e8cc4c39f783f6e5505bcf8562bf47606b589a0`, ID `b8250381e1764c7fab516e4548183a9e`, 48 runs and a reduction in stage `order`. The first study scored under fit-3. The author asked on 31 December for a higher order and no exact fit, since the reports can be wrong. Twelve states of one network sit in five ordered tiers. Six readings are scored by Kendall rank agreement with the tiers at four core gains, with reversed pairs listed. The states include a network without noise and one with self-loops only.

**Third outside review, 31 December 2026.** It read the tree before fit-3. Accepted: the index factorises into the fraction of outcomes that survive and their persistence, and persistence carries the order while the surviving fraction ranks sedation above waking (confirmed on our archive: 1.17, 1.29, 1.48, 1.51). The protocol now states that every measured difference is produced by classical persistence of a record. The amnesia and dementia rows are promoted from adverse notes to stated problems for the form with a memory store. The reviewer's gain window of 0.47 to 0.55 applied to fit-2. Fit-3 moves the constraint to gains near 0.9 or more. The reviewer is running an independent fine sweep of `graded.py`. Its point that the dream dimension must be fixed first was answered by the author's fit-3 anchor. [Self in dream reports](../../foundations/agency/aspect/index/self.json): the self is said to be present in 90% of REM reports, from a secondary citation. No primary per-stage figure was opened.

**Fourth outside review, 31 December 2026.** Accepted. With a dream that contains a self above 0.5, the published complexity (0.91) satisfies every anchor, and no measurable case remains where the index must differ from it. The fit-3 bound on unconsciousness (0.5) is vacuous against the published 0.47. Sedation binds the gain from above, so the dial is constrained from both sides. The fit-3 file now states these costs, and a change of the anchored dimension counts as an anchor change. One correction to the review: the second dreaming anchor did not land where the form could reach. The form scored 0.04 to 0.45. What remains for the index is scope beyond a cortex that can be stimulated, after agreement with the published complexity where both exist.

**Independent reproduction, 31 December 2026.** The outside reviewer rebuilt the graded-state model from the equations in `graded.py` without importing it and reproduced all eight state values at core gain 0.5 to within 4.6e-4, with the same seeds, 1,000 trials and three networks. The script hash matched the one in the results file. The factorisation into surviving fraction and persistence is therefore a property of the model. The reviewer expects sedation to cross dreaming between gains 0.8 and 1.0. The rank-order study covers 0.8, 1 and 1.2 and will show it.

**Order across states collected.** Reduction `d02ccaf6f5a941b0912372b014aba3e0`, 49 jobs, the first study scored under fit-3. Kendall rank agreement with five tiers, mean over core gains 0.6 to 1.2 (worst gain in brackets).

| Reading | All twelve states | Ten measurable states, our arithmetic on the archive |
|---|---:|---:|
| Duration-weighted returns | 0.71 (0.66) | 0.62 |
| Late extent of the pulse response | 0.48 (0.40) | 0.66 |
| Evoked complexity | 0.32 (0.30) | 0.61 |
| Surviving fraction | 0.43 (0.28) | 0.14 |
| First-return length | 0.24 (0.09) | -0.16 |

The loop index orders all twelve states best. Its lead over the evoked complexity comes only from the two states the author places at zero by premise: a network without noise, where the complexity is 1.1 to 1.3 of waking, and self-loops only. On the ten states with clinical or reported ground truth the two readings agree with the tiers equally. That is the reviewer's point shown in one model. The bottom tiers are robust: deep coupling, seizure drive, no noise and self-loops all lie below 0.05. One hemisphere keeps 0.78 to 0.97 and a callosal cut 0.83 to 1.0. Reversed pairs, kept as open items: no memory write (0.51 to 0.78) below a lucid dream at every gain, and a dream below half-coupling sedation from gain 1 upward (0.57 against 0.66, then 0.60 against 0.92). A dream with a self exceeds 0.5 only from about gain 0.9, where sedation has overtaken it, as the reviewer predicted. The half-coupling dose for sedation is our choice. The evoked complexity halves with one hemisphere removed (0.55 to 0.61), which the tiers count against it. First-return length and the surviving fraction do not order the states. [Results](../../foundations/agency/aspect/index/ranking_results.json)

**Cross-system scope, author decision 31 December 2026.** The next work reads the index off systems other than the human brain. Two studies run at `81036a5569480d836b2ae74fe00990dbe6cd4456`.

- `agency-index-zoo`, ID `3e84adad66de4bf58c21bc5f91c82d4f`, 60 runs and one reduction in stage `readings`. Ten wiring plans (modular recurrent, chain, ring, lattice, forward only, layer loop, random with 302 and 64 units, a stack with noise only in its last layer, recurrent with noise in 8 of 512 units), each awake, at quarter coupling and isolated from the delayed outside path, at core gains 0.8 and 1. It reports the share of updates decided by an open outcome, the duration-weighted return per open outcome, and the same reading when one flipped unit is followed through the majority state of blocks of 4, 16 and 64 units. The plans are caricatures and model no species.
- `agency-index-window`, ID `14d1d8ab86434a1ea66572eb7ff476b1`, 60 runs and one reduction in stage `window`. The outside reviewer's coarse sweep put dreaming above 0.5 from about gain 0.82 and sedation above dreaming from about 0.85. Nine new networks per gain at 0.80 to 0.88, paired by network, with standard errors. An empty window rejects the duration-weighted form on fit-3 with our half-coupling sedation dose. The reviewer also found a lucid dream above waking at three gains, which no anchor constrains.

Collect with `python3 -S -m rip_queue.client studies ID --json` and read `summary.json` from the reduction.

**Randomness across substrates archived.** [Transcription](../../foundations/agency/aspect/index/substrates.json), automated and unverified. Hippocampal synapses fail on more than half of arriving impulses (Allen & Stevens 1994, abstract). One extra cortical spike produces 28 ± 13 further spikes (London 2010). Field memory errors run at 25,000 to 70,000 per billion device hours per megabit, and a network accelerator masks 84% of injected bit flips (Schroeder 2009, Li 2017). Language-model samplers use a pseudo-random generator by default according to one preprint. No measurement of text sampled from a quantum source was found. Phage lysogeny falls from 67% to 22% with cell size, so part of an apparently random cell decision is predetermined (St-Pierre & Endy 2008).

**Fifth outside review, 31 December 2026: a proposed proof of the positive-link conjecture.** The note (ChatGPT, seven pages with a checker, held in the private working area) claims inf M₄ max S = 36(1 − sin α/α) = 43.8204 with tan α = α for every finite range, and a direction-averaged lag coefficient of at least 1/120, reached by the 26-link rule with weights 1/4, 1/8, 1/16 at the limiting step. It gives 10 as the only fourth moment of the flagged isotropic half-width-1 row. Read by us: the lower bound follows from a spherical average of S at |k| = α/R with R² = M₄/6 and the inequality 1 − sinc(α√x) ≥ A x(2 − x), whose two moment sums both equal 36/M₄. We found no gap in that step. `world-pitch-bound` rebuilds the certificate, the four lag rows, both stencils and rounded-sphere rules for radii 2 to 10 without the reviewer's program. The result is a proposed theorem until that job and a human reader confirm it. Novelty is unassessed. On the index the review is accepted: the factorisation is approximate, the 0.5 ceiling on unconsciousness needs an added premise, a plain late-return count orders the states identically, and two systems with identical transition laws score 0 and 65,274. The review advises against adding species now. The wiring-plan study stays, since it compares definitions on caricatures and places no species.

**Gain window collected.** Reduction `599bbe15f8c345b3a4a2b3f5d5d5ddc9`, nine networks per gain, paired. No gain from 0.80 to 0.88 passes at two standard errors. An ordinary dream stays at 0.47 to 0.50 of waking. Half-coupling sedation rises from 0.44 to 0.55 and exceeds the dream from 0.84 (margins −0.021 ± 0.012, −0.034 ± 0.017, −0.054 ± 0.014). Gain 0.80 fails on the half-of-waking floor (−0.031 ± 0.013) and 0.82 is undecided. With the reviewer's sweep above 0.9, the duration-weighted form with a store has no gain that meets fit-3 for an ordinary dream under our sedation dose. A dream with the frontal module active stays above sedation at every gain (margins 0.06 to 0.13) and lies near 0.57 to 0.61. That reading was not specified beforehand as the dream with a self. [Results](../../foundations/agency/aspect/index/window_results.json)

**Wiring plans collected.** Reduction `91beab9e97bd4bf6a66ac9790d0e7af1`. Return per open outcome relative to the modular recurrent plan, at gains 0.8 and 1: chain 1.0 and 0.98, layer loop 1.0 and 0.98, random with 302 units 1.2 and 1.1, random with 64 units 1.0 and 0.97, lattice 0.80 and 0.87, ring 0.47 and 0.71, forward only 0.03. A stack with noise only in its last layer scores 1.8 and 1.6 per open outcome with 0.11 to 0.13 of the open outcomes, and the recurrent plan with noise in 8 of 512 units scores 1.6 with 0.015. The index separates plans with returns from the forward plan and little else. Forward only and layer loop depend on the outside path (0 and 0.11 without it). Following the flip through blocks of 4, 16 and 64 units leaves every ratio unchanged within 0.2, while the fraction of flips visible at once falls from 0.36 to 0.07. Quarter coupling removes the returns in every fully noisy plan (below 0.0002) and leaves 0.38 to 0.93 in the two plans with few noisy units. The collapse we called anaesthesia is noise overwhelming the coupling, since a threshold unit without noise does not change when all its inputs are scaled. The plans are caricatures. The stack is no model of a language system. [Results](../../foundations/agency/aspect/index/zoo_results.json)

**Independent check of the positive-link bound.** Run `26bb0bdcdee643639a10765db53da555` at `cd0e83568f8ba67f06725ac169673f555b21cfa5`. Every finite step holds in our second implementation. The Bernstein minimum is 59981433/4635158528, exact and positive. The inequality holds on 600,001 points of [0, 6] with equality at x = 1. All four lag rows reproduce the 24 printed values with no negative slack over every link type up to coordinate 7, and endpoint products of 48, 40, 40 and 40.69 or more. At M₄ = 23 the large-moment branch gives 40.0099, a margin of 0.02%. The 26-link rule has M₄ = 12, peak 4 and lag 1/120. The isotropic width-one rule has M₄ = 10, peak 16/3 and product 53.33, which resolves the flagged row. Rounded spheres of radius 2, 3, 4, 6, 8 and 10 give products 46.75, 45.35, 44.73, 44.25, 44.06 and 43.98, all above 43.8204 and falling toward it. Our first run (`8ae4115b02814bf6b29aeacec3cd971b`) reported a failure in the fourth row. That was our misreading of the second wave vector, given as cosines. Still unchecked by machine: the spherical-average step, the aliasing bound in the sharpness construction and the concavity argument. We read them and found no gap. The result needs a human mathematician and a literature search before any claim of novelty. [Check](../../synthesis/consolidation/world/reaction/source/isotropy/bound.py) · [Results](../../synthesis/consolidation/world/reaction/source/isotropy/bound_results.json)

**Species map, author decision 31 December 2026.** The author chose to broaden to more species with the current index and not to wait for a tighter definition. `agency-index-species` computes a lookup map of the index and of the plain return count over recurrent share (0 to 1), release probability (1, 0.5, 0.2) and outside loop delay (8, 24, 96 steps), with and without the outside loop: 126 runs and one reduction in stage `placement`. A transcription of published recurrence, long-range share, release probability and sensorimotor latency for worm, fly, bee, octopus, zebrafish, mouse, macaque, human, birds, cerebellum, Hydra and jellyfish is being collected. Species are then placed by lookup. The study ID and pin are in the next paragraph once accepted.

**Matrix of definitions against systems, author direction 31 December 2026.** The author asked for alternative index definitions as a matrix. `agency-index-matrix` reads eleven definitions off nineteen systems: duration-weighted returns, late-return count, mean return time, surviving fraction, share of updates decided by an open outcome, spread between copies, pulse complexity and its late extent, and three record definitions in which a linear reader of the system's own output units guesses one earlier open outcome from a single copy. The record definitions follow the reviewer's third quantity and need no paired copy. The reduction in stage `matrix` gives each definition's rank agreement with eight tiered rows and the agreement between definitions. `agency-index-matrix` runs as ID `f6d3c86b3ffd4d029281e6de09c188b9` at `9944a4d2fe2552184441b3bedb5ca5adc71b1831`. `agency-index-species` runs as ID `a3704e0289c34483955fb8c33045a3f1` at `4e39101c68211340835dfdb45792cc83d41dbad8`.

**Matrix collected.** Reduction `24cb8595f7b144dd82dc4815e7ceb54b`, 19 systems. Rank agreement with the eight tiered rows, and with the six clinical rows alone: duration-weighted returns, late-return count and mean return time 0.84 and 0.89 each; spread between copies 0.76 and 0.73; pulse complexity 0.20 and 0.75; its late extent 0.40 and 0.75; surviving fraction 0.59 and 0.42; share of updates decided by an open outcome 0.12 and −0.32. The three return definitions cannot be told apart on these systems. The three record definitions returned nothing: a linear reader of 64 output units guesses one earlier open outcome at 0.001 above chance in the awake network, below the 0.01 noise floor, at every lag from 4 to 256 steps. Their matrix columns are ratios of noise and must not be read. One open outcome changes the later trajectory in the paired copy and leaves no linearly readable record in a single copy. The record definition needs a stronger reader, a recorded pattern of several outcomes, or a system built to keep one. Readings without ground truth: 2%, 10% and 50% recurrent inputs give 0.92, 1.1 and 1.1 of the modular plan, forward only 0.03, no outside loop 0.96, and the stack with noise only at its output 1.8 with feedback and 0 without. [Results](../../foundations/agency/aspect/index/matrix_results.json)

**Wiring across species archived.** [Transcription](../../foundations/agency/aspect/index/wiring.json), 52 rows, automated and unverified. Share of neurons in one strongly connected component: C. elegans 237 of 279, adult Drosophila 93.3%. Larval Drosophila: 41% of brain neurons on a multi-hop loop. Reciprocity under one definition (Lin 2024): worm 0.37, fly 0.14, zebrafish hindbrain 0.11, mouse visual cortex 0.09. Octopus vertical lobe: feedback cycles only between four pairs of modulatory fibres. Macaque: 214 of 322 connected area pairs are bidirectional and 80% of inputs are local. Release probability is known only for rodent slices (0.36 to 0.57). Loop times are different quantities in each species. `agency-index-species` was at 51 of 127 when this was written.

**Species map collected and first placement.** Reduction `033f6e8d93fd413188f3aaffdead4ab5`, 127 jobs. Without the outside loop the index rises with the recurrent share of inputs: 0 at 0 and 2%, 0.001 at 5%, 0.11 at 10%, 0.5 at 25%, 0.8 at 50%, 0.84 at 100%. With the loop through body and world it is 0.8 to 0.9 from 2% recurrence at delays of 8 and 24 steps, 0.13 at 96 steps, and 0.03 to 0.06 with no recurrence. Release probability dominates as built: 0.2 of the reference at 0.5 and nothing at 0.2. That axis fails a whole unit's output at once and is too harsh against rodent synapses at 0.36 to 0.57, so it is not used. [Placement](../../foundations/agency/aspect/index/placement.json): worm, adult fly, mouse and macaque all fall at a recurrent share of 0.5 or more and read 0.8 without the outside loop. The larval fly brain reads 0.5 to 0.8. The octopus vertical lobe and cerebellar cortex read 0 internally and depend wholly on the loop through the body. The index per open outcome does not separate a worm from a primate. Any separation must come from summing over units, where the order follows neuron count, or from a definition that weighs what the loop carries. Placement rests on our matching of unlike recurrence measures. [Map](../../foundations/agency/aspect/index/species_results.json)

**What a loop carries, collected.** Study `0f058f7ae3a54c48a668173578377cef` at `90da207bb832fe96e882a53c06365819b202d1ac`, reduction `f6fca3c8e1d84273aa9c3ae68dc286a7`, 28 systems. Chance is 0.125 for both readers.

- Memory of an input pattern is at chance in every system and at every lag from 8 to 511 steps (0.10 to 0.18), except the stack at lag 8 (0.32). The networks of all our index studies keep nothing of their inputs. Their returns measure divergence of a noisy chaotic system. They do not measure a computation.
- The identity of the reversed outcome is read at 0.15 in the awake plan with 29 late returns, and at 0.18, 0.20, 0.23 and 0.25 in plain layer loops of length 2, 4, 8 and 16 with 14, 6.3, 3.1 and 0.8 late returns. Return count and identity carried dissociate. Longer loops return less often and say more about which outcome was reversed. The reader has more layer features for longer loops, so this is no clean support for the author's thesis yet.
- Size from 128 to 2,048 units changes neither reading (identity 0.15 to 0.16).
- Release failures as their Gaussian limit cut late returns to 0.14 of the reliable network at release 0.5 and 0.02 at 0.36. The awake human is the unit by definition and has such synapses, so the reference network should have them too.
- Mean return time is the middle of the window everywhere and carries no information.

`agency-index-edge` follows: networks that mix stored patterns with random links, over stored share and noise, reading late returns and recall of a cued pattern together. A system of pure stored patterns should keep inputs and suppress open outcomes, and a random one the reverse. The question is whether a regime does both. [Results](../../foundations/agency/aspect/index/carry_results.json)

**Attack on the positive-link bound.** Run `6c4ae847f6544bcda984a2323fc70062` at `a84fbf8ff1d433b268f8f1762b49170a1ee42213`: 5,956 random cubic rules give a smallest product of 46.18 and a smallest lag of 1/120, 3,564 rules without cubic symmetry never fall below the spherical-mean bound, and a descent reaches 44.63. No counterexample. A prior-art search found neither statement. The attaining rule is the known interpolated wideband scheme of room acoustics. [Draft note](../publication/drafts/positive-links/README.md)

**Kept inputs against returned open outcomes.** Study `68687ea5da75473d93a01bc85c464a02` at `098158e9aa4b29690190ca9c5d884261c38a3ddb`, 45 points. A first run (`8bfc066a8b4f4ee584bb3a8960768d01`) read chance recall everywhere because its cue on 64 of 512 units could not move a settled state. That was our design error and is superseded. With the cue on 320 units the two readings almost exclude each other. With a stored share of 0.3 or more the network recalls the cued pattern after 511 steps (0.97 to 1.00 of three bits up to noise 1) and returns no reversed outcome. With 0.1 or less it returns them (up to the grid maximum at share 0.1, noise 0.5) and recalls nothing. Only share 0.2 at noise 1 shows both: returns 0.68 of the maximum, recall 0.29 averaged over lags and 0.06 at the last. A system that keeps its inputs suppresses its open outcomes, and one that amplifies them forgets. Any index that asks for both is confined to a narrow boundary. A finer grid over shares 0.12 to 0.26 and noise 0.5 to 1.4 was collected as `25e9631b015047ffb898cd41b03492e1` at `e5d79acb08af402d87696f3f767d3898e50ba3d9`, 79 points and a reduction in stage `edge`. [Results](../../foundations/agency/aspect/index/edge_results.json)

**Boundary resolved.** Reduction of `25e9631b015047ffb898cd41b03492e1`, 79 points. Returns and recall coexist on a diagonal ridge: stored share 0.14 to 0.18 at noise 0.5, 0.18 to 0.20 at noise 0.7 to 1, 0.22 to 0.26 at noise 1.4, 0.3 at noise 2. More stored structure tolerates more noise. On the ridge the product of normalised returns and recall averaged over lags is 0.14 to 0.20, and 0.03 to 0.06 with recall at 511 steps. Off the ridge it is zero on both sides. The best point (share 0.18, noise 0.5) visits 1.7 stored patterns in a free run, against one in the stored regime and none in the random one. Scaling every coupling down equals raising the noise for threshold units, so halving the coupling of a ridge system moves it off the ridge. A product index therefore gives zero for a system without open outcomes, zero for one that keeps nothing, and a collapse under reduced coupling, by one mechanism. `agency-index-capacity` asks whether the product in bits grows with size: 128 to 2,048 units with eight stored patterns or one per 32 units, 80 points. ID `c4de34810e2d4ab4a519c487c59da2ed` at `14101edcb8810ffe90a2cb72017a2680b2264704`, reduction in stage `scaling`.

**Size scaling of the product.** Reduction `974f3385d49b477c8efe15221dac13ed` of `c4de34810e2d4ab4a519c487c59da2ed`. With one stored pattern per 32 units the best grid point gives late returns times kept bits of 11, 24, 21, 28 and 53 at 128 to 2,048 units, a fitted exponent of 0.47. Recall at 511 steps does not grow (3.1 to 5.5). With eight patterns at every size the product is 10, 24, 22, 37 and then 0 at 2,048, where the eight-point grid has no cell on the ridge. The ridge moves with size and the grid is too coarse to follow it. Weak evidence of sublinear growth. [Results](../../foundations/agency/aspect/index/capacity_results.json)

**Known states on a ridge network: first design invalid.** Study `28680dcba77742d9b9737f946e9bd833` at `9f46beed61c1e231365fe261a8b4b9ca62e203e7`, reduction in stage `order`. The awake state received a stored pattern on a quarter of its units at full strength. That input pinned the network: awake has 0.04 to 1.6 late returns against 14 to 23 with the input removed, and a cue is overwritten (0.03 to 0.07 bits). Every ratio to awake is therefore meaningless and the rank agreement (0.47 for the product) is not a test. This was our design error. Two readings stand. A strong outside drive suppresses returned open outcomes on the ridge. A reversed outcome almost never decides which stored pattern the network later holds: at most 0.02 of trials at 511 steps at one point and zero elsewhere. The rerun varies the input strength over 0.05 to 0.5 and takes the dream as the same network at strength 0. [First results](../../foundations/agency/aspect/index/ridge_results.json)

**Published criticality measurements against the ridge reading.** Fifty rows, automated transcription, none checked by a person. The ridge conjecture predicts that conscious brains sit near a boundary and leave it when consciousness is lost. Support is loose and the direction conflicts. Propofol and xenon lower the branching ratio and raise chaoticity (Maschke 2024, five subjects per drug). Toker 2022 reads anaesthesia as more chaotic; Solovey 2015 and Alonso 2014 read it as stabilised. Adverse: awake spiking sits slightly below critical (m about 0.98); slow-wave sleep read closer to criticality than waking in human intracranial data (Priesemann 2013); ketamine-xylazine gave better power laws than free behaviour (Ribeiro 2010); the branching parameter rose to 1.45 over 40 h awake in conscious subjects (Meisel 2013); sevoflurane raised beta-band temporal correlations (Thiery 2018). No source read reports a dependence on species or brain size. These are three different boundaries (avalanche branching, linear stability, edge of chaos) and our ridge is a fourth. [Rows and unverified items](../../foundations/agency/aspect/index/criticality.json)

**Known states on a ridge network, input strength varied.** Study `c4f0f479d09a4c56892cdaaddd0b970d` at `762c7da9d33c5ced4680e49a4803b378ed86e850`, 99 readings, reduction in stage `order`. Index: late returns of a reversed outcome times bits of a cued pattern kept. Relative to awake at input strength 0.05 to 0.25: deterministic 0, pure stored patterns 0, seizure drive 0, quarter coupling 0 to 0.004, random links 0.00001 to 0.05 although their return count is 0.5 to 2.9 of awake. The product removes the random network that the return count alone ranks at or above waking. Dream (input removed) is 0.9 to 1.8, so the fit-3 anchor holds and the dream is not below waking. Stronger input lowers waking, as in the invalid first run. Half coupling fails at one of three ridge points: 0.006 to 0.01 at share 0.2, noise 1; below 0.0001 at 0.24, 1.4; but 0.96 to 1.4 at 0.18, 0.5, where halving the coupling moves the network along the ridge instead of off it. Mean rank agreement with the eight tiered states is 0.63 to 0.68 for the product and 0.49 to 0.56 for the return count. A reversed outcome decides which stored pattern is later held in at most 0.01 of trials, so the returns still do not steer the content. The sedation anchor therefore selects the high-noise side of the ridge; it does not follow from the ridge alone. [Results](../../foundations/agency/aspect/index/ridge_results.json)

**An open outcome decides the content held once content is temporary.** Study `85bb9c89bab94c628bff699977874a61` at `327a5e8500fd7e1284bff958e86cd667fcdf0704`, 240 readings, reduction `63132c78cc5a41b789e993b9d9951ec3`. Each unit is fatigued by its own output over 16 steps, so a held pattern gives way and the network must choose the next. Without fatigue no reversed outcome ever changed which stored pattern the paired copy held, at any of 12 points. With fatigue at stored share 0.3 and noise 1 the copies hold different patterns in 0.05 to 0.09 of trials averaged over lags and 0.08 to 0.13 after 1,023 steps; independent copies would give about 0.5. There the network is near a pattern 0.7 to 0.8 of the time, visits five to six of eight patterns, switches 25 to 84 times and still names a cue after 32 steps with 1.5 to 1.8 of 3 bits. At eight points the reading is zero under half coupling, quarter coupling, a seizure drive and without noise. At the low-noise points (share 0.3, noise 0.25 to 0.5) half coupling raises it threefold to fourfold, the same failure as on the ridge. The points were chosen after seeing the map. Sign reversals of one pattern are counted apart (at most 0.01). `agency-index-steer-size` asks whether the reading changes from 128 to 2,048 units. [Results](../../foundations/agency/aspect/index/steer_results.json)

**Steering is a tuned point at fixed parameters.** Study `33fbc08beda7476c8cea0f4c678c740c` at `bc420d87c9e91874546acb527d5793d1170f6c21`, reduction `65e307856d024dc289ad48d2dc0b568d`. With eight patterns and the three settings chosen at 512 units, the reading is zero at 128 and 256 units (never near a pattern) and zero at 1,024 and 2,048 (frozen in one pattern), except 0.006 at 1,024 for one setting. With one pattern per 64 units it is 0.01 to 0.05 at 128, peaks at 256 to 512 (0.05 to 0.13 at the last lag) and is zero at 2,048, where the network is near a pattern under 0.1 of the time. No scaling law can be read: the boundary moves with size under our normalisation. A system has to be tuned to the regime at each size. `agency-index-steer-tune` asks whether a rule that reads only each unit's own flip rate does that: 100 networks over five sizes, two starting shares and five target rates. ID `65fd789662584ed4b9e2c611c8c33e5b` at `dd796d2f13b5a62469e745cf96e6c575a4ae4e75`, reduction in stage `table`. [Results](../../foundations/agency/aspect/index/steer_size_results.json)

## Checks and attempts

The first positive-link search failed in all ten rule jobs while writing evidence. The corrected study replaced it. No other job failed. No simulator law, register entry, criterion or public release changed. The local unittest suite was not run, since calculations belong on the cluster and no shared code changed. The pulsar and propagation numbers were copied from arXiv text by automated readers that returned a verbatim quote for each. The 100 Hz wave frequency and the vacuum wavelength of the microwave resonator are our inputs.
