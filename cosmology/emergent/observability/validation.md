# Validation register and external review brief

**Internal assessment · 25 December 2026 UTC** · [Programme](programme.md) · [Reference manuscript](physical-references.md) · [Receiver manuscript](receiver-paper.md) · [Ledger](runs.md)

Evidence tags refer to 1 hypothesis, 2 mathematical derivation, 3 calculation, 4 independent replication, 5 prospective success and 6 physical confirmation. A registered numerical success can carry tags 3 and 5 while still lacking 4 and 6. Proof status is separate. A verified software replay verifies the specified calculation only.

| Claim | Assessment | Evidence and proof status |
|---|---|---|
| Conditional label count and component phase obstruction | Verified under the stated assumptions | 2. Direct arguments in the [manuscript](receiver-paper.md). Uniqueness and admissible interventions are hypotheses. No formal proof assistant or external sign-off. |
| A swapped copy suffices to identify the phase sign at the original oscillator | Refuted | 2, 3. Exact symmetry. All 45 predicted conjugate ambiguities survive in the 96-input test. |
| Coherent preparation restores access | Provisionally supported | 2, 3, 5. Registered 16-angle tests. The finer grid and choice of best offset were exploratory. Copy errors untested. |
| Phase-sensitive coupling resolves seven signs | Provisionally supported | 3, 5 for the registered sign comparisons. Preserve the [failed initial derivative comparison](selective-test-failure.txt) and [diagnosis](seam_results.json). Complete identification of all 16 by this receiver fails. |
| Shared binary calibration | Derived and replayed | 2, 3, 5 for the [specified comparison](reference-record.md). Synthetic draws reuse known traces. Direct reversed runs subsequently checked all 14 interior preparations. |
| Finite reference, angular errors and reuse | Mixed | 3, 5 for the registered $b=1$ test. [Two-shot results](rotor-record.md) depend on the preparation, wait and inertia. Seven $b=256$ histories fail momentum. |
| A right angle always hides the sign | Refuted for one specified law | At a known offset, [removing the projected current](orthogonal-forecast.md) supplies a symmetry proof of equality here. Restoring it splits the signs even at fixed angle. The new three corners have a separate prospective record from the first observed split. |
| Fifth-order signed wave response | Provisionally supported | 2, 3, 5. [Variation and direct waves](weak-record.md) agree at this receiver. Four weaker drives lie below the identification threshold. |
| Prescribed two-rotor optimum and work | Derived for the specified ensemble | 2, 3, 5. [Finite-pulse containment](hold-record.md) for two schedules, both necessary work floors, two integrators. Independent proof review is open. |
| Recoiling controller exceeds the projected ceiling | Conditional numerical evidence | 2 for the signed-area identity. 3, 5 for the [common-time test](pilot_results.json). [Boundary check](contour_results.json) is retrospective. Global coverage is uncertified. |
| Recovery of absolute sign | Mixed | 2 for the hidden-orientation limit. 3, 5 for initial recovery. Retain the [four late third uses](restore-record.md) and loss of single-threshold performance on use two. |
| Transfer from timed to moving apparatus | Provisionally supported | 3, 5 for [uses one and two](transfer_results.json), 3 for use three. The 32 histories share prefixes and one supplied pilot relation. No external group or physical test. |
| Unknown pilot relation | Mixed | 3, 5 for [20/20 first signs](sequence-record.md#unknown-pilot-angle). At the same width, the fixed rule loses 17 of 40 second signs. Keep the 35 original third-use exclusions on the full grid. |
| One hidden common half-turn | Derived and numerically attained on the test set | 2 for the [conditional information formula](physical-references.md#2-a-persistent-orientation), 3 and 5 for [both products on 64 histories](sequence-record.md). One trusted sign is additional input. |
| One fresh terminal velocity | Provisionally supported | 3 for nominal tap selection. 3 and 5 for [64 perturbed histories](memory-record.md). The erased control is a uniqueness argument with archived first readings. |
| Translation error in the pilot study | Diagnosed numerically | 3. [Combined refinement](numerical-review.md) retained the old and intermediate failures. The separate wave implementation and internal proof sessions do not constitute external verification. |
| Minimum number of sampled coordinates | Retrospective, conditional | 2 for the interval argument. 3 for [66 single-coordinate obstructions and two-coordinate designs](numerical-review.md#how-many-coordinates-are-needed) on mixed resolutions. The timing transfer used a different ensemble. |
| Grid spacing and gain estimation | Provisionally supported | 2, 3, 5 for the [specified tests](design.md). Proposed [exact optimum and interval-gain asymptotics](grid-review.md) await specialist proof review. |
| Finite-time intervention energy bound | Provisionally supported | 2 for the [conditional derivation](cost-review.md). Tags 3 and 5 apply to two amplitude ratios, not the general bound or a universal energy cost. |
| Original matched-wave split | Mixed | 3, 5 on the specified motion comparison. The [short-window rate prediction](README.md) missed in both signs. The blind test concerned a different task. |
| Energy origin of the field gain | Unresolved | 3. [No-wrap comparison](energy-findings.md#long-ring-with-feedback) retains a residual above the gain at 0.043 and a substantial fraction of it at 0.050 on the finest mesh. |
| Common slowdown visible in internal clock ratios | Refuted under universal scaling | 2. Positive common scaling disappears by reparameterization including the apparatus. |
| A new resource causes atomic shifts | Unresolved | 1. No externally calibrated physical mapping distinguishes the contact model from ordinary switches. |
| Fibre implementation | Provisionally supported as a simulation | 3, 5. [Measured calibration is missing](fibre-pilot.md). Conventional optics explains the predicted split. |

## Computational capacity

The [contact model](alternatives.md) assumes two independently pumpable sites. Occupation excludes another accepted attempt until local recovery. With counted free-site attempt rate $r$ and mean recovery time $\tau$, stationary occupation is $r\tau/(1+r\tau)$. A transition requiring two simultaneously free sites and another requiring one have different rates only under an additional interaction law. A single shared multiplier cancels from the ratio. When the physical state, conditional gate assignment and clock origin are unspecified, frequency ratios alone cannot identify capacity.

**A counterexample using recovery histories.** Both contacts start occupied and have exponential marginal recovery times. The [constructed dependence](capacity-review.md) preserves simultaneous joint availability at every time. Consequently the two individual dark fringes and their mean exposures remain unchanged. The joint phase depends on two different recovery times. At $L=\tau\log4$ and $\omega L=\pi/2$ the [registered test](protocols.md) gave

| Dependence parameter | Real joint coherence | Imaginary joint coherence |
|---:|---:|---:|
| −1 | 0.85446821 | 0.25533787 |
| 0 | 0.86052221 | 0.26356492 |
| +1 | 0.86657621 | 0.27179197 |

Individual coherence and mean differences across laws were below $2\,10^{-16}$ in quadrature. The maximum pooled simulation discrepancy was 0.000286 against 0.0015. [Numerical record](recovery_results.json) · [Direct draws and triangular quadrature](recovery.py)

The discriminating test is of independent recovery. Conventional evolution with the same switching histories predicts the same answer. The [conditional device contrast](capacity-review.md#a-contrast-that-could-fail) gives a signed half-difference of 1 versus 0 for an otherwise uncoupled reference at matched gain, with frozen no-recovery selection. It requires independently identified sites, mode assignments, energy output and isolation. The [existing electron drive results](../../../clocks/process_rates/README.md) leave ordinary channel-dependent effects in play. [Interleaved single-ion readings](https://arxiv.org/abs/2301.03433) establish a comparison method, with no supplied assignment to these sites. Defer atomic hardware.

## Prior work and independence

* [Zero-error coding with side information](https://pmc.ncbi.nlm.nih.gov/articles/PMC11049120/) already uses characteristic graphs. [Nonlinear observability with inputs](https://arxiv.org/abs/2006.00859) already studies dependence on the available controls. Review the specific physical preparation, tolerated forecasts and conditional energy bound.
* [Copulas with prescribed diagonal sections](https://www.sciencedirect.com/science/article/pii/S0167668706001867) and [two-qubit cross-correlation spectroscopy](https://arxiv.org/abs/1507.03897) establish relevant precedents. The particular quartile construction and signed joint prediction are candidates for comparison. No priority claim follows from this targeted search.
* The closed interaction uses conventional Hamiltonian dynamics. The [optical calibration proposal](fibre-pilot.md) uses ordinary nonlinear phase modulation. Neither supplies a demonstration of new fundamental physics.

Separate Codex sessions supplied the [local derivation](local-review.md), [grid proof](grid-review.md), [energy estimate](cost-review.md), [contact challenge](capacity-review.md), and independent code for [waves](local_fd.py), [the ideal detector](grid_fd.py), [selective coupling](selective_fd.py) and [optics](optic_check.py). Shared equations, RK4 in the wave checks, diagnostic code, assumptions and AI tooling limit independence. Numerical allowances measure sensitivity to the tested alternatives only.

For outside review, give a nonlinear PDE specialist the initial data and equations before disclosing the proposed coefficients. Request existence assumptions, a cone estimate and a counterexample to the energy exponent. Give a separate numerical group only the registered instrument definitions, controls and thresholds. Request a third integrator, wider-domain comparisons and interval bounds on the clock tap. Ask an experimentalist for measured transfer functions, phase calibration and cost with existing optics. No reviewer has been contacted. External replication and physical confirmation remain open.
