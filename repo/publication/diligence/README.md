# How well does Hajduch’s thesis answer a scientific reviewer?

[Which results can stand alone?](papers/README.md) The later review covers the clock theorem, calibration, reversal and setting dependence.

**Internal review of the [first 20 December edition](https://github.com/s0m3body-github/relative-infinity-project/releases/tag/v2026.12.20)** · [Revised answers for readers](reader-checks/questions.md) · [Calculations and audit trail](evidence.md)

## What changed after this review

The follow-up [fundamental assumptions register](assumptions.md) separates the physical proposal, extra hypotheses, measurement inputs and consequences. The [clock and material study](../../../gravity/compact_binary/strong_fall/support/README.md) applies that distinction to an extended body and a moving signal. The [scheduler record](../../../gravity/compact_binary/strong_fall/support/runs.md) also distinguishes the earlier private simulator from the published comparison list.

The original assessment below records the starting point. For the new edition, read the [one-law calculation](../clock_case/README.md), [public case audit](reader-checks/README.md), [contribution statement](reader-checks/contributions.md) and [outside test design](reader-checks/prediction.md). They make the following distinctions operational.

| Reviewer question | Evidence added | Work still owed |
| --- | --- | --- |
| Which equations? | Count completions, specify the additional gravity assumptions, propagate one trajectory to two instruments, and bound a continuum of critical rays. | Derive the ruler, coupling and load from local dynamics. No universal cross-sector equations yet. |
| Which advantage? | Both preparations and the 27 successor links can be audited against the 261 verdicts. The 13 apparent advantages are grouped by dependency. | No verified advantage over the best applicable conventional model. Test the same preregistered reference with a shared instrument model. |
| Which prediction? | A dimensionless gap of at least about 4.63% for one metric family, with a specific observational design. | The original observations were known. Obtain an independent, sufficiently precise target under justified assumptions before claiming prediction. |
| What could fail? | A separate calibration test for each station for the old clock and an analytic lower bound for all nonnegative load partitions under a specified ruler. | The physical proposal remains broader than these realizations. Require a consequence common to the class being tested. |
| Who checked? | Martin Hajduch authorized public credit as founder and originator of the physical proposal. Keep the project as software co-author. The edition identifies material AI assistance. | Internal cross-checks cannot establish external validation. Record actual human sign-off by claim only when provided. |

### Research decisions for the next session

1. Preserve the old station failure. The first question for the successor is what physical exchange forces the spatial response. A fitted change of ruler after inspecting the image does not settle it. Run the same pair on the held stellar, tracking and image controls whenever that law changes.
2. Address the four linked cosmological gaps with a single frozen history and energy destination as specified below. Keep the 14 December register immutable for the publication. A fresh export needs its own reference links and preparation snapshots.
3. Before any claim of an advantage, test which physical assumptions the reference and candidate already share. Record observable differences in measurement units with covariance, the strongest applicable comparator and data reuse. Reproduce the original discrepancy before altering an instrument rule.
4. Require the registered analysis and outside confirmation before describing a finding as a verified distinctive prediction. Mark a previously viewed dataset as retrospective. Keep unsuccessful tests and source attributions in the release.

## Assessment before the new tests

**Recommendation.** Keep the accessible stories. Give technical readers a short path to the exact hypothesis, the strongest objection, and a way to check the answer. The reviewer understood the ambition and noticed the failures. The most important unresolved question is which observable the underlying hypothesis forces us to get right, even when the experiment is inconvenient for the proposed rule.

The project has two separate objectives. First, recover the measurements that established physics explains with a single consistent description. Then establish whether that description makes any additional testable prediction. A physical explanation can be valuable even if its predictions coincide with established physics. To count that as an explanation, show what follows from fewer or independently justified premises. Agreement built into an input has much less explanatory force.

## What we can honestly say to the founder’s five questions

| Question | Present assessment | What would materially improve it |
| --- | --- | --- |
| 1. Smallest complete system of equations | **Partial.** We have several closed examples. We lack one state and evolution law from which the gravity, matter, photon and measurement rules all follow. | Write down one candidate with its state, units, dynamics, conservation laws, initial and boundary conditions, clock and detector rules. Identify which observations it must explain simultaneously. |
| 2. Strongest advantage over the conventional calculation | **Unestablished.** Some candidates beat named references under particular tests. I found no case with a robust advantage over the strongest relevant conventional treatment after calibration and dependence checks. | Subject the best apparent success to a matched modern reference, independent apparatus inputs, uncertainty propagation and an untouched prediction. Keep the result if the advantage disappears. |
| 3. Quantitative prediction made in advance | **Partial.** There are signed forecasts and an archived commitment to score existing data. The strongest examples either share the GR answer or use already observable results. | Register an observable, competing predictions, allowed inputs, uncertainty and rejection rule before a third party reveals the target. For a claim of superiority, the predicted difference must be resolvable. |
| 4. What would falsify the central idea? | **Answered for several laws. Open for the general premise.** An unspecified capacity can be set higher than any tested load. A clock ratio cancels any universal multiplicative slowdown. | Commit to a consequence shared by an entire defined class, with a non-adjustable parameter range. If no such consequence survives, describe the broader idea as an interpretation or research heuristic. |
| 5. Authorship, AI use and verification | **Partly documented internally. Public accountability is thin.** The citation lists the project. The optical and particle checks are internal. No independent replication of the full proposal was identified. | Identify the consenting author and responsibilities, disclose material AI assistance, describe human review by claim, and invite an outside implementation with its own code and discrepancy report. |

## Three things the review gets right, and where the numbers change the picture

### S2 asks two different questions

The review’s series expansions are correct for the two stationary factors in isotropic coordinates. They cannot by themselves determine the full comparison. Moving-clock rates also involve the spatial scale, which differs between models. The fitted orbit, nuisance parameters and signal propagation also contribute.

The [released orbital study](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/gravity/orbits/s2_redshift/README.md) provides the better argument. We recomputed all ten joint scores from the stored predictions and simulation errors using a different matrix factorization. The primary three models all have 1,178 exceedances out of 2,048 scoring draws, giving the same corrected tail of 0.5754. The table shows how much the underlying numbers differ.

| Primary model | RMS velocity residual (km/s) | Largest absolute velocity difference from GR (km/s) | Distance from GR in the GR predictive covariance |
| --- | ---: | ---: | ---: |
| GR | 88.9509 | 0 | 0 |
| Exponential | 88.9483 | 0.004856 | 0.0000594 |
| Harmonic spatial scale | 88.9511 | 0.000341 | 0.0000117 |
| Spectral clock effects removed | 193.7528 | 205.652 | 5.721 |

The last column is a dimensionless distance across all coordinates and velocities, using the GR simulation covariance. It is descriptive. It is neither a significance level nor a formal model-selection test. The tiny differences refer to the archived numerical fits. The public refit script allows velocity residuals to change by up to 0.1 km/s. We should avoid claiming physical accuracy at the scale of these differences.

**What survives** is the ability of the spectral record to expose a mistake that the position record lets through. The removal test combines gravitational and kinematic clock terms. It cannot isolate either one. With correlated positions the three tails are 0.5517. Restoring the flagged position under that error model takes all three to 0.0259. Keep both analyses. [Do et al., original work and supplement](https://arxiv.org/pdf/1907.10731) · [Recalculated scores](s2.json)

### Particle Love shows why a hidden history is hard to infer

[Degorre, Laplante and Roland](https://arxiv.org/pdf/quant-ph/0507120#page=5) supplied the choice protocol. Its cosine law is a mathematical consequence of that protocol. The project compares the individual signs under an exchange of selector and profiles a particular fallback rule on [Tan et al.’s ion data](https://arxiv.org/pdf/1612.01618#page=4). We should identify that contribution directly. Its priority as a new result in the literature has not been established.

A new implementation sampled 4,194,304 pairs with normalized Gaussian vectors and a different random generator. At least one sign changed in **28.524%** of pairs, with a binomial standard error of **0.022 percentage points**. The difference from the original **28.559%** is 0.90 combined standard errors using independent pairs. The archived 1.26 used the scatter between blocks. See the [updated uncertainty and 40-million-pair replay](../drafts/particle-love/methods.md#the-paired-replay). The product changed in **13.694%**. These are properties of a simulated replay of the same hidden inputs. They are unavailable as paired outcomes on one laboratory pair. For these binary outputs, unbiased local signs and the same mean product fix the entire observed joint distribution at a given pair of settings. More trials of exactly that comparison cannot identify the selector. [Fresh simulation](signs.json)

The refit of the digitized ion readings recovers all six published optima and costs. On dropping any one point under independent errors, the full optimum stays at 1 except when omitting Be–Be minus at N = 15, when it moves one grid step to 0.9975. Strongly correlated errors give a poor absolute fit. Preserve the N = 11 versus 14 contrast conflict. The dial changes the chance of using one specified protocol. Even the fallback shares an initial list. The data do not determine the fraction of independence possessed by a particle. [Fit and deletions](ions.json)

The [Delft experiment](https://arxiv.org/pdf/1508.05949#page=3) makes the spacelike mechanism the hard question. A shared bit suffices in one algorithm. That is neither evidence of a transmitted bit nor a lower bound on nature’s information needs. A more interesting internal result uses local marginal invariance under a specified mixer and a class of unequal preparations to force a quadratic response on an integer ladder. The equal mixer, shared state, accessibility of the inputs and readout assumptions need independent justification. The argument alone cannot derive general quantum mechanics. [Derivation and counterexamples](../../../foundations/local_dynamics/entanglement/connectivity/README.md#why-test-the-square)

### The 261 rows describe a research history

The [public register](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/simulator/measurement-results.md) already warns about overlap. The warning should sit beside every summary. The full-precision CSV reproduces 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only in each preparation. Among the 132 joint passes, **39 have exactly coincident recorded predictions, 31 more have a positive difference below 0.0001%, and 62 are at or above the threshold**. This gives **70 including the 39 zeros**. Reading only literal numeric cells reproduces the reviewer’s 64. Six Markdown cells report strict upper bounds, all confirmed below the cutoff by the CSV. [Case IDs and counts](register.json)

That percentage divides RMS model difference by RMS observation. It is not divided by experimental uncertainty. The same percentage could be crucial for a precise clock and irrelevant for a broad spectral line. The 62 above the threshold cannot be counted as 62 independent discriminating observations. To judge distinguishability, compare the predicted difference vector against the measurement and prediction covariance on the same instrument readings, with shared nuisance parameters propagated once.

## What happened to the 33 reference-only rows?

**The most important omission from the public narrative is a traceable history of the attempts to fix them.** The original table correctly preserves each failure. We joined the two internal preparation records to the public CSV by case ID and checked both sets of verdicts. The reference passes 165 original cases in each preparation. [Follow-up map](followups.json) · [Internal priority register](../../../synthesis/counterexamples/README.md#first-priority-for-research)

| Follow-up status of an original reference-only case | Count | Interpretation |
| --- | ---: | --- |
| A reviewed successor passes | 27 | These map to 22 distinct successor cases. All 22 are already among the 132 joint passes. Several laws are alternatives. Adding 27 to 132 would double-count and imply a coherence we have yet to demonstrate. |
| Incompatible absolute scales | 1 | The 54.4 eV hydrogen case has a conservative enclosing interval. The candidate lies in the gap between the original two bands. It gains no positive evidential support from the merged interval. [Decision and original limits](../../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) |
| Open whole case | 5 | DESI acoustic ruler, FIRAS energy release, methanol line sensitivity, ytterbium clock drift and the Sgr A* shadow. |

Five is the number of open **whole-case entries in this follow-up map**. It is not a count of the experiments left before parity. The same record has 32 open components, 12 open calibrations and three unscored alternatives, with a second merged entry at calibration level. These overlap. A changed law must pass common controls simultaneously. The cross-check verifies the saved mappings and original verdicts. It does not independently reconstruct every underlying calibration.

The concentration of four whole-case gaps suggests a concrete experiment in **shared parameters**. Freeze one expansion and electron-mass history, its energy recipient and its force law. Specify the independent distance calibration. Test the original DESI comparison with the ruler independently predicted. If the galaxy ruler sets a parameter, mark it as calibration in that branch and reserve other data for scoring. Carry that same history to FIRAS, methanol, local clock drift and the SPT polarization control. Include the WMAP-calibrated conventional calculation and the successful alternative controls. These four misses arose under different assumptions, so do not sum them into a single rejection statistic. A successor must predict all applicable observations without changing the assumed energy recipient or choosing a new phase for each case. Keep the shadow as a separate test of the exterior and emission model. [Distance protocol](../../../cosmology/expansion_rate/acoustic/README.md) · [Energy and force](../../../cosmology/expansion_rate/acoustic/recombination/scalar/README.md) · [Local clocks](../../../cosmology/expansion_rate/acoustic/recombination/supplies/local_clocks/README.md)

## What remains of the 13 apparent advantages?

| Original rows | What makes the comparison conditional |
| --- | --- |
| Two molecular spin rows | Both cite the same archive and compare with idealized Fourier responses. One tests whether the prediction beats zero coherence. A stronger control models finite pulses, detuning, relaxation and readout on the same calibration. [Spin study](../../../foundations/local_dynamics/motion_phase/molecular_qutrit/README.md) |
| One SPT polarization row | The named rival fixes the same high local expansion rate. Under the alternative WMAP calibration ordinary physics also passes, χ² 44.91 versus 47.68 for the mass trial. The latter also borrows established transfer physics. [Calibration sensitivity](../../../cosmology/expansion_rate/acoustic/recombination/README.md) |
| Two J0348 rows | Two candidate mechanisms use one orbital decay record. In a later shared optical calibration the directional model and GR both give −241.08 fs/s. A changed stellar model can change the conclusion. [Optical controls](../../../gravity/compact_binary/strong_fall/moving_shell/stress/spectra/README.md) |
| Eight hydrogen rows | Two rules reuse the 33 Williams readings. Another pair scores the same three photon ratios against two references. The absolute metastable yields reuse photon counts. Some references are historical approximations. [Published rows](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/simulator/measurement-results.csv) · [Photon controls](../../../quantum/electron_current/collision_light/response/prompt_light/README.md) |

In two of the eight hydrogen cases the candidate passes the stated pointwise criterion despite a larger RMS residual. At 100 eV the normalized RMS errors are 9.47% for the candidate and 1.73% for the reference. For the 19.6 eV integrated channels they are 11.47% and 7.99%. A requirement that every point lie inside its own band can disagree with an average-error ranking. Show both and keep the original criterion.

If asked to defend one apparent advantage, I would examine the **55 eV delayed-to-prompt photon ratio** first. The extracted ratio is 0.0955 (+0.0042, −0.0046), the finite prediction 0.1015 and the Curtin comparator 0.1048. The comparator’s narrow miss depends on the scan, interpolation, polarization and detector assumptions. This is a useful stress test of the claimed advantage. It is too fragile to lead a funding case. [Source analysis](../../../quantum/electron_current/collision_light/response/prompt_light/README.md)

## A scientific result can be a failure

The [MESSENGER ranges](https://ssd.jpl.nasa.gov/dat/planets/messenger.txt) make a strong starting example. On the same 593 calibration passes and 220 later ranges, the original linear clock with universal metric free fall gives 8,516 m RMS versus 1.99 m for GR. The revised smooth exterior in the register agrees with GR on these shared inputs. Both original rows stay visible. The failure rules out a specific combination of assumptions. The recovery is a compatibility check. [Internal diagnosis](../../../synthesis/counterexamples/README.md)

The [8 December commitment](https://github.com/s0m3body-github/relative-infinity-project/blob/36c2c6bdb8db82746bcdbd981b5399e9ae87c615/repo/publication/2026-12-08-hydrogen-mixture.md#the-independent-michigan-test) says two scores were pending. The [9 December report](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/repo/publication/2026-12-09-michigan-hydrogen.md) shows that even the weakest mixture component overshot the 36° upper edge at fixed calibration. That rules out repairing this case by reweighting those three paths. The data were published years before the commitment. We should distinguish freezing a rule before scoring from a blinded prediction.

A [public clock forecast](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/README.md) predicts the second pulse gives a later return than the first by +0.02753343 GE/c⁵. Linearized GR shares the answer. The timing scale is exceptionally small. The easier optical heat measurements constrain the apparatus assumptions. The [J0651 study](../../../gravity/compact_binary/j0651/secondary/quadrature/README.md) gives another useful design exercise. The effect of a hypothetical new velocity measurement varies greatly with its outcome. Neither example establishes a distinctive prediction already verified by an independent team.

## Where to focus

### First scientific priority · Use one law across experiments

I would freeze a **single clock and gravity model**, with Mercury as its first rejection test and S2 as the test of two different observations. Keep the existing GR/SR parity milestone. The proposed deliverable is a derivation and a working executable that cannot silently switch rules between instruments.

The [stationary contact study](../../../foundations/local_dynamics/contact_clock/derivation.md) already gives a compact starting point. With N initial opportunities to supply a clock and N units of work per cycle, a transfer of b from supply to required work yields a rate fraction

$$
f=(N-b)/(N+b)=(1-u/2)/(1+u/2),\qquad u=2b/N.
$$

This is conditional on the transfer rule, a retained remainder and fixed endpoints. Two required successes give a different law with the same weak slope. The work functional in the study supplies an equation for a stationary load. It does not show that the calculated u equals GM/(rc²) for every material preparation. The identical form of the stationary Schwarzschild clock factor makes the distinction important. The exponential model used for S2 has a different stationary factor. A shared symbol cannot supply the physical derivation.

1. **Write a short mathematical specification.** Define the regional state, neighbour coupling, sign of work, propagation law, conservation tests, source, ruler, clock and detector. Give every parameter a unit, an independent calibration and an allowed range. Mark GR or quantum inputs that are still borrowed. Put each competing rule on a separate line.
2. **Derive a moving source and readout.** Derive or explicitly assume the spatial response and motion of a body, moving-clock rate, propagation delay and bending. If the motion equations or the observation rule must be imported from GR, record exactly where. Check the existing [moving-shell obstruction](../../../foundations/local_dynamics/README.md) before calling the extension universal.
3. **Keep one state history for different instruments.** Freeze all universal constants, code, error criteria and permitted nuisance parameters. Train each system’s initial conditions and instrument calibrations only on its declared calibration observations. The same physical parameters need to be common wherever they apply. Mercury and S2 have different masses, distances and initial states.
4. **Try to break it.** Retain the 220 late Mercury ranges, 13 station drift checks, S2 positions and spectra, the omitted-clock control and the flagged observation. Use the original acceptance tests. Report the first failing component and the numerical error budget. Require the 620 lunar returns as a check on moving self-gravity before extending the claim. A recovery in one system that loses another is a new competing rule.
5. **Decide the status.** Passing after inserting a GR law is a compatibility result. Recovering it from fewer assumptions with the same accuracy across readouts is a theoretical result worth presenting. A difference too small to resolve earns no empirical preference. Failure rejects the specific conjunction tested. These old observations are development and regression data.

### Make the central claim vulnerable

A particularly important issue for the founder is what the term *finite capacity* forbids. Let the changes in the two rates be R₁ = s h₁ and R₂ = s h₂. A local ratio measures h₁/h₂. Every positive common factor s cancels. An inaccessible global parameter can still be useful in the model. Reconstructing its absolute rate from those ratios is impossible without further input. More observers comparing the same ratio cannot remove this ambiguity. [Measured rate comparisons and their limits](../../../clocks/process_rates/README.md)

A serious test would derive a **minimum or signed differential effect** from a fixed coupling under specified operations. For example, specify two transitions and a common phase reference. Calibrate each operation separately and pin ordinary detuning, heating, pulse area, phase drift and crosstalk from independent channels. Then compare relative phase or transition counts under overlap and matched staggering. The same coupling has to predict the sign and amplitude for both channels across more than one load. Estimate parameter and experimental uncertainty jointly. If the admissible effect can always shrink to zero, that design gives a bound. It cannot falsify the full family.

Before exposing any new target, write down the complete allowed family, the observable, the controls, the uncertainty calculation and the observation that excludes **every** member. Require a second implementation to reproduce any exclusion. A revision outside that family gets a fresh name and a fresh test. The broad proposal remains unrefuted unless it logically entails the failed rule. A strong result would establish what all physically admissible versions must predict, including in an experiment nobody used to construct the model.

### Immediate public priority · Make the evidence easy to inspect

- Keep *Particle Love* as the feature after a permanent two-paragraph statement of the central question, current milestone and one unresolved problem. Link a short reviewer page, the exact source tag and a history of retired laws near the top. [Suggested reader copy](for-reviewers.md)
- Give each claim five fields. What was assumed? What was calibrated? What followed mathematically? What was actually measured? Which result would have forced a change? Label retrospective tests, model identities, conditional forecasts, external replications and unsuccessful transfers separately.
- Separate a scientific score from a software check. Preserve all original scores. Link successors and identify any that cannot be active together. Add a shared measurement ID, calibration ID, reference version and links to the strongest conventional comparator. A chart by source family is useful only after checking shared measurements across papers.
- Name the responsible author with consent and clarify individual contributions. Document AI roles in data extraction, derivations, research planning, code, analysis, writing and graphics. Record the human reviewer and the checks completed for each major claim. Leave any unreviewed item explicitly open. Never assign a percentage from memory or use an AI review as a credential. The current [citation record](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/CITATION.cff) credits the project collectively.
- Offer an external reviewer a specification and immutable data with expected results withheld during implementation. A fast entry point is the sign replay. The higher-value commission is an independent refit of Mercury or the S2 comparison, including the observation operator and calibration. Ask for public code and a signed report listing tolerances, disagreements and unresolved assumptions. A new review must be commissioned or volunteered by someone outside the project. No external parties were contacted here.

### When to seek a genuinely new prediction

An external observer need not build new apparatus. A collaborator can reserve an unreleased campaign or hold back existing data beyond the research team’s access. Freeze model equations, baseline, calibration, instrument response, interval coverage, nuisance parameters, exclusions, source revision and data cut before opening the target. Register a numerical forecast and the outcomes that favour each model, reject both, or remain inconclusive. An independently held target from existing data is a blinded reanalysis. For a claim of prediction before measurement, the dated record must also precede acquisition. [Center for Open Science guidance](https://www.cos.io/initiatives/prereg)

Proceed only after a sensitivity study shows that the predicted separation can survive apparatus and calibration uncertainty. If it cannot, retain the experiment for parity and choose a different target for distinguishing power. Keep evidence of prior exposure to public data. A release backed by this discipline could improve credibility even if the answer goes against Hajduch’s preferred law.

## Decisions for the founder

The most useful decision is which physical commitments survive a failed implementation. For example, is every material clock required to slow by the same factor under a fixed local load? If so, a verified composition-dependent discrepancy after all conventional effects would challenge that universality. If material dependence is permitted, the theory needs to determine it before the measurements are revealed. Both possibilities deserve tests. Choosing between them after seeing the result would make the premise harder to evaluate.

The founder also has to approve any personal attribution and be able to defend at least one derivation, its calibration and its strongest counterexample. An honest contribution statement distinguishes proposing the physical picture, writing an implementation, checking its equations and validating it experimentally. The draft makes no claim that a person has checked every line or that an outside group has validated the work.

**Publication decision.** A documentation update is justified now. A stronger physical claim should wait for a closed derivation, a genuinely new exclusion or an external result. An exploratory review can have a concrete deliverable today. The suggested grant figures in the supplied review have not been independently costed.
