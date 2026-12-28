# Reproduce and change an experiment

[Architecture](../../ARCHITECTURE.md) · [Verification record](review.md) · [Experiment contracts](specs) · [Measured cases](../measurement-results.csv)

[Physical assumption matrix and replacement tests](assumptions.md) · [Frozen definitions](specs/assumptions.v1.json)

[Audit the frozen register](../register-audit.md) for record counts, shared predictions, criterion dependence and requirements for a future held-out comparison. The [profile](register_profile.py) reads the archived table independently of the replays below.

## Portable checks

The [clock-memory studies](../../foundations/present/launch/memory/switch/README.md) add ten mathematical contracts. The [portable checks](clock_memory.py) rescore archived records, including the first wrong work sign, the length correction and differential energy readings. Use `python3 -S -m simulator.lab verify present-work.v1 present-crossing.v1 present-length.v1 present-return.v1 present-spectrum.v1 present-balance.v1`. The [flight guide](../../foundations/present/launch/memory/switch/runs.md) covers fresh generation separately.

The [launch-speed experiments](../../foundations/present/launch/memory/switch/transit/README.md) add four more mathematical contracts. Use `python3 -S -m simulator.lab verify present-transit.v1 present-deflection.v1 present-internal.v1 present-sweep.v1`. The last check reads two archives to identify exactly which histories survive at all nine speed and pitch combinations. [Study records](../../foundations/present/launch/memory/switch/transit/runs.md)

For the [two-record gate and three sliders](../../foundations/present/launch/memory/switch/transit/veto/README.md) use `python3 -S -m simulator.lab verify present-veto.v1 present-guide.v1 present-origin.v1`. The last check independently sweeps the centred momentum triples with decimal integers. It keeps the half-unit sign reversal and the failed margin at pitch 1/96. [Study records](../../foundations/present/launch/memory/switch/transit/veto/runs.md)

The [travel and delayed-copy experiments](../../foundations/present/launch/memory/switch/transit/coast/README.md) add two mathematical checks. Run `python3 -S -m simulator.lab verify present-coast.v1 present-synthesis.v1` to rescore the arms with their phases aligned, check all signed Fourier moments and recover the two words from 64 individual contributions. [Study records](../../foundations/present/launch/memory/switch/transit/coast/runs.md)

From the repository root with Python 3.12, an external reviewer can inspect the contracts and replay selected calculations using only the standard library. The project cluster runs these commands through [architecture-review](../../rip_queue/studies/architecture-review.json).

```sh
python3 -S -m simulator.lab lint
python3 -S -m simulator.lab list
python3 -S -m simulator.lab cases madison-strontium-clock-gradient
python3 -S -m simulator.lab verify
python3 -S -m simulator.lab verify emitter-stability.v1 emitter-frame.v1
python3 -S -m simulator.lab verify radial-exterior.v1
python3 -S -m simulator.lab intervene radial-inverse.v3 --replace-with radial-harmonic.v3
python3 -S -m simulator.lab verify transverse-stress.v1
python3 -S -m simulator.lab verify maxwell-clock.v1 maxwell-pitch.v1
python3 -S -m simulator.lab verify bound-dressing.v1 bound-components.v1 interval-readout.v1 interval-switch.v1
python3 -S -m simulator.lab verify internal-transfer.v1 scale-medium.v1 scale-direction.v1 scale-doublet.v1
python3 -S -m simulator.lab verify scale-odd.v1 scale-plane.v1 scale-arrival.v1 scale-wait.v1
python3 -S -m simulator.lab verify scale-cavity.v1 scale-recoil.v1 scale-flow.v1 scale-fringe.v1 scale-resolution.v1
python3 -S -m simulator.lab verify scale-chain.v1 scale-pump.v1 scale-uniform.v1 scale-uniform.v2
python3 -S -m simulator.lab verify scale-copies.v1 scale-transfer.v1 scale-transfer.v2
python3 -S -m simulator.lab intervene minimal-scalar-stress.v4 --replace-with improved-scalar-stress.v4
```

`lint` checks the archived digests, declared paths, trial coverage, dependency graph, selected module import rules, measurement register and scheduler definitions. The public checkout contains the operator recipe descriptions but omits their deployment code. The structural report identifies those exceptions. The import rules are static engineering checks. They do not prove physical isolation.

`verify` reports the reproduction method for each study. A reproduction can succeed while a physical comparison returns `GAP`. A changed control, unresolved decision, missing receipt or broken input hash fails the check. The original paper or laboratory data must be checked separately against the published extraction.

| Experiment | Work performed | Control retained |
| --- | --- | --- |
| [Ion clocks](specs/emitter-ring.v1.json) | Reintegrate two continuum angular densities with composite Simpson and three-point Gauss rules. Compare both against archived finite-grid readings and the conventional lifetime. | Laboratory-only coupling misses both measured clocks. The two rest calibrations for the second ion use one observation. |
| [Microwave scattering](specs/mirror-hoi.v1.json) | Recompute four comparisons and compare every signed residual with its archive. | Coherent-power discrepancy and the original photon-correlation discrepancy. |
| [Binding transport](specs/emitter-transport.v1.json) | Check the archived 120-case grid and 720 perturbations. | Preserve the earlier coarse slope failure in the [original ledger](../../quantum/electron_current/radiation/moving/transport/records/README.md). |
| [Stability](specs/emitter-stability.v1.json) | Inspect the negative squared frequencies and rescore the filter and hopping controls using decimal arithmetic. | The additional filter-only check failed. The combined forecast passed. |
| [Two frames](specs/emitter-frame.v1.json) | Rescore 36 frame and current comparisons across six configurations. | Keep one retrospective configuration separate from the five withheld ones. |
| [Binding stress](specs/emitter-stress.v1.json) | Check signed stress, the scalar zero, curvature and electric controls. | Omitting the contact violates stress conservation. |
| [Parity splitting](specs/emitter-splitting.v1.json) | Reconstruct the signed slopes from 504 archived doublets. | Retain the failed volume check at transfer 2.65. |
| [Clock interval](specs/emitter-interval.v1.json) | Reconstruct the two signed intervals and check the larger ring. | Both original 24 to 48 site comparisons missed their pitch tolerance. |
| [Pitch refinement](specs/emitter-pitch.v1.json) | Check eight comparisons of prepared strengths and source corrections. | Changing the prepared material alone leaves nearly the full error. |
| [Emission directions](specs/emitter-angle.v1.json) | Reintegrate both hemispheres, the rates and signed residuals. | Opposite beams pooled without direction labels conceal the distinction. |
| [Lapse and strain](specs/emitter-metric.v1.json) | Reconstruct the two responses from 147 archived doublets. | Freezing the contact breaks the small-strain prediction. |
| [Interval stress](specs/bound-interval.v1.json) | Difference the two exchange sectors in 126 signed doublets. | Preserve the earlier failed pitch comparisons and the frozen strain. |
| [Bound clock](specs/bound-beat.v1.json) | Check four relative phases, a switched bias and receiver populations. | Identity, no contact, dephasing and disturbance. |
| [Held and released levels](specs/bound-fall.v1.json) | Extract rates from held phases and motion from centroids. | Fixed conversion reverses the clock shift and leaves only a small acceleration difference. |
| [Neutral source](specs/bound-source.v1.json) | Verify static packet forces and range, and bracket positive density couplings with rational arithmetic. | The tuned pole fails composition and further strengthening loses stability. |
| [Source-driven clock](specs/bound-receiver.v1.json) | Restore the raw potential, check the signed minimax bound and reconstruct phases from the blank. | Preserve the opposite sign and nine coarse pitch failures. |
| [Finer clock and finite distance](specs/bound-refine.v1.json) | Check implicit derivatives, finer readings and projected elastic phases. | Each distance giving one clock the unit ratio fails on the other. |
| [Three radial stations](specs/radial-exterior.v1.json) | Reintegrate distances from saved station coordinates. Reconstruct the bending coefficients from signed angles. | Equal coordinate spacing fakes a signal. A two-check clock is optically degenerate with a different ruler. |
| [Transverse stress](specs/transverse-stress.v1.json) | Check longitudinal conservation, pressure moments, pole slopes and the Coulomb angular integral. | Omitting binding or field stress spoils balance. Keep the failed printed formula distinct from its proposed replacement. |
| [Photon and clock](specs/maxwell-clock.v1.json) | Recover the two projections at 91 inputs, the decimal bracket signs and 168 signed doublets. | Removing the finite self terms evades longitudinal balance. The first low-transfer clock grid misses its tolerance. |
| [Clock refinement](specs/maxwell-pitch.v1.json) | Compare 84 new doublets with the derivative on the same cyclic lattice. | Weaker fields alone leave the original pitch discrepancy. |
| [Induced binding](specs/bound-dressing.v1.json) | Compare all source directions, pole differences and signed minimax certificates. | The matched local contact changes in the wrong direction and the mode is massive. |
| [Two metric components](specs/bound-components.v1.json) | Reconstruct the signed lower and upper spectra at the fixed interval zero. | The finite-grid strain shrinks on refinement. Freezing the contact leaves a large shift. |
| [Standing receiver](specs/interval-readout.v1.json) | Extract both phase readings from the blank probabilities on four grids. | Every sudden preparation misses the original stationary tolerance. |
| [Gradual switch](specs/interval-switch.v1.json) | Bound the first-order transient using the smallest excitation frequency and total weights. | The linear switch still misses the bound in 104 cases after four cycles. |
| [Internal transfer](specs/internal-transfer.v1.json) | Recover the sourced derivatives and moving dispersion errors. | The original sign survives momentum transfer and the instantaneous kernel loses boost invariance. |
| [Common motion](specs/scale-medium.v1.json) | Check the free modes, signed re-solves and finite shell response. | A split graph changes the residue and a pin removes it. |
| [Shared doublet](specs/scale-doublet.v1.json) | Reconstruct the individual source ratios at four conversion values. | The unrestricted beat error grows inversely with the small gap. |
| [Direction and current](specs/scale-direction.v1.json) | Recompute 1,728 tensor numerators and the optical residuals. | No single scalar handles the null limits. Current-free and cubic controls disagree. |
| [Level couplings](specs/scale-odd.v1.json) | Vary the two vertices at fixed field cost. | A small differential coupling still fails at short distance. |
| [Planar radiation](specs/scale-plane.v1.json) | Check signed work and both integrated fluxes. | The original forward slope fails. Unpaired current has negative energy. |
| [Switched clock](specs/scale-arrival.v1.json) | Recover the splitting from four binary populations and bound the transient. | The fastest unrestricted switch fails at both times. |
| [Delayed clock](specs/scale-wait.v1.json) | Inspect every delay, both cutoffs and the cost of sampling. | Two successful readings hide 1,085 failures. |
| [Moving layer](specs/scale-cavity.v1.json) | Check the open channels and optimal second harmonic. | Rigid translation still leaks at radius 8. |
| [Support recoil](specs/scale-recoil.v1.json) | Recover field work and beat windows for four preparations. | The one-way coupling loses energy balance. |
| [Conserved flow](specs/scale-flow.v1.json) | Vary amplitude and compare local mechanical storage. | Equal total energy can give different outgoing waves. |
| [Readout operation](specs/scale-fringe.v1.json) | Recover the clock rate from the four binary distributions. | Ordinary mixing includes excited relative waves. |
| [Relative momentum](specs/scale-resolution.v1.json) | Compare four higher orders and two drives. | The opposite signs persist at 1,536 nodes. |
| [Linked faces](specs/scale-chain.v1.json) and [launcher](specs/scale-pump.v1.json) | Check energy, projected fractions and outgoing peaks. | The startup pulse survives a quiet late interval. |
| [Uniform pinning](specs/scale-uniform.v2.json) | Check the profile and both transferred and tuned leakage. | The [first elimination](specs/scale-uniform.v1.json) failed the joint equation. |
| [Two copies](specs/scale-copies.v1.json) | Extract the clock difference and account for odd counts. | Partial mixing can reverse the sign. |
| [Joint test](specs/scale-transfer.v2.json) | Compare the parity readings and mean shifts on the same histories. | The [first comparison](specs/scale-transfer.v1.json) divided by the emitter mass twice. |

## Full measurement replay

The [local shell and two-copy review](shell-review.json) covers 45 contracts, 230 definitions, 1,070 simulator tests and 140 study tests. All historical verdicts were unchanged. Stage survival matched all 261 baseline case digests. Ideal matched 258 and reproduced the known [native arithmetic variant](arithmetic.md). The [study ledger](../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/local/runs.md) keeps both faulty normalizations and the corrected evidence.

The [shell review](cavity-review.json) covers 38 experiments, 216 assumption definitions, 1,069 simulator tests and 130 study tests. Both preparations reproduced all 261 case digests and complete reports. The [run record](../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/cavity/runs.md) distinguishes a source chosen for zero radiation, the physical kick and the calibrated detector.

The [signal review](signals-review.json) covers 33 contracts, 203 assumption definitions, 1,068 simulator tests and 119 study tests. Both preparations reproduced all 261 case digests and their complete reports. The [run record](../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/signals/runs.md) separates the later actuator experiments and their numerical corrections from this review.

The [collective field review](collective-review.json) covers 29 contracts, 192 assumptions, 1,067 simulator tests and 107 study tests. The two complete reports match [known arithmetic variants](arithmetic.md#whole-register-control), with 258 of 261 case digests equal to the binding checkpoint in each. The [study record](../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/runs.md) keeps the incorrect count after a cut and the shorter-distance discrepancies.

The [binding and receiver review](dressing-review.json) covers 25 contracts, 178 assumptions, 1,066 simulator tests and 93 study tests. Both preparations reproduced [known arithmetic variants](arithmetic.md#whole-register-control), with 258 of 261 case digests equal to the binding checkpoint and unchanged scores. The [study record](../../quantum/electron_current/radiation/moving/transport/stress/clock/dressing/runs.md) keeps the empty launch, 120 sudden misses and the separate finite switching test.

The [Maxwell and clock review](maxwell-review.json) covers 21 contracts, 168 assumptions, 1,065 simulator tests and 82 study tests. Both preparations reproduced all 261 case digests. The [run record](../../quantum/electron_current/radiation/moving/transport/stress/transverse/maxwell/runs.md) retains the original signed discrepancy and the finer result.

The [transverse review](transverse-review.json) checks 17 experiments and 153 assumptions. The [run record](../../quantum/electron_current/radiation/moving/transport/stress/transverse/runs.md) distinguishes new integrations, the first failure and the portable archive verification.

The [radial review](radial-review.json) checks 16 experiments and 143 assumptions. It retains two known arithmetic variants of the complete reports. The [station study](../../gravity/orbits/radial/runs.md) separates the fresh integrations from the archive checks and records the failed receiver preparation.

The [clock and source review](bound-review.json) checks 15 experiments and 133 assumptions. The [reproduction guide](../../quantum/electron_current/radiation/moving/transport/stress/clock/runs.md) separates four new integrations, the subsequent archive checks, the rational source certificate and failed review attempts.

Use the [simulator environment](../README.md) for studies with additional dependencies. These commands illustrate the public interface. Researchers using the project infrastructure submit the study through the scheduler.

```sh
python3 -m simulator.lab register ideal --case swap-revival
python3 -m simulator.lab register ideal
python3 -m simulator.lab register stage-survival
```

A single case returns its report with signed residuals. A complete run checks both verdicts, the source, criterion and count at each ID. It emits SHA-256 digests of the normalized JSON for each case and the complete ordered report. All clients use the same [named providers](providers). The scheduler compares one run per preparation to the archived reports and the independent priority register. A recognized second numerical variant retains a strict `GAP` with the changed IDs. An unknown combination of full and individual digests stops the review. The four microwave cases remain a supplement.

The [historical table](../measurement-results.csv) gives a publication URL or a list of URLs in 13 cases where the original executable report supplies a source description. The [exact report captions](specs/source-labels.json) come from the original dispatcher. The catalogue retains both fields as `source` and `report_source`. The table and the captions have separate digest checks. A different caption still fails verification.

## Trace a change

```sh
python3 -S -m simulator.lab plan scalar-pole
python3 -S -m simulator.lab plan simulator/lab/models.py
python3 -S -m simulator.lab plan quantum/electron_current/radiation/moving/transport/precision.py
```

The `scientific` section follows declared inputs, assumptions and predecessor experiments into their evidence files and publications. The `scalar-pole` query reaches the transport, stability and frame studies. The wider software search follows imports into potential tests, named providers, recipes and studies. A common reporting function can require several tests even when only one claim changes. Evaluate indirect file reads and dynamic dispatch manually. Review every entry in `awaiting_scientific_classification`, including those also in `software_mapped`. The narrower `unmapped` list contains changes absent from both graphs. The planner makes no submissions.

A name like `scalar-pole` always resolves to `scalar-pole.v1`. New definitions belong in a new pinned assumptions file. Issue a new experimental version to use a changed meaning. Leave old definitions in place. Follow the [versioning procedure](assumptions.md#changing-an-assumption).

## Replacing a model

The [ion adapter](ions.py) supplies the cooler factor and rest-time calibration to a coupling, an averaging method and an independent time-dilation reference. They have no measured lifetime argument. Only the scorer receives that target. For direction cosine $x$, let $d=1-\beta x$. The respective densities averaged over $[-1,1]$ are $1/(\gamma^3 d^2)$ and $1/(\gamma^5 d^4)$. Their analytic means are $1/\gamma$ and $(4\gamma-1/\gamma)/3$. Both quadratures use 1,024 and 2,048 panels. A relative discrepancy above $10^{-9}$ against refinement or the analytic rate stops the calculation.

The signed residual is predicted minus measured. The decision margin is twice the propagated combined error minus the absolute residual. The implementation also checks the linear error sum. It refuses to decide if the numerical allowance reaches either margin. This allowance compares refinements and an analytic limit using floating-point arithmetic. It is an engineering check, without a rigorous rounding enclosure. The replay covers tabulated rest times and the low-frequency limit. The earlier finite-mass, spectroscopic and high-frequency checks remain in the [original study](../../quantum/electron_current/radiation/moving/runs.md).

To add an alternative, write its adverse test first and keep both existing functions. Supply the same preparation, integration rules and criteria. Record the added and removed assumptions in the [inventory](specs/assumptions.v1.json). The [comparison](validation.py) reports costs and lost settings. An eligibility flag invites further review. Scientific simplification requires a separate joint test.

## Adding studies

* Give each experiment a versioned specification in [specs](specs). State its scope, kind, measurement or mathematical benchmark, parent studies, receipt, input paths, assumptions and evidence digest. Keep prior versions and the original bytes of their inputs recoverable.
* When retiring Python sources pinned by a study, put their issued bytes at their recorded names inside `simulator/lab/issued/<study-id>.zip`. The [microwave snapshot](issued/mirror-hoi.v1.zip) is a Git archive of three files from [the last paired review](https://github.com/s0m3body-github/relative-infinity-project/commit/e468f0138bc2bef11bba999172c09d7e37258ce7). The verifier hashes members without extracting or running them. It rejects duplicate or unrecognized files and checks protocols, receipts and declared inputs directly on disk. Exercise the active implementation against the original scientific controls.
* Define the portable adapter in the domain or in [experiments.py](experiments.py). Register only explicit code. Do not execute paths supplied by a dataset. The archive adapter expects a complete trial set and a dependent review. When the original review failed a comparison, preserve its labels as `expected_review_flags` and independently test that failure against the readings. Losing the failure must break the replay. Add a separate adapter and tests for a different archive format.
* Keep the historical 261 cases frozen. A new measured case enters a supplement or a new version of the register. Use a named provider in [providers](providers). Route by case ID, check the returned identity and test both preparations.
* Keep scheduler and machine configuration outside the calculation. Store ordinary outputs under `build/`. Publish the selected evidence, review decisions and reproducible commands alongside the study.
