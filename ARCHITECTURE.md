# Relative Infinity™ simulator architecture

A change to a physical law should be easy to test and hard to hide. Start from a measured quantity, trace its prediction to its inputs, replace one assumption and compare the resulting signed readings. Keep the old result available to challenge the replacement.

[Run the verification tools](simulator/lab/README.md) · [Research programme](simulator/programme.md) · [Measurement register](simulator/measurement-results.md) · [Review evidence](simulator/lab/review.md)

## State, order and physical access

An objective state exists independently of which records a particular observer can acquire. Describe the regions, physical influences and state on a slice or a causally closed set of events. [Hajduch’s objective present](foundations/present/README.md) is a candidate structure to test. No number of dimensions, global ordering, rest frame or universal rate follows from selecting a data structure.

Keep the inspector of the joint dynamics separate from the [physical observation and inference interfaces](simulator/observation.md#the-view-from-the-simulator). Every clock offset requires a preparation. Represent delayed samples, outgoing signals, retained copies, failures and unused inputs. A simulator that sets clocks together on one privileged slice supplies an initial condition. An apparatus claiming this ability needs a physical implementation.

For order-sensitive changes, use the [causal circuit checks](simulator/causal.py) or a justified extension. Hold preparation and physical inputs fixed. Check enabledness, every relevant exchange of incomparable updates, equality at common cuts and all allowed future observations. A shared mutable resource, execution log or random generator can introduce an unintended influence. Reject controllable early changes in local outcome, timing or failure laws under a claimed propagation bound. Compare joint records again after communication. Track any removal and its limits in the [dependency inventory](foundations/present/inventory.json).

## Universal interactions and binding energy

Every proposed universal interaction must explain how it couples to the energy of the interactions that bind matter. Derive the response of the binding term alongside the constituent terms. Keep a prescribed rescaling as a calibration control. With one fixed source and the same composite preparations, compare the level splitting, mean rest energy, inertia, free fall and active source strength. Change composition and distance before claiming transfer. Account for moving energy, stress and the support or field carrying the reaction. Record any missing vertex, imposed correction, independent range adjustment or stability failure explicitly.

The [source-driven clock](quantum/electron_current/radiation/moving/transport/stress/clock/response/README.md) shows why. An attractive potential can give a unit clock response at a selected distance while a different clock there responds with the opposite sign.

## Two paths through the simulator

```mermaid
flowchart TD
    P[Independent preparation and calibration] --> L[Physical law]
    L --> D[Evolution or rate]
    S[Numerical method] --> D
    D --> R[Accessible physical record]
    R --> I[Inference]
    R --> C[Comparison]
    P --> B[Calibrated reference]
    B --> C
    T[Measured target and uncertainty] --> C
    C --> V[Versioned evidence and adverse controls]
```

A simulated observer obtains its record by interacting with its surroundings. The [observer interface](simulator/observation.md) selects the observer state after a common evolution, reads its memory and restricts inference to that record. A physical implementation of inference must itself participate in the evolution. A measurement replay can instead use an external reduction, as the ion example does. Its scoring routine has access to the experimental target. The prediction functions receive only the independent preparation.

## What lives where

| Responsibility | Entry point | Boundary |
| --- | --- | --- |
| Scientific question and original evidence | [Research](research.md) and each domain study | Keep the measured record, protocol, forecasts, failed attempts and original reproduction paths together. |
| Preparation and observable contracts | [Typed values](simulator/lab/contracts.py) | Pass explicit immutable values into each calculation. Keep units on the experiment record. |
| Laws and numerical methods | [Models](simulator/lab/models.py) and [solvers](simulator/lab/solvers.py) | Swap a physical coupling without changing the angular integrator, or change the integrator at fixed coupling. |
| Observation, inference and validation | [Physical observer](simulator/observation.py), [lifetime reduction](simulator/lab/observation.py) and [scoring](simulator/lab/validation.py) | Separate information available to the observer from the analyst's controls. |
| Reference predictions | [Kinematic reference](simulator/lab/references.py) and domain providers | Apply the same inputs, units and decision rule to each proposed law and reference. |
| Experiment identity | [Versioned specifications](simulator/lab/specs) and [named providers](simulator/lab/providers) | Each active measurement ID resolves to one callable. Select a case by name. Archive order is used only to reproduce prior reports. |
| Provenance and change review | [Catalogue](simulator/lab/catalogue.py) and [dependency index](simulator/lab/index.py) | Track scientific assumptions separately from software imports. Report missing assignments. |
| Execution | [Study definition](rip_queue/studies/architecture-review.json) and [queue adapter](rip_queue/architecture_review.py) | Jobs and receipts stay outside the portable calculation. All research runs use the shared scheduler in the project environment. |
| Publication | [Catalogue](repo/publication/catalog.md) and study ledgers | Cite the exact forecast, preparation, revision and evidence. Keep released editions reproducible. |

## Measurement registry and evidence

The [named registry](simulator/lab/providers) is the sole dispatch path for the 261 historical comparisons. The simulator, command line, laboratory tools and scheduler use it. A name selects the calculation. The published table determines the output order. Each preparation is compared against the archived case and aggregate digests, including signed residuals. The [last paired review](quantum/electron_current/radiation/moving/transport/stress/records/README.md#measurement-register-at-this-checkpoint) checked the original implementation before retirement.

Maintain one active layout. Move callers and documentation with the implementation. Preserve historical results through immutable records, source digests and pinned Git revisions. The [verification guide](simulator/lab/README.md#adding-studies) describes how to preserve issued source files when the live implementation changes.

The [physical assumption matrix](simulator/lab/assumptions.md) connects every historical case to at least one justified assumption. It identifies a challenge for each of the 33 cases passed only by the calibrated reference. This first pass includes apparatus choices and calibrations. A link calls for review. Necessity and completeness require separate tests. The original [two-clock inventory](synthesis/consolidation/world/relational/inventory.json) keeps its two explicit measurement links.

The [versioned studies](simulator/lab/README.md#portable-checks) cover ion clocks and directions, microwave comparisons, binding, clock motion, neutral sources and the static radial exterior. [Changing a law](simulator/lab/assumptions.md#controlled-interventions) reports fixed inputs, changed predictions and outstanding comparisons. For example, [changing the ruler](gravity/orbits/radial/README.md) holds the clock and central load fixed. The same operational spacing places the other stations at different coordinates. The archive verifier independently checks the spacing from the saved geometry.

The [planner](simulator/lab/index.py) reports scientific and software coverage independently. A known file can still await scientific classification. Qualified assumption IDs preserve the meaning of older predictions. Unqualified terms in issued studies always denote version 1. The [verification record](simulator/lab/review.md) distinguishes new calculations, fresh provider replays and checks of archived data.

## Change policy

1. Work on `main`. Synchronize before editing and again before publishing. Keep the published forecasts and datasets verifiable. Keep disposable runs, plots and checkout material in ignored `build/`.
2. Fix the physical preparation, calibration, target, uncertainty, applicable domain and rejection test. Timestamp prospective forecasts before testing. Write the adverse test first.
3. Put new physical calculations beside their domain. Give each new study a stable ID and a portable adapter. Keep imports pointing from execution toward the calculation. The [structural check](.github/workflows/structure.yml) checks published files, import boundaries, queue definitions and existing versioned specifications.
4. Review the [impact plan](simulator/lab/README.md#trace-a-change). Verify the affected studies and their controls. Compare all historical cases in both preparations when changing a shared rule. Retain both the initial failure and the successor.
5. For a simplification, account for assumptions, fitted parameters, exceptions, apparatus, preparation, precision, energy and momentum, duration, robustness and reuse. Mark unknown costs explicitly. A successful test of one apparatus grants no credit toward a joint physical theory until the same mechanism passes the other required observations.

## What a successful review establishes

A completed job establishes execution. A successful regression establishes reproduction within specified tolerances. An empirical comparison tests its stated prediction. A mathematical control can refute a mechanism even when its fitted readings pass. External confirmation, a common law across experiments and evidence for new physics each require separate work.
