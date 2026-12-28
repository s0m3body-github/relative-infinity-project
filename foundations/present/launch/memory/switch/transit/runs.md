# Evidence for the moving receiver

[Main results](README.md) · [Derivatives](derivation.md) · [Relative motion](internal.md) · [Dependency inventory](inventory.json) · [Earlier kinetic experiments](../runs.md)

The five earlier reductions and the public projection of the preceding architecture review matched the issued records. Timestamps below are GitHub push times on 28 December 2026 UTC. The working pins identify computations. The push receipts give the public design revisions. Each study has one dependent reduction.

| Design issued | Study | Working pin | Entries | Inputs, implementation and readings |
|---|---|---|---:|---|
| [16:23:13](push.json) | present-transit | `32603cb7` | 87 | [Plan](protocol.md) · [Timing](transit_study.py) · [Readings](transit.json) |
| [16:23:13](push.json) | present-deflection | `27619d2c` | 87 | [Same plan](protocol.md) · [Pointer](deflection_study.py) · [Readings](deflection.json) |
| [16:31:32](internal-push.json) | present-internal | `2ab44b43` | 87 | [Plan](internal-plan.md) · [Guided parts](internal_study.py) · [Readings](internal.json) |
| [16:36:38](mesh-push.json) | present-sweep | `8cfacaf0` | 122 | [Plan](mesh-plan.md) · [Refinement](sweep_study.py) · [Readings](sweep.json) |

## What to compare

The first two studies share every new release. The second uses the first one's stored data. The internal experiment uses new releases and separately reuses the first cohort as a control. The sweep holds the internal cohort fixed. It reuses 64 pairs at pitch 1/64 and eight pairs at 1/128. None of these replays creates an independent draw. The two sources in each pair remain ordered fresh, older. A key such as `64_1689_-74` encodes inverse pitch, distance in thirty-seconds and signed radial velocity in thousandths. Each score is a pair of correct and unresolved counts.

* [Axial contacts](transit.json) store both incoming energies, changes, their physical difference including the incoming imbalance, separately rounded readings and agreement of two integrators. A speed key is a percentage of nominal. The prefix `1` denotes a first-derivative constraint, `0` smooth endpoints alone, and `old` the previous harmonic pair. With fixed energy the velocity changes by varying inertia. The `mass` and `bias` controls change the kinetic energy at fixed mass. Only `bias` changes the second launch alone at fixed mass.
* The flag `["unstable","2"]` in the axial trials records a failed sufficient bound. The [stability row](deflection.json) independently finds witnesses. For the second-order design the axial matrix has a Rayleigh quotient of −1.13031 at track fraction 0.158203125, giving a negative direction for one of the opposite contacts. The transverse matrix divided by 32 has quotient −2.03773 at 0.05126953125. Taking a negative displacement with absolute hyperbolic tangent above 0.5 suffices for loss of positivity. For the first derivative the respective numerical lower estimates are 0.9340 and 0.9735. The second-order scores are deliberately absent. All primary forecasts remain separate from this rejection.
* [The transverse trials](deflection.json) retain each kick, longitudinal momentum, transverse displacement and preparation. The unit is nominal speed times momentum in units of $10^{-10}$. The meter receives only the kick. `angle` uses microradians. `shift` alters the initial lateral position by 0.005 track lengths. `low` gives one tenth the reserve at the same speed. `mirror` reverses the coupling while keeping the sign rule fixed.
* [Guided trials](internal.json) record the two lateral momenta, kinetic energies and the reduced impulse calculated independently. The three entry fields are forward speed, common sideways velocity and half the relative velocity in nominal speed units. The reported difference is formed before rounding. The signed maximum change under a boost is evaluated as an absolute value. The weak-gain check differs from linear theory by at most 0.00000237 detector units after dividing by gain.
* For [the sweep](sweep.json) inspect `audit.changed` for the two readings on each change relative to pitch 1/64. Each `lost` list retains every missed sign and undecided reading. The intersection uses the identities of the histories, including their preparation index within a pair.

The largest solver or step discrepancy was below 0.000123 for the two-arm trials per carrier, 0.000243 for deflection and 0.000365 for the guided design. The corresponding kinetic plus spring energy defects were below 0.000016, 0.000031 and 0.000033 detector units. These checks cover evolution after release. Numerical field convergence, detector precision and real preparation uncertainty are different questions.

## Reproduction

The portable verifier needs Python 3.12 and the standard library. The project schedules it as part of the full architecture review. It checks the stored records without integrating the trajectories.

```sh
python3 -S -m simulator.lab verify present-transit.v1 present-deflection.v1 present-internal.v1 present-sweep.v1
python3 -S -m unittest simulator.lab.test_clock_memory
```

For fresh numerical checks with NumPy and g++ supporting C++17, use each study's fixed archives. On the cluster the manifests split the trials before the reduction. A serial equivalent from the repository root follows. Inspect both the individual flags and the forecast flags from the reduction.

```sh
mkdir -p build/impact
python3 - <<'PY'
from foundations.present.launch.memory.switch.transit import transit_study, deflection_study
from foundations.present.launch.memory.switch.transit import internal_study, sweep_study
for study in (transit_study, deflection_study, internal_study, sweep_study):
    rows = {k: study.evaluate(k) for k in study.PARTS}
    print(study.__name__, {k: z["flags"] for k, z in rows.items() if z["flags"]})
    print(study.review(rows))
PY
```

## Simulator checks

The [completed review](regression.json) at `c8e7c91d` passed all 1,073 simulator tests with no skips, errors or unexpected successes. All 59 contracts ran. Both historical preparations and their priority checks retained existing measurement discrepancies, so the final review records a scientific gap. The stage-survival preparation matched all 261 baseline case digests. The ideal preparation matched 258, with the [known arithmetic variants](../../../../../../simulator/lab/arithmetic.md) at the Stanford narrow Bragg phase, three-cloud gravity phase and tungsten source. No assumption replacement received credit.

The four physical studies completed all 383 scheduled entries. The repeated flags for the second-derivative setting refer to the same rejected design. They should not be counted as independent failures of the primary detector. Both individually scored speed forecasts and the subsequent internal and refinement forecasts passed.

The portable review at working revision `c8e7c91d` independently reconstructed all 126 joint passes, both unresolved histories and zero changes in rounded classification. It also checked the earlier failed forecasts. The 140 study tests passed. The two measured reports matched the [preceding clock checkpoint](../regression.json) including their complete report hashes. Each covers 261 cases and 9,284 observations. Both retain 132 joint passes, 83 joint gaps, 33 reference-only passes and 13 candidate-only passes. The three known floating-point differences in the ideal preparation relative to the older register remain visible. These new clock calculations are mathematical tests.
