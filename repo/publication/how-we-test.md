# How we test a physical rule

An experimental record gives the simulator a concrete job. The case specifies what the apparatus prepares, what it measures, how precisely it measures it, and which inputs come from separate controls. The current suite uses published observations retrospectively. Where a fit reserves measurements for scoring, the records were already public and the reserved portion stays out of that calibration.

1. Define the observable, the preparation, and the criterion before scoring a candidate update. A mathematical counterexample can test a proposed rule before an experiment is available.
2. Run the finite prediction and the appropriate standard reference on the same recorded settings and calibration. When a dataset includes a held-out segment, use the calibration segment to fix the inputs.
3. Save both predictions, both signed residuals against the observation, and their direct difference. Compare the differences with numerical bounds and measurement uncertainty.
4. Keep a reproducible miss in the suite. Change one physical assumption at a time and replay the cases to check what the change explains and which earlier predictions it preserves.

The executable description gives a derivation a precise starting point. It supplies the state variables, the update, the quantities it conserves, and the record the apparatus reads. These can be written as equations and checked against independent limits and counterexamples. A measured match constrains the rule under the stated assumptions. Deriving its domain and extending it to a new observable are further tests. [Simulator core and result table](../../simulator/core.md#standard-predictions-on-the-same-inputs)

## What goes into a prediction

| Worked check | Supplied information and assumptions | What gets scored |
| --- | --- | --- |
| Lift one optical clock 33 cm | Nominal Earth radius and surface gravity, a spherical stationary model, and the height difference. The reference uses the stationary Schwarzschild clock ratio. | The fractional frequency increase and its signed difference from the measured shift. [Chou and colleagues, Fig. 3](https://doi.org/10.1126/science.1192720) |
| Prepare two photons in a microwave cavity | The transmon and cavity preparation, a separately fitted resonant swap rate, and square-pulse approximations to two delivered intervals. The stage-survival trial uses the one-photon preparation to set its efficiency. The standard reference uses the Jaynes–Cummings ladder. | The two target overlaps obtained from separate Wigner and characteristic-function readouts. Both predictions retain a gap under the case criterion. [Valadares and colleagues, Fig. 3](https://doi.org/10.1038/s41467-024-50201-7) |

The code records the numerical error of the finite update in its own units. The measured result additionally depends on the preparation, calibration, physical law, and detector. Agreement between predictions and agreement with the measurement are reported separately. A pass refers to the criterion in the specific case. [Runnable examples](../../simulator/examples.py) · [Paired scoring](../../simulator/comparison.py)
