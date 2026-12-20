# How we test a physical rule

Read [the evidence audit](evidence/README.md) alongside the table. It lists every original reference-only case, identifies later attempts, explains the incompatible hydrogen intervals and checks both preparations. [How to register a future prediction](evidence/prediction.md) · [What the authors checked](evidence/contributions.md)

An experimental record gives the simulator a concrete job. The case specifies what the apparatus prepares, what it measures, how precisely it measures it, and which inputs come from separate controls. The current suite uses published observations retrospectively. Where a fit reserves measurements for scoring, the records were already public and the reserved portion stays out of that calibration.

1. Define the observable, the preparation, and the criterion before scoring a candidate update. A mathematical counterexample can test a proposed rule before an experiment is available.
2. Run the finite prediction and the appropriate standard reference on the same recorded settings and calibration. When a dataset includes a held-out segment, use the calibration segment to fix the inputs.
3. Save both predictions, both signed residuals against the observation, and their direct difference. Compare the differences with numerical bounds and measurement uncertainty.
4. Keep a reproducible miss in the suite. Change one physical assumption at a time and replay the cases to check what the change explains and which earlier predictions it preserves.

The executable description gives a derivation a precise starting point. It supplies the state variables, the update, the quantities it conserves, and the record the apparatus reads. These can be written as equations and checked against independent limits and counterexamples. A measured match constrains the rule under the stated assumptions. Deriving its domain and extending it to a new observable are further tests. [Simulator core and result table](../../simulator/core.md#standard-predictions-on-the-same-inputs)

## A replay can succeed with an experimental discrepancy

The [rubidium calculation](../../quantum/energy_exchange/excitation_time/methods.md) compares seven signed ratios using the experimenters’ integration windows. It uses observation minus prediction in units of the reported statistical error. The 252 phase samples also shown are drawn from the same measurements. The [caesium study](../../quantum/energy_exchange/caesium_return/README.md) uses prediction minus observation when comparing probability curves. In both studies the threshold of two errors applies separately to each reading.

The software checks that a new run reproduces the saved values, including the disagreements. A green software check says nothing by itself about agreement with nature. These follow-ups leave the [dated register](../../simulator/measurement-results.md) unchanged.

## What goes into a prediction

For a distance or phase comparison, specify which bodies are supported or released, the reference frame for any simultaneous positions, the signal path, and the events at which one instrument is read. Changing coordinates must preserve that reading. Changing a physical preparation can change it.

| Worked check | Supplied information and assumptions | What gets scored |
| --- | --- | --- |
| Lift one optical clock 33 cm | Nominal Earth radius and surface gravity, a spherical stationary model, and the height difference. The reference uses the stationary Schwarzschild clock ratio. | The fractional frequency increase and its signed difference from the measured shift. [Chou and colleagues, Fig. 3](https://doi.org/10.1126/science.1192720) |
| Prepare two photons in a microwave cavity | The transmon and cavity preparation, a separately fitted resonant swap rate, and square-pulse approximations to two delivered intervals. The stage-survival trial uses the one-photon preparation to set its efficiency. The standard reference uses the Jaynes–Cummings ladder. | The two target overlaps obtained from separate Wigner and characteristic-function readouts. Both predictions retain a gap under the case criterion. [Valadares and colleagues, Fig. 3](https://doi.org/10.1038/s41467-024-50201-7) |

In Florence, moving tungsten masses changed the phase difference between two falling rubidium clouds. The measured phase was **0.547870 ± 0.000063 radians**, where the quoted uncertainty is statistical. Replacing point samples by a model of the selected clouds’ widths raises the calculated phase from **0.546630** to **0.546938 radians**. That change is about 4.9 times the statistical uncertainty. The same geometry gives both weak-gravity calculations essentially the same phase. Missing cloud correlations and apparatus geometry limit what their common residual can tell us about gravity. [Apparatus assumptions and residuals](2026-12-03-clock-and-gravity.md#atoms-near-tungsten) · [Experimenters’ analysis](https://doi.org/10.1098/rsta.2014.0030)

## What the Regge clock assumes

The GR reference uses a four-dimensional spacetime with a Lorentzian metric $g$. With signature $(-,+,+,+)$, an ideal clock on a timelike path accumulates $c^2 d\tau^2=-g_{\mu\nu}dx^\mu dx^\nu$. In vacuum, light rays follow null geodesics in the geometric-optics limit. Einstein’s equations, the matter model, and the initial and boundary data determine the geometry for a specified problem. Finite-element methods can approximate such continuum solutions. The accuracy depends on the equations, the mesh and the observable. [A numerical GR example](https://arxiv.org/abs/2410.00265)

The mass-loaded model uses Regge’s construction. Signed edge intervals specify flat four-dimensional cells. Each interior triangle contributes its area times its signed deficit angle to the curvature part of the action. We hold the outer rods fixed, vary the interior edges and couple the mass to its elapsed proper time. The empty reading calibrates the volume coefficient. On the regular four-sector boundary, a quadratic in mass then reproduces the time-refined clock reading within **0.000174 clock units** over the tested loads. This bounds the arithmetic shortcut inside the prescribed gravity and matter laws. Deriving those laws from the proposed local exchanges is a further physical question. [Regge’s original construction](https://doi.org/10.1007/BF02733251) · [Clock, equations and error certificate](../../foundations/local_dynamics/free_clock/blocking/README.md)

Changing the boundary provides a control. Keep the full load, the four cells, the calibrated empty reading and the mean squared ring-rod length fixed. Six ring rods of squared length 8 give a loaded count of **2.912806372**. Giving the three opposite pairs squared lengths 6, 8 and 10 gives **2.908394007**. The measured quantity in a laboratory comparison would need its own preparation and uncertainty. These two counts come from solving the model. [Both boundary calculations](../../foundations/local_dynamics/free_clock/blocking/results/shape.json)

The simulator records numerical error, each model’s signed difference from the observation, and the direct difference between predictions. When two predictions coincide, a shared pass checks their common prediction at the stated precision. To distinguish the underlying laws, the instrument must resolve a difference that survives the uncertainties in the preparation and readout. [Runnable examples](../../simulator/examples.py) · [Paired scoring](../../simulator/comparison.py)
