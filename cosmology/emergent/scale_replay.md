# Signed histories at increasing scales

[Fixed extrapolations](scale_forecast.md) · [Original apparatus](replay_findings.md)

Recreate the same autonomous additive scalar source at its original scale, sample its even log mass, and prescribe the stretched field to each test clock. Preserve the bare initial clocks at central mass 0.9 and the original source emission windows. A second pair replaces the 0.85 clock by the rounded matched angle 1.29877495384. Keep the 0.60 reference in common. There is no reciprocal action of these test clocks on the prescribed field.

For tractable checks through 128× use an alternative solver in a finite periodic region around the detector. This changes radiation returns. The long source-scale path defining radar remains the original path through the periodic prescribed field, with endpoints assumed to carry identical clocks. Echoes inferred this way use an ideal relay. They do not measure transport inside the shorter numerical clock region. The previous whole-ring replay takes priority where comparisons differ. Test the detector length, source resolution, time step, short-wave damping and local matter mesh separately.

Propagate the reflection-related component \(v(x)=u(-x)\) with sixteen-order centred differences, a controlled high-frequency filter and RK4. Rotate out \(\cos(a)\int m(t,0)\,dt\), retaining both the residual phase and the accumulated integral. Use cubic interpolation on the even spatial log field. Interpolate mass between four consecutive times with reflection at launch. Compare to the earlier log-linear time interpolation in interpreting small discrepancies. No equilibrium or curvature response is built into the evolution.

Report signed calibrated intervals in ppm, the same signals as before and the RMS and phase sign changes when comparing s² and s⁴ scaled histories. Keep the change in each numerical control. An apparent power law requires consistent histories as well as controlled resolution. Early preparation excitations can conceal the slow response. This test includes them.

## Timing sensitivity

The first join required identical source timestamps on all machines. The [failure and audit trail](runs.md#clock-geometry-and-reciprocal-scaling) preserve that test. Use exactly the stored phase values and consider moving only the second clock's interval boundaries to the reference times. If its interpolated absolute phase speed is bounded by 2, the relative error in its increment is bounded by twice the sum of the endpoint shifts in physical time divided by the recorded positive phase increment. Let this bound be e for an interval and e₀ for calibration. The absolute error in the calibrated ratio r is bounded by |r|(e+e₀)/(1−e₀). This assumes the rate bound. It only treats endpoint alignment, leaving possible field and trajectory differences to the independent mesh and history comparisons. Timestamp differences above 10⁻¹⁰ in source units, nonpositive increments and distinct grids still fail.
