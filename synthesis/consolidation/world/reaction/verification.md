# Checks on the numerical clock

23 December 2026 · [Time step hypothesis](step.md) · [Returned comparison](time.json) · [Original gravity-grid tests](propagation.md)

The predicted time step improved the maximum energy error in both strictly stable rules at both 256 and 384 cells for all four durations. With the face weights, m = 2 gives Δt/h = √(2/3). The table reports the larger absolute departure of the two normalized energies from unity, with the undefined projection allowance and total negative numerical power added. Values are rounded. Each row uses 384 cells per side.

| Duration | Earlier h/2 | Predicted step | Role |
|---|---:|---:|---|
| 1/4 | 0.00446934 | 0.00001224 | Original |
| 1/5 | 0.00701544 | 0.00002993 | Reserved |
| 1/7 | 0.01392124 | 0.00011599 | Reserved |
| 1/8 | 0.01832567 | 0.00019901 | Original |

The corner rule at its predicted step also improved but has a marginal high-frequency mode. Exclude it from the default. The energy comparison used a real autocorrelation sum. It incurred small negative roundoff contributions. They are below 2 × 10⁻⁸ in the face rows above. That diagnostic is not an error enclosure. The following independent checks keep both sectors and the previous failures.

## Final verification protocol

Recompute both drives at the two strictly stable rules. Advance the oscillators in the time domain. Read the energy as a sum of squares, separating the mean displacement and the finite velocity with coefficient 1 − λΔt²/4. Use all four durations and resolutions. Retain the undefined projection allowance. Flag a discrepancy above 5 × 10⁻⁷ in either normalized energy or any loss of the improvement at 256 or 384. This step tests numerical consistency alone.

For the force and field at both observing angles retain the physical times j/16, j = 1,…,8. Sample the evolved solution with four-point cubic interpolation and compare to the direct nearest step with the reference evaluated at that step's own time. Test the original h/2 timing as a small-grid control. Keep the final static force, the early signal and the maximum pulse error. Report changes against the h/2 runs, including any degradation. The interpolated instrument uses later samples after acquisition. Propagation itself only uses past field values. Record a strict pre-arrival diagnostic separately on step-aligned readings.

These tests concern a driven component on a numerical grid. They do not select a physical microscopic distance or replace any measurement.
