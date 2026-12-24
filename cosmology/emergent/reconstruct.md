# Which measured change predicts the radar reading?

[Original preparation](protocol.md) · [Frozen derivatives and force](universal.md)

The original 5.45% width decrease compares t = 0 and 96. The 2.12% growth compares two round trips starting at cycles 0 and 4, each lasting 96 units of model time. Keep both readings exactly as originally reported. In the repeated, reflection-symmetric preparation the stations are at fixed centres with a separate phase channel travelling one grid cell per update. An independent check follows the charge centroid and the equality of incident and return path lengths. A centre phase is invalid if its signal disappears.

Reconstruct the same history on all three meshes without fitting anything. Retain all the original preparations and add the three intermediate or reversed slope choices η = −1, 0.25, 0.5 from the matched-force study for the main charges and susceptibility. Keep the unexcited and oppositely displaced controls. Reuse 240 time units. At the original quarter-unit sample times unwrap the measured phase at each centre. Independently sample the scalar, nonlinear term, peak, enclosed charge and spatial derivative of the individual components. Read at eighths throughout and compare the quarter-unit quadrature. Test the positive-frequency approximation with total and central charges separately.

For S = u+v at the centre, the field equation, with c = 1, gives

    ω = −Im(Ṡ/S) = m + Im[(uₓ−vₓ)/S] − g Re[(|v|²u+|u|²v)/S].

Compute the right side from spatial samples only. This is a reconstruction from the same fields, independent of the measured time derivative. For the frozen family the spatial term is m(1−cos α) and the nonlinear term is −2m(1−cos α), giving ω = m cos α. Retain their separate departures. The clock read from the complete expression and the frozen approximation can therefore differ even when g is fixed. For W = Q/ρ(0), also try the frozen prediction ω = α cos α/[W(1−cos α)].

Integrate each rate to cumulative cycles C. At the measured send times s_N, D(N) = [C(s_N+96)−C(s_N)]/2. Keep the resulting signed growth differences in this order.

1. Inverse width at 96 relative to 0.
2. Inverse width at emission 4 relative to emission 0.
3. Ratio of the two full integrals of inverse width.
4. Ratio of the two full integrals with the shape-dependent factor restored.
5. The spatial field expression integrated over both trips.
6. Recorded radar growth.

Use actual send times for this decomposition. Separately predict the send times using only the integrated spatial formula, and compare the resulting echoes with the original receiver at cycles 0, 2 and 4. In the same medium a phase-preserving channel has one transport identity. A finite packet interval integrates the local line ratio across emission cycles. Its midpoint need not give the exact mean. Radar curvature is a difference of readings on that same record.

For each measured full cycle of clock one, integrate both predicted frequencies over the same interval. Divide cycles of the second by those of the first, normalize to the first complete interval, and compare the entire signed record with the measured relative drift. Carry all three errors separately for the frozen total charge, enclosed charge (|x| ≤ 16), and full spatial expression. Return the largest absolute discrepancy with sign and the values at the original maximum drift. At symmetric centres the nonlinear term is determined by the peak. Split the exact log ratio into the frozen log ratio and the two log corrections log(ω/ω_frozen). A separate diagnostic at the maximum discrepancy reports the instantaneous source terms.

The calibrated claims concern only the numerical variables of this one-dimensional experiment. The matched histories have no assigned duration in years. No atomic clock verdict is claimed. Preserve losses of localization separately. Verify all original detector values at resolution 96, the relative time series and width at 96 to 10⁻⁹. Report the last grid change as a sensitivity. A reconstruction identity is a check on the model, not an additional observation of expansion.
