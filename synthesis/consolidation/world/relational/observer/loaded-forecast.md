# Does the moving face shift the cancellation?

**25 December 2026 · Follow-up after [the first complete run](observer-loaded.json)**

With attached fraction m = 0.01 and g = 256 the nominal half-period ratio was 0.0000616780. No parameter is fitted here. In the small-motion, weak-force equations the face of mass 1−m also responds to the spring. Subtract its acceleration from the proof mass acceleration. To first order,

    x″ + ω² x/(1−m) = −F/(1−m).

Thus the predicted cancellation delay becomes d = 192 √(1−m). At the old delay the linear energy ratio would be cos²(π/(2√(1−m))). Expect a residual of order m² at the old half period, subject to finite force, relativistic corrections, the clock used to launch the second pulse and finite bandwidth.

At g = 64 and 256 independently test m = 0.001, 0.005, 0.01 and 0.02. Use the same first and second lobe energies, compare the nominal half and full periods, the shifted half and full periods, and a single lobe. Keep the same proper-time cuts and meshes as the [coupled experiment](protocol.md). For m = 0.01 expect at least a factor 100 reduction of the half-period energy ratio at both couplings and a smaller full-period state discrepancy. Report failures elsewhere without retuning. Record both endpoints and the norm of the state residual. The idea followed inspection of the original residual.

Check the m = 0.01 results for one lobe and both half periods independently by integrating in actual proper time, finding face rapidity from total momentum, outgoing energy and bead momentum. Use an adaptive solver and a different expression for the launch envelope. Require absolute changes in normalized mechanical state below 10⁻⁴ and in lab powers integrated over the run below 10⁻⁵ K. Verify the absolute preparation and keep all balance checks. This is a separate implementation in the same collaboration.
