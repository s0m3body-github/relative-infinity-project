# Recheck the S2 frame omitting IRS 15NE

[Original study and decision](../joint.md) · [Failure and input checks](../../../../build/field-and-observer/joint/status-2026-12-16.md)

The measurements agreed across hosts. The previous nominal forecast spread reached 0.342405 km/s against a 0.100 km/s limit. No old evaluation is overwritten. Retain the ten completed reductions, including the September sensitivity failure.

Rerun all 16 blocks of the omitted IRS 15NE frame with their original seeds and both clock settings. Use a central finite difference of relative size 10⁻⁶ and integration tolerance 2 × 10⁻¹². Repeat with 3 × 10⁻⁷ at 3 × 10⁻¹³ and an alternative start with 2 × 10⁻⁶ at 10⁻¹². These repeat the same 512 draws per clock branch. The first is primary. Compare all pairs of nominal forecasts, including each benchmark. Require spread at most 0.100 km/s in velocity and 0.100 mas on sky, identical measurements, all fits resolved and the original joint criterion met on the clock branch for every setting. This tests convergence without picking a host or relaxing the original limits. Check host assignments in the receipts before claiming replication across machines.
