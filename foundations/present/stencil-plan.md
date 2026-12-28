# Can a preferred lattice survive without a universal execution order?

**28 December 2026 · Follow-up after the field and access studies.** [Original test of order](protocol.md) · [Local stencil](../../simulator/present/field.py)

Take exactly the two-slice recurrence used for the moving matter. Hold both initial slices fixed. Compare vector evolution, one independently addressed event per site with local predecessor values, and admissible serial schedules tilted in opposite directions. Vary pitch, speed, shape and a local perturbation. Expect agreement within 1e−12 on every computed site. Check all dependency cuts for a small patch and both tilts for a larger one. Preserve the weak-wave dispersion evidence.

Deliberately remove the old neighbour values by overwriting the current slice from left to right or right to left. Start with zero data, perturb site zero by 1/4, set the two earlier slices equal between alternatives except for that perturbation at the latest instant, and observe site two one tick later. A literal light-speed stencil predicts zero change. Expect a nonzero change in the forward sweep with in-place overwriting. Record both directions, separate the outer boundary and test an independent local output sign. Reject any such update as an implementation of the stated propagation speed.

Run the earlier tests and check the values used in the offline train demonstration. This comparison tests a representation of the same law. It cannot remove its preferred lattice, count an exchange of old values as free, or establish that a real lattice exists.
