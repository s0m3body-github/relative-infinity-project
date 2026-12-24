# Use two channels to predict the third within a Stanford run

[Archived triples](https://doi.org/10.7910/DVN/O9IS7Y) · [Earlier camera study](../fringe.md) · [Per-run detector constraints](../../selection/README.md)

A region contains rubidium on two paths, a source at its surveyed height and a laser that labels the paths. The terminal camera reads a fringe angle. Suppose that installed-minus-removed measurements in the same run share an overall response factor g, or an additive phase b in actual gradiometer radians, or both. The three configurations were recorded in separate shots. Their calibration need not be shared. That is the hypothesis under test.

In the archived units the transfer is Y = g P + b (1,13,13) for wide, upper narrow and lower narrow in that order. Test each nominal trajectory and the fixed published band midpoints. Both have already seen the pooled measurements. For the new calculation use only wide and lower in each run to determine g or b by inverse-statistical-variance weighting, or solve for both exactly. Never use upper for calibration. A gain represents the common scale of *phase changes* here. A fixed brightness gain generally cancels in a phase measurement.

For the two-parameter model, the upper forecast reduces to

    L + [(Pᵤ − Pₗ)/(13 P𝓌 − Pₗ)] (13 W − L).

This is a linear combination of the measured controls for fixed P. Carry each control's signed coefficient, its propagated statistical error and the interval for arbitrary control deviations through two errors apiece. Report the independent-noise pull separately. It assumes zero covariance among the three observations. Calibration uncertainty can increase a predictive interval, so also show the centre against the original statistical error alone. Preserve the observed signs. Test the identical rectangular intervals with strictly nonnegative gains using linear optimization. Check the original two shared failures and retain all registered scores. No registered position error is enlarged.

Distinguish a fixed gain and offset shared across all runs, one of them varying per run, both varying, and no variation. Test both a common latent triple per repeated height and the two nominal models. The additive camera term has the same sign on the two narrow channels, hence it cancels from their difference. An independent repeat test can reject a shared shift without choosing any gravitational law. Predictions using same-run controls are conditional diagnostics. The original paper gives neither run-specific transfer parameters nor the covariance needed to score a joint likelihood.
