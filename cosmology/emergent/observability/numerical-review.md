# Numerical checks for the physical reference

**Relative Infinity™ · 25 December 2026 UTC · Internal review**

[Sequence protocol](sequence-forecast.md) · [Receiver results](sequence-record.md) · [Original grid and ledger rules](orthogonal-forecast.md) · [Study revisions](runs.md)

## Separate wave and mechanical calculation

A separate Codex session received [initial data, equations, sampling instructions and function signatures](replica-question.md) without project dynamics code, templates or target results. The [implementation](replica.py) uses periodic eighth-order finite differences and fifth-order Dormand–Prince time steps of length $1/(3n)$. It evolves the physical controller momentum through the gates by extrapolated modified midpoint integration in space. This differs from the primary Fourier and fourth-order Runge–Kutta wave calculation and the primary gate quadrature. The [comparison program](replication.py) installs waves, carries the mechanical state and grades the returned traces. It uses the same fixed decision table as the primary study.

The first two calibration jobs stopped at the first right-hand side. Augmented assignment to the captured density buffer made the name local in Python. The [failed starts](replication_failure.json) and [blocked dependencies](replication-failed_jobs.csv) remain in the record. The repair changed one assignment to mutate the existing buffer by slice. There was no change to the physical parameters, equations, decision or error budget. The repaired solver ran from the original calibration.

| Cells per unit | Distinct prefix traces | Peak difference over all 49 times and both channels | Calibration difference | Minimum gate slack | Decision disagreements |
|---|---:|---:|---:|---:|---:|
| 64 | 56 | $2.104\times10^{-9}$ | $1.495\times10^{-10}$ | 0.10133557 | 0 |
| 96 | 56 | $1.549\times10^{-10}$ | $1.496\times10^{-10}$ | 0.10133435 | 0 |

Both calculations cover only the zero common-shift half of the 64 histories, as registered. There are eight distinct first readings, sixteen second readings and 32 third readings. The largest 96-cell discrepancy occurred at `b_i_0_pnp`. Every trace met the $10^{-6}$ comparison and improved or was already below $10^{-8}$ at 64. The calibration difference increased slightly within that exception. No gate was missed. The largest absolute site energy change across either station calculation was below $7.11\times10^{-15}$. Angular and integrated mechanical translation residuals were below $4.2\times10^{-17}$ and $5.5\times10^{-16}$ respectively. These last checks concern the free boundaries of the mechanical stage.

This reproduces the readings internally. It shares the stated equations, source convention, fixed times and grading assumptions. The comparison does not amount to a separate human review, a proof of convergence in the continuum or an independent derivation of the physical law. [All signed discrepancies and returned histories](replication_results.json) · [Assignments](replication_jobs.csv) · [Tests](test_replication.py)

## How we investigate translation drift

The old pilot-angle study used one fine grid. Its 35 blocked third-use histories and nine passing siblings form a diagnostic set of 44. Each has the same two earlier uses as in the original protocol. We retain all 144 histories in the original denominator. The 128-cell replay uses the archived calibration. At 192 and 256 cells the calibration is evolved again. The mesh spacing and time step both shrink at fixed ratio. The exercise tests sensitivity to combined refinement. It cannot alone isolate spatial from temporal error.

On the periodic continuum a spatial shift preserves the integrated Hamiltonian. For the discretization we evaluate its directional derivative along the Fourier derivative of the state at every time step. Integrating the three nonlinear contributions from densities, projected current and rotor coupling gives a signed prediction for the change in translation momentum on that grid. We compare this integral to the unmodified measurement at every sample. The unwrapped angle gradient and upper-third spectral power of the phase factor are recorded after shot two, before shot three and after shot three. The momentum defect always remains in the acceptance test.

[Refinement driver](mesh.py) · [Translation derivative and quadrature](rotor_balance.py) · [Phase spectrum](reference_spectrum.py) · [Independent replay comparison](closing_audit.py)

## What the finer grids changed

| Cells per unit | Failed out of 44 | Largest signed momentum defect | Witness | Maximum upper-third power before shot 3 | Maximum change in third trace from prior level |
|---|---:|---:|---|---:|---:|
| 128 | 35 | $-3.44457\times10^{-3}$ | −8, b, +++ | $2.147\times10^{-4}$ | Original replay |
| 192 | 20 | $+7.95440\times10^{-5}$ | −8, a, −++ | $5.393\times10^{-6}$ | $5.039\times10^{-7}$ |
| 256 | 0 | $+7.61375\times10^{-7}$ | +8, a, +++ | $9.398\times10^{-8}$ | $3.068\times10^{-9}$ |

The signed original replay agreed to $4.21\times10^{-15}$ on peak momentum, full momentum and impulse. The largest defect is a different history at each resolution. On the worst 128-cell history the computed peak was −0.0034445746200 at time 6. The integrated directional derivative gave −0.0034445746187, including −0.0034445741891 from the rotor coupling. The largest unexplained difference over all tested times and histories on this grid was below $1.64\times10^{-12}$. This accounts for a failure of translation invariance in the discretization. Subtracting the integral would merely hide the problem.

The nine siblings passed at all three levels. At 256 the impulse residual reached $7.61375\times10^{-7}$, close enough to the $10^{-6}$ cutoff to warrant caution. All 44 histories cleared the gates at that resolution. The study retains its **gap** status because 20 failed at 192. The numerics support a discretization explanation for these particular cases. Neither an exact conservation proof for the solver nor a general guarantee about momentum follows.

[All signed integrals, waves and spectra](mesh_results.json) · [Assignments](mesh_jobs.csv) · [Replay audit](mesh_audit.json)

## Secondary comparison with complete coverage

For the diagnostic only, use the 256-cell trace on the 44 replayed histories and the original 128-cell trace on the other 100. Recompute the per-shot radius around each chosen trace including **all** earlier available grids, even those with coarse defects. Preserve the original decision table. This combines resolutions chosen after seeing failures. It does not repair the original 109/144 coverage.

Of 144 third signs, 73 were correct with the fixed rule. Both changes were robustly correct on 60/144 histories. No previously usable apparent decision changed. All 7,776 pairs with different products separated in the full record, and also in the last trace alone. The minimum remaining margins were 0.00240556 and 0.00029229 respectively. The last trace first separated all classes by time 4.375. The earlier conclusion that one coordinate sufficed on the usable subset did **not** extend to this complete grid. [Coverage results](coverage_results.json) · [Code](coverage.py)

The first report failed during assembly when the same output field was used for both the last absolute sign and the entire string. The [failure](coverage_failure.json) and the corrected report use the same parent records. Only the name of the last-sign count changed.

## How many coordinates are needed?

The wider nine-angle grid has 144 histories and 7,776 pairs with different adjacent-product vectors. For each of 33 times and two raw channels in the last shot, subtract the sum of the two per-shot radii from the absolute difference. Each coordinate has a nonpositive witness. Even the best single channel by worst-case margin, velocity at 5.125, leaves 11 overlapping pairs. Its worst margin is −0.000059818.

For a **fixed** pair of coordinates, take the larger margin for each opposing pair of histories, then the minimum over all opposing pairs. Of 2,145 tested coordinate pairs, 411 give a positive minimum. Thirteen of 33 simultaneous displacement and velocity samples succeed.

| Choice from the third detector | Worst remaining margin |
|---|---:|
| Velocity at 4.875 and 5.75 | +0.000171574 |
| Displacement and velocity at 5.75 | +0.000139003 |
| Displacement and velocity at 6 | +0.000021740 |

Under the assumed Cartesian error boxes, one of these 66 raw coordinates is insufficient and two suffice. The [calculation](coordinate.py) checks a counterexample for each single coordinate and checks all opposing pairs for the selected designs with rational arithmetic on the stored binary values. [Witnesses and margins](coordinate_results.json)

This is retrospective selection. It uses the mixed-resolution coverage described above. An overlap under this error model is a failure of a worst-case guarantee. It does not imply identical noiseless readings or assign a probability of misclassification. The [fresh-detector transfer](memory-record.md) has different uncertainty in the preparation and dynamics. Its one-coordinate success and this two-coordinate result address different ensembles.

## Coarse controls in the fresh-detector test

The [one-scalar transfer](memory-record.md) has its own momentum controls. All 64 third shots passed the fine Fourier checks. The largest signed peak momentum defect was $-9.91634\times10^{-10}$. All 64 failed translation and impulse on each 64-cell check. The peak defects were $+5.70811\times10^{-5}$ with either Fourier time step and $+5.60175\times10^{-5}$ with finite differences. That finite difference check also failed energy on 36 cases. These outcomes remain in the [raw records](memory_results.json) and [control counts](coverage_results.json). Agreement of detector readings can coexist with poor momentum accounting. The registered comparison gates the fine balances and includes the coarse trace spread. A requirement that every coarse solver also pass conservation would fail.

## Other exclusions

The [seven light-rotor histories](weak-record.md#why-the-light-rotor-stays-excluded) concern inverse inertia 256. That parameter is unrelated to the 256 **cells per unit** in the pilot study at inverse inertia one. The [six failed field controls](energy-findings.md#the-six-failed-energy-controls) concern another experiment. Neither is cleared by improving this grid.

The [simulator replay](sequence_regression.json) passed 980 unit tests. Both preparations retain 132 joint passes, 83 joint gaps, 33 reference-only passes, 13 project-only passes and 52 open targets. The replay uses the revision before the last readout control. No simulator law was changed. The study-specific comparisons run their own tests. [Replay assignments](sequence-regression_jobs.csv)
