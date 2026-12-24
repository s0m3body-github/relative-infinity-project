# When both bodies fall

[Read the derivation](Hajduch_Mutual_Free_Fall.pdf) or open the [editable paper](paper.typ). The new calculation extends the project's [radial test-body law](../static_fields/finite_gravity_candidate.md#free-fall-from-one-event-to-the-next) to two weakly gravitating bodies released from rest. Its outputs are relative crossing speed, source recoil, and a bound on the count of a single oscillator. The isolated Newtonian reduction uses disjoint rigid spherical shells, no angular momentum, and standard universal mass coupling. The dynamic control uses a different, finite line geometry.

The [moving-energy follow-up](../budget_exchange/README.md#two-gravitating-bodies-and-one-clock) includes a single-clock echo during mutual fall, proves a cancellation at fixed physical release separation, and checks the initial force through a shared boundary.

## Reproduce

Run these examples from the project root with Python 3 and assertions enabled. For the released ZIP, follow the commands in its bundled README. The second command writes a fresh set of exact CSV tables.

```sh
python3 -m gravity.mutual_fall.hajduch_mutual_fall
python3 -m gravity.mutual_fall.hajduch_mutual_fall --write-tables build/mutual-fall-results
```

The calculations use the Python standard library. To regenerate the PDF with the included vector figures, run `typst compile gravity/mutual_fall/paper.typ gravity/mutual_fall/Hajduch_Mutual_Free_Fall.pdf`. The optional `python3 -m gravity.mutual_fall.draw_figures` redraws those figures using Matplotlib. The download archive includes all local numerical dependencies. From its extracted root, `sha256sum -c SHA256SUMS` verifies the released files before rebuilding.

## Data dictionary

Fractions and integers are exact. Paired interval endpoints enclose arithmetic or refinement uncertainty at specified inputs. The sole observational comparison, MICROSCOPE's composition test, is reported with its published uncertainties in the paper. The files below contain theoretical calculations.

| Table | Contents |
| --- | --- |
| [crossings.csv](crossings.csv) | Isolated shells in consistent length, mass and reference-time units. Masses 2 and 1, radii 1 and 1/2, coupling 1, release separation 6. Potentials are positive and have units of speed squared. Reduced energy includes both constant self energies. The kinetic gain is measured from release. Each speed is squared, with the individual speeds in the centre-of-mass frame. |
| [cycle_bounds.csv](cycle_bounds.csv) | Unit-frequency reference on one body, crossing at separation 3. For each requested tolerance, the count interval encloses the coarse crossing scheme and every subdivision of its chosen cells. Newtonian kinematics apply before relativistic clock and ranging corrections. |
| [weak_field.csv](weak_field.csv) | Earlier static test-body model and Newtonian test-mass prediction for the same dimensionless release and crossing potentials. Columns report speeds squared in units of light speed squared and Newtonian minus earlier speed squared. |
| [cell_response.csv](cell_response.csv) | Perturbation of the single timelike edge at fixed boundary from the project's four-simplex star. The finite secant is gravitational mass length divided by the positive decrement in squared interval. The final columns enclose the analytic zero-source slope. This tests the one-edge source response. |
| [moving_line.csv](moving_line.csv) | Both particle positions and the potential at site 5, layer by layer, for the free and externally supported control. Eight unit intervals with grounded endpoints. Potentials at a site can be recorded locally. The two body positions at a common layer use the patch's chosen reference cadence. |
| [cubic_field.csv](cubic_field.csv) | Central unit source and a grounded cube, six Cartesian neighbours per interior site, G = 1. Box half-width and spacing are in the same length units. The axial probe pair is at (0,0,1) and (0,0,2). The face-diagonal pair is at (0,1,1) and (0,2,2). The drop is positive inner minus outer potential. The ratio divides by the Newtonian isolated-source difference for those same positions. Enclosures certify the finite cube solve. Dependence on boundary size and direction is visible between rows. |

## What was assumed

Positivity, linear response, one spherical flux channel, series composition, inverse-length similarity, superposition and universal coupling specify the reduced physics. The four-dimensional flat cell equation gives reciprocity and a compatible homothety law once gauge and boundary conditions are fixed. Establishing its full static response between two distinct matter worldlines is a separate derivation. The Cartesian mesh and the finite-speed line calculation test different parts of that construction. A measurement of differential acceleration constrains the universal matter coupling. The live comparison now applies the closed-body monopole reduction to the weighed flight cylinders and retains both estimators on 32 published segments. [Material free fall and MICROSCOPE records](../orbits/geodetic/material/README.md) [MICROSCOPE final result](https://arxiv.org/abs/2209.15487)
