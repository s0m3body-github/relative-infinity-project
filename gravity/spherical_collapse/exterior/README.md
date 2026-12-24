# Can an outside clock tell which cloud is collapsing?

For either collapsing dust cloud on the smooth spherical branch, the outside clock records **1,383.087515 ticks per echo**. The clouds have the same gravitational mass and their surfaces pass the mirror at different times. The result follows from time-dependent field equations. A separate light-travel calculation in Schwarzschild coordinates gives the same answer. This is the clock consequence of Birkhoff’s theorem in the untrapped spherical vacuum considered here. [Field derivation](derivation.md) · [Independent GR derivation of spherical vacuum stationarity](https://arxiv.org/abs/gr-qc/0408067)

The local speed and clock budget alone admits several other outcomes. One choice produces a steady echo 76.919684 ticks shorter. Another produces a small drift shared by both clouds. A third lets information from the collapsing surface reach an outside observer even with exactly conserved geometric mass. The last echo then lasts **1.369014 ticks longer for the more concentrated cloud**. These alternatives were constructed to test which physical assumptions select the smooth answer. [Signed clock records](results/echoes.csv)

## What the station measures

Take the gravitational mass $M$ as an independent input and let $R_s=2GM/c^2$. Both dust clouds start at rest. The uniform cloud begins at $2.50R_s$ and the more centrally concentrated cloud at $2.45R_s$. Their initial vacuum states agree everywhere outside the larger cloud. There is no incoming disturbance. One clock is held at areal radius $1.60R_s$ and a passive mirror is held at $1.50R_s$. Their gravity, the test flashes’ energy and the backreaction of the supports are neglected. The shell area defines radius through $4\pi R^2$.

The clock starts when a tagged freely falling test particle, released at rest at $2.60R_s$, passes the station. By then both surfaces are below the mirror in every model. The same station emits five flashes and reads its own elapsed phase on return, at 4,000 ticks per $R_s/c$. Fractions of a tick denote oscillator phase. Each row gives the elapsed ticks from emission to reception. [Material histories](results/shells.csv) · [Clearance, clock start and arrival events](results/events.csv)

| Emission tick | Smooth Hajduch and GR, either cloud | Saturating work, either cloud | Changing ruler, either cloud | Surface signal, uniform | Surface signal, concentrated |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1,383.08752 | 1,306.16783 | 1,314.22517 | 1,383.08752 | 1,383.08752 |
| 300 | 1,383.08752 | 1,306.16783 | 1,314.18306 | 1,383.08752 | 1,383.08752 |
| 600 | 1,383.08752 | 1,306.16783 | 1,314.14213 | 1,383.08752 | 1,383.10243 |
| 900 | 1,383.08752 | 1,306.16783 | 1,314.10232 | 1,383.08752 | 1,383.41806 |
| 1,200 | 1,383.08752 | 1,306.16783 | 1,314.06359 | 1,383.09844 | 1,384.46746 |

![First round-trip durations and changes across the five emissions, showing common ruler drift and a cloud-dependent delayed signal](results/echo_clocks.png)

The changing ruler preserves both clouds’ original dust trajectories. Its last round trip is 0.161582 ticks shorter than its first. Every flash samples the same vacuum history in the two runs, so that drift carries no information about the interior. In the surface-signal control the more concentrated cloud reaches the common trigger radius first. The outside clock can distinguish the clouds from the flash emitted at tick 600. That flash is still in flight when the outgoing disturbance meets it. [Signal timing and independent sign check](derivation.md#a-causal-signal-with-exactly-conserved-mass)

## Holding the entire surface motion fixed

A second comparison gives both clouds the same initial radius, $2.45R_s$, the same mass and the same release from rest. One has uniform density and the other has the original central concentration. Their surfaces now follow exactly the same trajectory and send the signal at the same event. **The 1.369014-tick difference disappears.** Both smooth exteriors give 1,383.087515 ticks on every round trip. Even the alternative with a fixed-strength surface signal gives the same last echo for both, 1,384.46746 ticks. This locates the origin of the difference in the first comparison.

The local dust density just inside that common surface still differs. As a further control, let the outgoing signal carry that density divided by $3M/(4\pi R^3)$. The uniform surface sends 1 and the concentrated cloud’s surface sends 0.926154. If exterior relays respond in proportion to this value, the last echo takes 1,384.36536 ticks for the concentrated cloud, **0.10209 ticks shorter** than for the uniform cloud. Equality holds through the first two echoes and fails only after the later flashes can encounter the signal. This demonstrates causal sensitivity to the density profile even with identical mass and boundary motion. The extra coupling was chosen for this control. [Matched clocks at four refinements](results/matched_surface.csv) · [Density calculation and propagation](derivation.md#the-same-moving-boundary-with-different-dust-density)

## What selects the exterior

The time-dependent leading edge equations imply that empty shells have constant enclosed geometric mass and that an affinely transported radial light ray advances by equal areal-radius increments per equal affine interval. Its normalization can be set by measuring the light frequency on a local clock. The optical condition in both directions produces a time symmetry. The mass balance fixes the radial dependence of the clock rate. Once constant geometric mass is known throughout an untrapped region, checking one optical direction suffices. Both tested four-cell tilts give these equations, including the mixed time–radius equation. [Exact edge balances](results/field.json) · [Optical proof](derivation.md#from-two-local-light-readings-to-a-time-symmetry)

There is a finite test of this statement. Send two inward and two outward rays and use their four intersections. Three measured sphere areas and the independently supplied mass fix the fourth area. For incoming, past and outgoing radii of $1.50$, $1.55$ and $1.60R_s$, the fourth radius is **$1.5470603500R_s$** to the displayed precision. Solving on an $8\times8$ grid within the same four rays reproduces the single-cell prediction. In a separate four-ray example the surface-signal control misses the smooth prediction by **$-0.000548991R_s$**, even though every sphere has the same geometric mass as in the smooth vacuum. [Four-event identity and uniqueness](derivation.md#three-light-intersections-determine-the-fourth) · [Finite mesh and control records](results/diamonds.csv)

This gives a specific target for the proposed computational mechanism. A local exchange rule must account for the frequency transmitted to the next empty shell and for the enclosed mass. Deriving the four-intersection relation from independently specified exchanges would explain how the stationary exterior arises at finite resolution. Here the exact relation comes from the smooth spherical reduction of a field already formulated on Lorentzian four-cells. A stability and error bound for the full nonlinear four-cell evolution with a moving dust boundary remains open. The Whitten and Sharma proposals motivate the budget question. The three alternative responses in this study are project constructions. [Whitten’s local pacing field](https://causalbudgetframework.com/referencetable.html) · [Sharma’s three propagation components, §6.1](https://www.vijayshankarsharma.com/papers/p22/time-identifying-the-cause-and-effects-and-unifying-general-and-special-relativity.php)

A subsequent calculation starts with conserved load bits, coherent local contacts and a neighbour rule for angular order. It recovers the predicted fourth radius on the alternating network, including for continuous pulse propagation. Grouping the same sites changes the timed-relay answer by $-0.00221570R_s$ and leaves the first-post-Newtonian Mercury forecast identical. [Four light intersections from local exchanges](../exchange/README.md)

## What observations constrain

Cassini’s 2002 solar conjunction measured a two-way radio **frequency shift** as the line of sight moved past the Sun. Multifrequency tracking constrained the solar-plasma contribution. Bertotti, Iess and Tortora obtained $\gamma-1=(2.1\pm2.3)\times10^{-5}$. With the same weak-field spatial response the smooth Hajduch branch and GR both give zero. In prediction-minus-fit order their residuals are both $-2.1\times10^{-5}$, about $-0.91$ quoted errors, and their direct difference is zero. The project’s earlier table stores the opposite residual sign. The controls introduced here switch on only in a compact strong-field region, or beyond a strong-field compactness threshold. The solar measurement cannot discriminate between them with the same weak-field extension. [Cassini paper](https://www.nature.com/articles/nature01997) · [Shared measurement and uncertainty](../../budget_exchange/observations.csv) · [Earlier residual convention](../../budget_exchange/results/comparisons.csv)

The Mercury study separately tests dated tracking passes. Both smooth theories have a 1.99 m RMS range error on 220 held-out MESSENGER passes after calibrating on 593 earlier passes. Its published perihelion-parameter fit also uses the Cassini curvature constraint. The annulus at $1.50$–$1.60R_s$ is a simulated strong-field experiment. [Mercury measurements and calibrations](../../orbits/mercury/README.md)

## Numerical bounds and reproduction

Each falling-coordinate calculation advances the emitter, the inward and reflected rays, and the receiving clock. The analytic static echo enters as a check. For the surface-signal control an independent integral comparison also bounds the additional delay. Each of the 40 durations on the finest grid has an enclosure narrower than $0.00000272$ tick. The bounds express numerical uncertainty. The change in either cloud’s physical response is set by the stated model. [Refinement of durations and paired differences](results/refinement.csv) · [Clock integrator and error bounds](derivation.md#finite-steps-and-independent-checks)

| Cells per leg or clock step | Largest single-duration enclosure across all runs (ticks, rounded up) |
| ---: | ---: |
| 6 | 0.011530 |
| 12 | 0.000702 |
| 24 | 0.000044 |
| 48 | 0.00000272 |

Run these commands from the project root. The reduced matter and light calculations use the Python standard library.

~~~sh
python3 -S -m unittest simulator.test_spherical_exterior
python3 -S -m gravity.spherical_collapse.exterior.records --out build/spherical-exterior
cmp build/spherical-exterior/echoes.csv gravity/spherical_collapse/exterior/results/echoes.csv
cmp build/spherical-exterior/diamonds.csv gravity/spherical_collapse/exterior/results/diamonds.csv
~~~

The exact tangent-cell check and the figure use the existing collapse study environment. [Environment setup](../README.md#reproduce-the-study)

~~~sh
build/collapse-env/bin/python -m unittest gravity.spherical_collapse.exterior.test_field
build/collapse-env/bin/python -m gravity.spherical_collapse.exterior.field --out build/spherical-exterior/field.json
cmp build/spherical-exterior/field.json gravity/spherical_collapse/exterior/results/field.json
build/collapse-env/bin/python -m gravity.spherical_collapse.exterior.figure build/spherical-exterior/echoes.csv build/spherical-exterior/echo_clocks.png
~~~
