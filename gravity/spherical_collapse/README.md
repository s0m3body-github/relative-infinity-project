# Which flashes escape from a collapsing sphere?

Follow the 199 flashes emitted by a clock on the falling surface. On Hajduch’s smooth spherical dust branch, 196 reach a distant detector. General relativity gives the same 196 arrivals. A finite-budget alternative with a saturating gravitational response delivers all 199. A second construction keeps even the masses, positions and clock readings of the falling shells identical and changes the fate of a flash by changing the radial ruler response. The clock budget therefore needs a physical law for the distance a signal can cover in one local tick. [Emission and arrival table](results/pulses.csv) · [Derivation from the field and the local clocks](derivation.md)

A complementary derivation starts with the work of adding moving matter. On an ordinary spherical branch, two sizes of finite exchange fix the shell binding and the radial ruler. It also distinguishes a contracting shell which retains its heat from one which radiates it. [Shell work and the Sun's gravity](shell_work/README.md)

## What the two clocks record

The ball begins at rest, with uniform dust density and independently specified gravitational mass $M$. Its initial areal radius is $10R_s$, where $R_s=2GM/c^2$. The receiver is maintained at $100R_s$. Both clocks have 4,000 ticks per $R_s/c$ of their own elapsed time. The surface emits an outward radial flash every 1,000 ticks from tick 0 through 198,000. The receiver sets its display to zero when the first flash arrives. Its reading includes fractions of a cycle. The emission schedule, detector position and equal clock calibration are choices of protocol. Rotation, pressure, incoming disturbances and energy loss through the test flashes are set to zero.

| Surface tick | Smooth Hajduch receiver tick | Independent GR receiver tick | Saturating work receiver tick |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 0 |
| 1,000 | 1,049.50 | 1,049.50 | 1,049.50 |
| 160,000 | 194,078.83 | 194,078.83 | 194,078.83 |
| 192,000 | 258,000.32 | 258,000.32 | 257,971.65 |
| 194,000 | 267,085.45 | 267,085.45 | 266,223.40 |
| 195,000 | 274,642.86 | 274,642.86 | 271,320.30 |
| 196,000 | trapped | trapped | 277,391.55 |
| 197,000 | trapped | trapped | 284,899.89 |
| 198,000 | trapped | trapped | 294,743.72 |

On the smooth branch the surface reaches $R_s$ at tick **195,940.51**. An outward flash there has zero initial wavefront-area growth. An inward flash still contracts. The surface clock ticks through the crossing. The last received interval is about 7,557 detector ticks for 1,000 surface ticks. In this calculation “trapped” follows from the allowed future paths under continued collapse and a permanent isolated exterior. The receiver records before that crossing alone could also fit a later release. The CSV gives outward-rounded bounds and signed differences from the GR clock wherever both arrivals exist. [Event times](results/events.csv) · [Full clock record](results/pulses.csv)

![Surface radius and detector interval over the last eleven surface emissions](results/pulse_clocks.png)

## A flash emitted before the rules differ anywhere

Put a second clock at the center, synchronized with the dust at release. Send one flash at central tick **190,000**. At that event even the outermost matter has compactness $2Gm/(Rc^2)<1/2$. The two models in this comparison agree on the entire initial configuration, all past matter motion, and every signal and clock rule sampled up to emission.

* **Smooth Hajduch and GR.** The central event on the escape boundary occurs at tick **189,643.89**. The tick-190,000 flash reaches the surface at $R=0.9606403R_s$, after the surface crossed $R_s$. It enters the trapped exterior. An earlier central flash emitted at tick 189,000 escapes.
* **Identical falling matter with a changing radial ruler.** The dust follows the same trajectories for its entire regular lifetime. Each comoving clock still ticks at its original rate. The alternative gives an outward signal at least as much progress through every material shell. It crosses the surface at or before the crossing time of the same flash in GR, then reaches the detector. A strictly positive lower bound on its outward speed applies all the way there. [Central-ray calculation and finite travel bound](derivation.md#an-identical-matter-history-with-a-different-escape-record)

The alternatives are deterministic completions of the budget assumptions. Both fail a specific equation of the smooth Hajduch vacuum field once the strong response turns on. They exhibit what the field equation supplies beyond a finite budget. The present general edge law assumes Lorentzian four-cells. A derivation of the radial ruler from the proposed computational and gravitational variables would address the remaining emergence question. [All-edge dust calculation](results/field.json) · [Earlier finite relay counterexample](../../foundations/process_budget/horizons.md)

There is also a way to select the ruler. If empty space outside the moving surface has a time-independent clock law, the free-fall histories of particles released from two different radii uniquely recover the Schwarzschild clock and radial ruler within this family. The construction that keeps every dust trajectory and releases the central flash gives up that stationarity. This pinpoints one assumption a theory of local computational capacity would have to explain. [Two-release derivation](derivation.md#what-selects-the-ruler-if-vacuum-is-stationary)

The time-dependent spherical field supplies that time symmetry. A station sends five flashes between two fixed radii after either of two equal-mass clouds has fallen below the mirror. Every smooth-field round trip takes 1,383.087515 station ticks. A causal signal from the surface can change that record even at exactly conserved geometric mass if the local optical law allows it. Four intersections of radial light rays expose the missing constraint. [Two-cloud clocks and finite vacuum test](exterior/README.md)

A finite nearest-neighbour exchange now reproduces the falling surface and all 196 ordinary arrivals. Its alternate site phases also transmit an excitation launched at tick 196,000 to the receiver. This gives a detectable counterexample to identifying the ordinary clock cutoff with trapping every physical signal. [Falling source and two distant-detector protocols](falling_exchange/README.md)

## What was checked

The matter calculation varies the proper-time action of comoving dust throughout each simplex. On each of the two tested tilts, five edge corrections balance all 15 sourced edge types at the first curvature order. The resulting homogeneous interior and the regular vacuum exterior agree at their moving boundary. The receiver calculation then uses finite radial work increments and integrates the clock transfer on successively finer cells. The GR check independently inverts the dust cycloid and propagates the flash using Schwarzschild light travel. Every one of the 196 paired arrival intervals overlaps. The eight surface emissions after the onset of saturation also pass a separate logarithmic timing check. These are mathematical checks on an ideal collapse. A global finite four-cell evolution through a moving material boundary, with a bound on its clock error, remains open. [Field derivation and precision bounds](derivation.md) · [Known mesh stability results](../vacuum_wave/README.md)

| Cells per unit of surface infall phase | Widest receiver interval, smooth law (ticks) | Widest receiver interval, saturating law (ticks) |
| ---: | ---: | ---: |
| 48 | 6.465 | 6.721 |
| 96 | 0.348 | 0.379 |
| 192 | 0.021 | 0.023 |
| 384 | 0.001213 | 0.001361 |

Widths here bound the numerical uncertainty of a single arrival phase across the complete train. Each reported value rounds upward. Numerical refinement changes the accuracy of the calculation. The clock cadence and the underlying physical assumptions stay fixed. [Full refinement records](results/refinement.csv)

Whitten’s translation and maintenance budget and Sharma’s three-part budget face the same clock question. Predicting an arrival requires a rule selecting the next reachable shell during fall. The saturating work and changing ruler used here are project constructions. [Comparison of the two authors’ proposals](../../foundations/process_budget/horizons.md#what-the-three-budgets-supply) · [Whitten](https://causalbudgetframework.com/) · [Sharma, Paper 22](https://www.vijayshankarsharma.com/papers/p22/time-identifying-the-cause-and-effects-and-unifying-general-and-special-relativity.php)

## A measured moving clock

Gravity Probe A flew a hydrogen maser nearly vertically to about 10,000 km altitude and compared it by radio with a ground maser. A two-way link removed first-order Doppler motion. Vessot and colleagues used the tracked trajectory and geopotential, included the motion of the ground station during signal travel, removed a constant frequency offset near apogee, and calibrated instrumental biases, including thermal and magnetic effects. Their fit on page 2083 gives the fractional departure of the Doppler-compensated gain from unity as **$(+2.5\pm70)$ parts per million**. The statistical uncertainty was 63 ppm and the possible bias contribution was 31.8 ppm. [Original measurement](https://doi.org/10.1103/PhysRevLett.45.2081) · [NASA experiment report](https://ntrs.nasa.gov/citations/19800011717)

With the same conventional trajectory and radio corrections, the weak limit of the local clock law and the GR reference each predict zero departure. Both signed residuals are **−2.5 ppm**, or −0.036 quoted errors. Their direct difference is zero. This reuses the published combined slope. The measured rocket signal tests the weak moving-clock calibration. The 199 collapse flashes and the central flash are simulated. The Mercury study supplies a complementary weak-field tracking comparison with 220 held-out ranges. [Paired measurement record](results/probe_a.json) · [Mercury ranging](../orbits/mercury/README.md)

## Reproduce the study

From the project root, the clock records, numerical bounds and measurement fixture run with the Python standard library.

~~~sh
python3 -S -m unittest simulator.test_spherical_collapse
python3 -S -m gravity.spherical_collapse.records --out build/spherical-collapse
python3 -S -m simulator check --case gravity-probe-a-clock --json > build/spherical-collapse/probe_a.json
cmp build/spherical-collapse/pulses.csv gravity/spherical_collapse/results/pulses.csv
~~~

For the optional exact four-cell audit and figure use NumPy, python-flint and matplotlib from the vacuum-wave study environment.

~~~sh
python3 -m venv build/collapse-env
build/collapse-env/bin/pip install numpy==2.5.5 python-flint==0.9.0 matplotlib==3.11.2
build/collapse-env/bin/python -m unittest gravity.spherical_collapse.test_field gravity.orbits.mercury.test_field_limit
build/collapse-env/bin/python -m gravity.spherical_collapse.field --out build/spherical-collapse/field.json
cmp build/spherical-collapse/field.json gravity/spherical_collapse/results/field.json
build/collapse-env/bin/python -m gravity.spherical_collapse.figure build/spherical-collapse build/spherical-collapse/pulse_clocks.png
~~~
