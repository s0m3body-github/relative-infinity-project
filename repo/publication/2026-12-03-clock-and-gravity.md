# One clock, two falling bodies

*Research update, 3 December 2026*

A clock on one falling body sends light to a reflector on another and counts its own cycles until the light comes back. For this weak-field calculation we use a Regge gravitational action and couple matter through its proper time. That choice predicts both bodies’ recoil and the return count to first order in gravitational strength. We can bound how much the result changes when we divide the region into smaller cells. A separate calculation shows exactly where a proposed nonlinear law fails.

## What the echo measures

We start with two smooth, overlapping mass distributions at rest in a periodic box. Their masses are in a ratio of two to one. We subtract the uniform background density and prepare the field in stationary equilibrium with zero incoming free wave. At release, the two central markers are at rest in the stationary source frame. Their initial separation is the proper length along the arm on that frame’s rest slice. The first marker emits a pulse, the second reflects it, and the emitter reads its own clock at reception. The initial spatial length and the elapsed round-trip time enter the calculation separately. At first order in gravitational strength, the same field changes the emitter’s clock rate, the light travel time and the motion of the two bodies. The two bodies gain equal and opposite momenta.

| Cells per side | Change in echo time per unit gravitational strength, first grid tilt | Second grid tilt |
| ---: | ---: | ---: |
| 32 | −1.225978 | −1.172617 |
| 64 | −1.244607 | −1.192783 |
| 128 | −1.249320 | −1.197898 |
| Limit of the weak calculation | −1.250896 | −1.199610 |

The coefficient is the change in the emitter’s elapsed proper time per unit change in gravitational strength at zero strength. Each column keeps its own physical preparation fixed. For **any two aligned grids with at least 128 cells per side**, the coefficients differ by at most **0.022536** on the first tilt and **0.023681** on the second. The bounds apply to the linear response in the model’s units. Higher-order changes, including the field sourced by the subsequent recoil, are open. Solving two adjoining regions separately and matching their boundaries also recovers the single-region reading. [Clock and recoil values](../../gravity/spatial_cell_test/refinement/results/echo.json) · [Refinement bounds](../../gravity/spatial_cell_test/refinement/results/bounds.json) · [Readout calculation](../../gravity/spatial_cell_test/refinement/experiment.py)

## A clock with mass added

Hold the outer rods fixed and calibrate a clock in an empty region to read **2.87228132**. Now add a body whose gravitational mass length is **0.04** in the same boundary units. The trial law replaces the signed rotation and boost angles at interior triangles in the Regge action with their sine and hyperbolic sine. We use both independent geometry variations and the same proper-duration coupling for the material.

On the calibrated four-cell branch the supported mass length is at most **0.003410**. A small control load of **0.001** gives a clock reading of **2.86919838**. The requested load lies beyond the proved bound. On the regular symmetric eight-cell region, the same action already fails the *empty* calibration. Treating the two halves as independently closed regions gives different solutions. This rules out the stated action for this protocol. The ordinary signed-angle law is a separate comparison. [Four-cell bound](../../foundations/local_dynamics/free_clock/mass_bound.py) · [Eight-cell calibration](../../foundations/local_dynamics/free_clock/radial_bound.py) · [Action and cut controls](../../foundations/local_dynamics/free_clock/action.py)

An earlier proposal applied the sine and hyperbolic sine directly to the geometry forces. Its two independent variations have unequal cross derivatives with the stated weights. With the same empty calibration, subdivision changed that proposal’s loaded reading by **0.02048**. Its four-cell difference from the signed-angle reference was **0.00177**. [Earlier field equations and comparison](../../foundations/local_dynamics/free_clock/refinement.py)

A different question is how much information a clock needs when the tide is already specified. Let the first return occur within a time $T$ and let the constant directional tide $k$ satisfy $|k|T^2\leq 1/4$. Eight bits suffice to predict the ratio of the second return time to twice the first within **0.001**. Seven bits cannot meet that tolerance across the full range. A changing tide can produce the same two returns. [Finite clock calculation](../../foundations/local_dynamics/free_clock/radar.py)

## A shorter rule for one clock

The ordinary signed-angle Regge calculation does give a clock reading when mass is added. Keep the four angular sectors, their boundary rods and the proper-time rule for matter fixed. At each time subdivision, calibrate the empty clock to $\sqrt{33/4}$, then add the mass. Once that preparation is specified, one quadratic approximates the time-refined count across the full mass range. In units set by the boundary length $L$, let $\mu=Gm/(c^2L)$ and $t=25\mu$. For $0\leq t\leq 1$ the rule is

$$
\tau_{\rm short}(t)=\sqrt{33/4}+\frac{t(4-5t)}{400}.
$$

At half load the model clock gains time, and at full load it loses time. At full load the shortcut gives **2.86978132**, and the time-refined calculation gives **2.86966894**. The coefficients were rounded from three model calculations. An interval calculation then checked 65 mass values and bounded the curvature between each neighbouring pair. It guarantees an **absolute error of 0.000174** across the whole interval. A straight line must give the average of its endpoint values at half load. The model departs far enough from that average that every straight line has worst-case error of at least **0.0015767**. [Study and clock readout](../../foundations/local_dynamics/free_clock/blocking/README.md) · [Error proof](../../foundations/local_dynamics/free_clock/blocking/bounds.md#empty-calibration-and-a-finite-rule-for-every-mass) · [Certificate values](../../foundations/local_dynamics/free_clock/blocking/results/proof.json)

The calculation also shows which details still matter. At full load the 16-cell clock gains time and the 32-cell clock loses time relative to the empty clock. On four cells, distorting the outer ring while preserving its mean squared rod length and empty calibration changes the loaded count by **0.00441236**. The shortcut describes the regular boundary as it is subdivided in time. It is a model result within discrete GR. [Finite clock readings](../../foundations/local_dynamics/free_clock/blocking/results/readings.json) · [Shape control](../../foundations/local_dynamics/free_clock/blocking/results/shape.json)

![The full-load clock changes sign as time subdivisions get finer. Across the mass interval, the quadratic tracks the refined model reading.](../../foundations/local_dynamics/free_clock/blocking/results/clock.png)

## Saturn and Cassini

At LIGO Hanford a wheel tugged a suspended mirror twice and three times per turn. Two one-byte numbers derived from the wheel survey give peak forces of **19.043 and 8.975 piconewtons**. The four measured two-tug amplitudes and five three-tug amplitudes all fall within two quoted measurement errors of those predictions. The wheel’s absolute phase was unavailable. [Hanford forces and signed residuals](../../gravity/rotating_source/results/signed.csv) · [Experiment and metrology](https://arxiv.org/abs/2107.00141)

An extra acceleration proportional to distance is invisible to both rhythms of the balanced wheel. The planet tests ask about it on a larger scale. A coefficient taken from Mars predicts a supplementary perihelion advance for Saturn of **−0.314 ± 0.581 milliarcseconds per century**. That forecast and zero extra advance lie inside both published Saturn ranges. EPM quotes an estimated error. INPOP gives a compatibility interval from its fit. The analyses share observations. [Saturn comparisons](../../gravity/orbits/linear_tide/results.csv) · [EPM study](https://arxiv.org/abs/1306.5534) · [INPOP study](https://arxiv.org/abs/1108.5546)

For Cassini we calibrated Saturn’s orbit and the radio delay on 110 ranges before 2011 using the DE421 ephemeris. We applied the station timing corrections and combined duplicate reductions at the same station and time before scoring. The 86 later reductions have 84 distinct station and time combinations. Across those 84, the median absolute error in one-way-equivalent distance was **60.84 m** with the Mars coefficient and **58.01 m** with zero extra pull. Both miss our **30 m** engineering target. The split holds out later Cassini ranges from the orbit calibration. The published Mars coefficient uses overlapping solar-system data. [Signed range and direction records](../../gravity/orbits/linear_tide/cassini/results/signed.csv) · [JPL tracking archive](https://ssd.jpl.nasa.gov/dat/planets/cassini_range_avg.txt) · [Tracking analysis and scatter scales](https://arxiv.org/abs/1402.6950)

![Cassini range residuals through the early calibration and later forecast, with the direct difference between predictions below.](../../gravity/orbits/linear_tide/cassini/results/forecast.png)

## Atoms near tungsten

Moving tungsten cylinders beside two falling rubidium clouds changed their relative phase by **0.547870 ± 0.000063 radians**. With an independent value of the gravitational constant, the nominal calculation gives **0.546630 radians**. Accounting for the spread of the selected atoms gives **0.546938 radians**, still **0.000932 radians below** the measurement. The cloud-width correction of **+0.000308 radians** is about 4.9 times the **0.000063-radian statistical uncertainty** on the measured phase. The force and potential calculations agree on the same inputs. Unmeasured correlations in the selected atoms and incomplete apparatus geometry limit how precisely this residual tests the gravity law. The experimenters’ separate apparatus calculation gives a residual of **+0.000130 radians**, or **1.58 combined standard uncertainties**, at the same gravitational constant. All of these comparisons use one measured phase. [Cloud assumptions and numerical results](../../gravity/tungsten_phase/results/selected_cloud.json) · [Measured phase, p. 5](https://arxiv.org/pdf/1412.7954#page=5) · [Experimenters’ apparatus analysis](https://doi.org/10.1098/rsta.2014.0030)

## Run the clock calculations

From the repository root, the mass-added clock uses the Python standard library.

```sh
python3 -S -m foundations.local_dynamics.free_clock.action
```

For the signed-angle reference, the first command gives the clock interval at full load. The second reproduces the error certificate.

```sh
python3 -S -m foundations.local_dynamics.free_clock.blocking.readout 0.04
python3 -S -m foundations.local_dynamics.free_clock.blocking.proof --jobs 4
```

In a Python environment with the [weak-field dependencies](../../gravity/vacuum_wave/requirements.txt), these commands calculate the two recoils, echo times and refinement bounds.

```sh
python3 -m gravity.spatial_cell_test.refinement.experiment
python3 -m gravity.spatial_cell_test.refinement.bounds
```
