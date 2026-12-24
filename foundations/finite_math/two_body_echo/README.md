# How much of a gravitating body does an observation need?

How many internal layers of a sphere can an outside clock distinguish? To predict the initial attraction between two separated spherical bodies in weak gravity, we need one mass for each. Send light through their centres and time its return, and some of the interior becomes visible. Repeat that experiment at three separations and even that dependence can cancel. The number of facts about a body that matter depends on what we ask it to do.

A clock at infinity can also be removed from this calculation. A freely falling clock times a light echo through a static weak field. To predict the gravitational part of its return time, one needs only the variation of free-fall acceleration **between the two endpoints**. Adding a constant to the gravitational potential, or adding the same acceleration everywhere, leaves the record unchanged. A constant tide, meaning a fixed change in free-fall acceleration per metre, changes the return time in proportion to the cube of the separation. [Local tidal derivation and independent nonlinear GR check](derivation.md#an-echo-from-the-tide-on-a-finite-path)

## Two bodies and one clock

Release the same two transparent, weakly gravitating spheres from rest in three separate trials. A clock at the centre of one sends a pulse to the centre of the other and times its return. Set the initial centre distances with physical rulers to half, once and one-and-a-half times a chosen length. Subtract twice the middle return time from the sum of the other two. To first order in gravity the answer is

$$
\tau(L/2)-2\tau(L)+\tau(3L/2)
=2\log(3/4)\,\frac{G(M_A+M_B)}{c^3}.
$$

The coefficient is **−0.575364145**. The initial relative acceleration in the middle trial independently supplies the mass scale. No density profile or material-specific clock fit enters the difference. A single absolute return time does depend on how mass is distributed. Two explicit interiors give every one of these echoes and the same exterior recoil, yet a probe placed inside falls four times as fast in one as in the other. The three-release relation is a prediction awaiting a measurement. [Derivation, initial conditions and counterexample](derivation.md)

## What the measurements let us discard

| Physical record | Sufficient description at the stated precision | What the data resolve |
| --- | --- | --- |
| A balanced wheel beside a suspended Hanford mirror | Two quantized angular mass moments predict the 2f and 3f force peaks to 0.167 and 0.137 pN over the apparatus survey. | Replacing the three outer slugs by six half-masses erases 3f while preserving the quadrupole. A linear pair force is invisible at both frequencies, and a Mars–Saturn comparison probes it. [Rotating source](../../../gravity/rotating_source/README.md) · [Orbital residuals](../../../gravity/orbits/linear_tide/README.md) |
| Starlight during eclipse | For the leading solar bending term, a path extending ten impact parameters on each side retains 99.50% of the full angle. | The largest change for Bruns’s 20 stars is 0.00575″. Removing the spatial-curvature response instead raises the error of one reduction from 0.0650″ to 0.318″. [Star records and scale sensitivity](measurements.md#eclipse-starlight) |
| Force between two gold spheres | Four harmonics of the ideal drive bound the entire force-waveform truncation error by 0.178 fN at the independent value of G. | On the 48 interior distance bins, the four-harmonic and inverse-square laws both retain the measured curvature. Both show a residual in the near part of the curve. [Archive, controls and signed results](measurements.md#two-gold-spheres) |
| A moving lead pendulum and a gravity gradiometer | One term proportional to the squared detector baseline suffices for the three-direction sum. | The prediction is −4.163 mE. Evaluating all six proof-mass positions gives −4.162 mE. The measured value is −3.985 ± 0.310 mE at two sigma. Ignoring the detector size gives zero. [Apparatus reconstruction](measurements.md#the-gravity-gradient-of-a-moving-pendulum) |

![Measured force between gold spheres and measured three-direction gradient of the lead pendulum alongside the finite and standard predictions. Shading marks the gold calibration bins.](figures/source_records.png)

## What this buys over GR

There is a saving in the **description of the physical state**. For arbitrarily layered spherical bodies, five independent numbers suffice for both initial accelerations and both central echo histories as the release separation varies. The three-release difference needs just one. For a stated precision even the three interior numbers can be transmitted as bounded integers. There is also a short way to select the exterior force law. In an additive isotropic field, require that spreading a point source into a spherical shell preserve its exterior potential. On the specified finite radial grid this fixes the potential from two boundary values. A nonzero force then has the inverse-square form. Spherical redistribution is a physical assumption that observations can challenge. [Finite derivation](derivation.md#which-physical-rule-selects-the-exterior-law)

For the fifth dimension in the author’s proposal, the clock result gives a precise interpretation in this sector. The measurable input is how the gravitational potential changes the relative fall of neighbouring bodies. A separate computational state would earn an independent physical role here if fixing that relative fall and the apparatus state still left a clock outcome it could predict.

Weak-field GR admits these same reductions. It already predicts the finite pendulum signal and expresses distant solar bending in one line. The measurements establish how much detail these records can resolve. A saving in the number of independent **laws** still requires deriving the common response of ordinary matter, clocks and light from a smaller physical input. The first target for that comparison is the response of binding energy when the body itself changes internal state. Its exterior mass must then be predicted from its constituents. [Existing GR reduction of extended objects](https://arxiv.org/abs/hep-th/0409156) · [Project’s matter and binding results](../../../gravity/material_universality/charged_binding/README.md)

The spherical follow-up now derives the self-binding term from comoving shell work and predicts the mass change when energy escapes. A finite two-width proof identifies the extra input that makes a moving shell and a clock read the same geometry. The case of binding within an individual atom still needs its matter dynamics. [Work, material fall and the two solar tests](../../../gravity/spherical_collapse/shell_work/README.md)

## Reproduction

Run from the project root. The checked-in data suffice for the standard-library calculations. The optional `--plot` switch requires NumPy and Matplotlib. The figure extraction requires PyMuPDF and NumPy.

```sh
python3 -S -m unittest simulator.test_finite_source_echo
python3 -S -m foundations.finite_math.two_body_echo.study --out build/two-body-echo
python3 -S -m simulator check --case gold-sphere-force-shape --table
python3 -S -m simulator check --case gold-sphere-gravity-transfer --table
python3 -S -m simulator check --case lead-pendulum-gradient-sum --table
```

On 2 December 2026 all 399 implementation checks passed. The ideal and stage-survival replays each covered 106 measured cases. The three new cases meet their stated criteria for both models. Across the suite, 42 Hajduch and 39 reference cases have open discrepancies in each preparation.

[Reproducible outputs](results/comparison.json) · [Measured records and extraction instructions](measurements.md) · [Earlier compact-shell echo](../../../gravity/budget_exchange/README.md)
