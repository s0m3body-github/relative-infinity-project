# How much of a turning wheel can a mirror feel?

At LIGO Hanford a wheel carrying five tungsten weights turned beside a suspended mirror. Two sat opposite each other. Three sat farther out, equally spaced. The first group pulled the mirror twice each turn and the second group three times. From the masses and positions measured with the rotor at rest, can we say how strong each tug will be? [Ross et al., apparatus and force measurements](https://arxiv.org/pdf/2107.00141)

**Two numbers, rounded to one byte each, suffice for the two measured force amplitudes.** Each records how much weight sits in one pattern and how far out it sits. The receiver also needs the location and direction of the wheel relative to the mirror, the mirror mass, the units and the weak gravitational law. The calculation uses no measured tug to set either number. A piconewton (pN) is one trillionth of a newton. [Inputs](data/survey.csv) · [Derivation and decoder](derivation.md#the-two-numbers)

| Peak force | Two-byte prediction | Largest representation error over the survey ranges | Measured at 9.56 turns/s | Published extended-body prediction |
| --- | ---: | ---: | ---: | ---: |
| Twice per turn | 19.043 pN | < 0.167 pN | 19.28 ± 0.21 pN | 19.16 ± 0.14 pN |
| Three times per turn | 8.975 pN | < 0.137 pN | 9.15 ± 0.24 pN | 9.06 ± 0.09 pN |

The error bound compares the short description with the entire surveyed rigid-body model at the **same** dimensions. The error bars in the last two columns describe the measurement and the authors’ model uncertainty respectively. Changing the actual wheel-to-mirror distance within its quoted range changes both predicted forces together. Four twice-per-turn measurements and five three-times-per-turn measurements are available. Both descriptions are within two quoted measurement errors on all nine. [All signed residuals](results/signed.csv) · [Survey sensitivity](results/metrology.csv) · [Ross et al., Tables I–IV](https://arxiv.org/pdf/2107.00141#page=10)

The distinction between two weights and three is physical. Imagine replacing the three outer weights by six half-weights at the same radius. The total mass, centre of mass and ordinary quadrupole all stay the same. The three-tug signal disappears exactly. The mirror can distinguish something that every description ending at the quadrupole throws away. Conversely, rotating the whole wheel to a different starting angle moves the tugs within a turn and preserves both amplitudes. The experiment lacked the absolute rotor phase for a timing test. [Symmetry and limits](derivation.md#which-detail-survives-a-turn)

![Two- and three-tug force measurements with the finite and published predictions, and the optical and gravitational response differences in a separate run.](figures/hanford.png)

The shaded bands in the first two panels show the published model uncertainty. The bars in all three panels are measurement uncertainties. In the last panel the dotted prediction keeps the leading source moments at full precision. The solid one also keeps the first correction for the shape of the weights and mirror. [Numerical values behind the figure](results/optical.csv)

Virgo also measured the phase of a rotating source against an optical shaft reference. A second laboratory reversed both shafts of a two-bar source. The experiments test how much timing information the amplitude-only Hanford wheel leaves open. [Virgo source delay](virgo_phase/README.md) · [ETH shaft reversal](rotating_bars/README.md)

## Does the force law matter?

We also let each rival law choose its own strength. Only the twice-per-turn readings from the three interior rotor speeds set that scale. We then used the geometry to predict the three-times-per-turn signal at the slowest and fastest speeds. Neither target reading entered the calibration. All three models use the same three controls, rigid geometry and published force reduction. This is a retrospective, disjoint-run comparison within the 2019 experiment. [Control and prediction records](results/force_transfer.csv)

| Pair force at separation d | Predicted three-tug amplitude | Prediction minus 8.79 ± 0.32 pN | Prediction minus 9.15 ± 0.24 pN |
| --- | ---: | ---: | ---: |
| Inverse distance | 7.691 pN | −1.099 pN | −1.459 pN |
| Inverse square | 9.079 pN | +0.289 pN | −0.071 pN |
| Inverse cube | 10.369 pN | +1.579 pN | +1.219 pN |
| Published multipole ratio, same calibration | 9.078 pN | +0.288 pN | −0.072 pN |

Even allowing all survey dimensions to vary together and arbitrary correlations among the quoted measurement errors, the fastest reading misses the inverse-distance alternative by at least 3.33 error units and the inverse-cube alternative by at least 2.24. At nominal geometry the inverse-square residual is 0.071 pN. The observations are inferred forces. The published reduction includes a Newtonian torque correction, so an independent test of a different force law in the underlying detector signal would also have to recompute the torques and suspension response. This comparison tests three specified distance laws. Many other radial functions could share the two measured amplitudes. [Calibration, bounds and assumptions](derivation.md#testing-the-distance-law)

One force survives both tests undetected. An extra pull proportional to separation acts as if all the rotor mass sat at its centre. That centre stays still, so the extra pull produces no rhythm at all. On a finite table of radii, preserving the exterior forces when a point mass is spread onto a spherical shell allows exactly this extra term under the stated interpolation. Planetary orbits can see it. Calibrating it on Mars gives a small backward drift at Saturn. Two published orbit fits also permit zero. [Finite derivation](derivation.md#the-force-law-the-wheel-cannot-see) · [Saturn measurements and signed predictions](../orbits/linear_tide/README.md)

## What happens at a tighter precision?

On 3 September 2020 another Hanford team compared the rotor with a calibrated laser. Gravity pulled the **X-arm mirror**. Radiation pressure pushed the **Y-arm mirror**. The interferometer recorded both with its common differential readout. The two drives exchanged nearby frequencies on successive runs. The authors report eight paired differences between the optical and gravitational responses. All eight are positive, between 0.56% and 1.48%, with individual uncertainties of 0.92 to 1.22 percentage points. The 2019 strain calibration also used the photon calibrator. [Jones et al., methods and Fig. 5](https://arxiv.org/html/2609.01917v2)

If we reuse only the unrounded leading moments, their approximate forces would account for about **0.48–0.91%** on the authors’ normalization. Keeping the next shape term reduces that contribution to **0.058–0.065%**. The tighter calculation bounds the omitted geometry below 0.012 pN at either frequency throughout the survey ranges. Both this prediction and the published zero relative offset meet the stated criterion on all eight differences. The shared readout, metrology and optical power scale limit any interpretation of the common sign. [All arm differences and uncertainty bounds](results/optical.csv) · [How the optical comparison works](derivation.md#two-mirrors-and-one-readout)

## What this tells us about finiteness

For these two readings we use the conventional smooth mass distribution as a reference and bound the difference from a finite calculation. Two measured features of its mass distribution and a tolerance still determine when to stop calculating. At the finer precision, the spread of matter inside the weights and the mirror becomes worth keeping. For timing a tug, the starting angle also matters. Nothing in that argument assigns a smallest length to nature or makes the mirror’s motion depend on a human observer.

This is a simplification of the information needed to **predict a specified record**. Ordinary inverse-square gravity admits exactly the same reduction. The experiment consequently supplies evidence about which source details carry an observable gravitational signal. It gives Hajduch no independent advantage in the force law and makes no measurement of a proposed computational dimension. A sharper next test would move the source. Virgo published measurements at two distances. The pre-adjustment survey and the signal-inferred distance must be kept separate when using one position to forecast the other. [Weak-field assumptions](../mutual_fall/README.md) · [Virgo near and far measurements](https://arxiv.org/abs/2011.03728)

A more fundamental target is the way nearby falling bodies approach or separate in empty space. The inverse-square field gives a zero sum over the three perpendicular relative-acceleration gradients outside matter. The extra linear pull would add equally to all three. Deriving that sum from the same local exchanges that determine clock rates and light propagation would remove an independent assumption about gravity. [Local dynamics and the open matter–geometry law](../../foundations/local_dynamics/README.md#can-one-local-law-describe-the-whole-universe)

The two bytes are a sufficient encoding in a specified family. The installed wheel remains in the same two bins throughout its survey range. Someone who already knows this wheel and its calibration can store those bytes once and need receive no new shape information on later runs. Changing the design, precision or question can change the size of the description. [Encoding, bounds and phase control](derivation.md#the-two-numbers)

## Reproduce the study

Run the following from the project root using the Python standard library. The three simulator cases score the two 2019 force harmonics and the 2020 cross-arm comparison. The separate distance-law calculation reuses the 2019 measurements and is included in the exported tables.

```sh
python3 -S -m unittest simulator.test_rotating_source
python3 -S -m gravity.rotating_source.study --out build/hanford-rotor/reproduced
python3 -S -m simulator check --case hanford-rotor-2f --table
python3 -S -m simulator check --case hanford-rotor-3f --table
python3 -S -m simulator check --case hanford-gravity-light --table
```

The optional independent volume integration requires NumPy. The plot uses Matplotlib. The extraction uses PyMuPDF and the original source bundle. All measured numbers needed for the standard-library replay are included. [Apparatus survey](data/survey.csv) · [2019 force peaks](data/forces.csv) · [2020 run frequencies and GPS times](data/runs.csv) · [Fig. 5 upper points](data/arm_ratios.csv) · [Fig. 5 differences](data/arm_differences.csv) · [Provenance](derivation.md#data-provenance)

```sh
python3 -m gravity.rotating_source.volume_check
python3 -m gravity.rotating_source.figure --out build/hanford-rotor/hanford.png
curl -fL https://arxiv.org/src/2609.01917v2 -o build/hanford-rotor/2026-source.tar
python3 -m gravity.rotating_source.extract build/hanford-rotor/2026-source.tar --out build/hanford-rotor/vector
```
