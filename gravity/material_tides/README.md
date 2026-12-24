# How much of a body's shape does gravity need?

A vibrating liquid drop lets us test how much detail a finite description needs. Imagine measuring how much work it takes to dent the surface in three different shapes. For these shapes an entire distribution of angular contact distances can be replaced exactly by two distances and their relative weight. If surface work is local and proportional to area, a single surface tension determines all three responses. The first statement follows from which shapes the experiment resolves. The second is a physical assumption the measured frequencies can test. [Derivation and finite readout](derivation.md#what-the-drop-can-resolve)

| Question | What the observations decide |
| --- | --- |
| Can one calibration predict two more vibration modes? | Five tin drops and one indium drop each had three measured resonances. Calibrating on the lowest frequency leaves 12 predictions. Three specimens agree simultaneously at the printed scan increments, five with an extra 1% operating allowance, and all six with 5%. An exact inequality shows why spreading a positive surface force over nearby angles cannot fix the first tin drop. [Measurements](measurements.md#molten-drops) |
| Does knowing the Moon's surface response determine its exterior gravity? | A uniform elastic Moon calibrated on the degree-two gravitational tide predicts a surface response of 0.04037. Laser altimetry gives 0.0387 ± 0.0025. The same calibration predicts 0.01048 for the next gravitational tide. GRAIL gives 0.0163 ± 0.0007. The Moon's interior matters even when its surface rise looks right. [Two observables](measurements.md#one-rigidity-for-the-moon) |
| How much information does the lunar tracking actually resolve? | Assume one weak material difference between the near and far sides. Symmetry and reversible work reduce a map from five input shapes to seven output shapes to one coupling once its axis is given. Calibrating on one lunar angular response predicts the other three within 1.21 combined marginal errors. Assigning the same effective value to all four fits those data too. Six early-April tracking estimates also predict seven later estimates about equally well under both descriptions. [Angular and dated tests](measurements.md#three-angular-responses-and-seven-later-arcs) |

![Measured drop frequencies and lunar tidal responses with predictions reserved from calibration](results/material_tides.png)

**One material number can be derived.** On a uniform elastic reference Moon, different depths contribute to the first-order exterior tide with an explicit positive weight. The entire radial profile enters through one weighted average. A near side that is stiffer at every depth gives the opposite sign to the observed excess. If the contrast grows linearly from the centre, the observation requires a near-side surface modulus about 0.89% below the spherical reference. Its 0.18 percentage-point width reflects the order-zero tracking error alone. The absolute calibration depends on the assumed interior. [Work integral and finite-sampling bound](derivation.md#deriving-the-material-coefficient-from-shear-work)

**What is simpler than a full field calculation?** To forecast the quoted observations, one can retain finite angular moments, one measured material scale for each drop, and one effective high-order lunar response. The outer potential of compact moving matter has an explicit truncation bound at any exterior radius. Bringing a clock closer increases the number of moments needed for the same worst-case precision. An inner density interface can move while the outer surface holds exactly the same shape. That counterexample identifies information a surface-only theory discards. [Exterior bound and material counterexample](derivation.md#what-a-clock-can-read-outside)

**What does this buy over GR?** This extension of Hajduch assumes reversible material work and the ordinary weak-field coupling of displaced mass. The finite calculation identifies which material details can be omitted for a specified measurement and gives exact tests for some of those omissions. Classical surface mechanics and weak-field gravity already admit these reductions. Homogeneity, locality, a near–far axis and an independently determined spherical background each have a physical cost. A universal improvement over GR would require a common matter law to derive one of those inputs and predict a further observable without refitting it. The uniform reference now supplies that conversion for an arbitrary small radial contrast. The remaining empirical step is to determine the weighted contrast independently of the tidal gravity used to infer it. Park and colleagues used seismic, crustal and thermal information to investigate precisely that interior question. [Source and interior inversion](https://doi.org/10.1038/s41586-025-08949-5)

## Reproduction

The archived measurements and observation operators run offline with Python from the project root.

~~~sh
python3 -S -m gravity.material_tides.study --out build/material-tides/reproduction
python3 -S -m unittest simulator.test_material_tides
python3 -S -m simulator check --case molten-drop-shape-modes --table
python3 -S -m simulator check --case lunar-tide-height --table
python3 -S -m simulator check --case lunar-tide-degree-three --table
python3 -S -m simulator check --case lunar-tide-angular-orders --table
python3 -S -m simulator check --case lunar-tide-april-arcs --table
~~~

The frequency precision case and the uniform-Moon degree-three case retain open discrepancies for both models. The complete suite passes 424 implementation checks and now covers 114 empirical cases in each preparation mode. All 109 earlier comparison records reproduce exactly. [Numerical results](results/comparison.json) · [Rebuild the archives and orbit calculations](measurements.md#rebuild-the-data)
