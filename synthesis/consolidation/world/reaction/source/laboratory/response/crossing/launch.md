# What timing information is in the six height labels?

[Phase archive](https://doi.org/10.7910/DVN/O9IS7Y) · [Experiment, Fig. 1](https://par.nsf.gov/servlets/purl/10340035N#page=1) · [Preparation, supplementary methods p. 2](https://www.science.org/doi/suppl/10.1126/science.abl7152/suppl_file/science.abl7152_sm.pdf#page=2) · [Lattice design, Overstreet pp. 60–62](https://purl.stanford.edu/sr449qv1699) · [Previous timing checks](README.md)

Use the six distinct *input* heights alone. In the earlier Stanford apparatus each Bloch oscillation adds two photon momenta. Check whether a succession of such changes at fixed preparation intervals could describe the labels. The actual launch settings, any timing adjustments and the precision of the labels are unknown. Labels may themselves come from a computed trajectory. Do not equate decimal precision, survey error and launch reproducibility.

Let v be a recoil speed, g the gravitational acceleration and u the signed change in launch velocity before subtracting gravity. A fast atom loses 54 recoils and uses the same outgoing ports as the slow one which gains 54. After the mirror the initially fast *arm* uses the slow outgoing momentum. If the upper apex is after that mirror, its time from the first lattice release at the anchor setting is t. For a common release height and changed release velocity the height change is

    Δh = t u + u²/(2g).

Alternatively start the lattice at the same position and accelerate for a variable time at optical acceleration a = 80g. With f = 1 − g/a, changing the launch adds fu to the release velocity and changes the release height as well. Including the 54 recoils in the ballistic term gives

    Δh = [t − 54v/a] u + f u²/(2g).

For each law scan one through ten Bloch steps per adjacent gap. Fit the height origin and t by least squares at each index sequence. Select the smallest maximum label residual with t between 1.15 and 1.55 s. Record the runner-up. Repeat on the first five heights and report all ten possible next labels and the nearest distance. The latter uses the sixth label to identify a possible index. Also test a 90 GHz blue lattice from the earlier apparatus and a separate literal 2,200 recoils in 17 ms at the label nearest zero. These approximate apparatus descriptions carry no measured tolerance here.

Subtract the 0.82 ms final acceleration, 380 ms drift, 27 braking pair periods and any waiting time to obtain the time to the upper apex from the first splitter. Compare the implied midpoint delay with the schematic delay near zero. Invert this relation at zero wait to report the time available for braking. Keep the 24 cm baseline at the splitter, 24 cm before braking and the literal relative flight including half of the 0.82 ms acceleration as separate options. A pair centred in its slot adds the slot duration times its average relative velocity, with 56 recoils on average over all 27 slots. After braking the separation grows by two recoil velocities until splitting.

Use the original sector, full narrow midpoint steering, all nine runs, within-run subtraction, and both frozen error models from the [protocol](../protocol.md). Compare 48 and 96 time panels per half-flight with boundaries at every kick. Reject the label inversion if a model upper apex would be before the mirror. Treat rounding of the 25 cm wide separation and of the 24 cm baseline to the nearest centimetre as optional sensitivities. The grid comparisons test feasibility conditional on a launch history. Keep fitted settings separate from measured inputs. No S1 simulation trace or phase sets a launch time.
