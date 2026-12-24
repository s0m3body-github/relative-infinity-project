# What does one electron encounter change?

At 50 eV, counting one rotation per encounter brings **all 28 reserved hydrogen measurements** inside the original two-bar criterion. The preceding rule reached 12. Both rules use the original 34-orbital atom and the same 25 measurements at 100 eV. The new rule also loses three previously explained measurements at 54 eV. This is a repair to one energy transfer and a direct test of its limits. [Khakoo et al., Fig. 2(a)](https://doi.org/10.1103/PhysRevLett.82.3980) · [Frozen protocol](protocol.md)

An electron collision can give the right total amount of light and still send the wrong amount in one direction. We tested whether the electrons need to interact some distance apart. Allowing one Bohr radius between them preserves the later absolute light measurement. The backward count remains too low even when the two electron-spin channels can have completely independent strengths. A second experiment measures which magnetic states are occupied. Two of its angles also exclude that more flexible rule. [Williams, original electron counts](https://doi.org/10.1088/0022-3700/14/7/014) · [Williams, 16.5 eV experiment, Fig. 7](https://www.publish.csiro.au/ph/pdf/p98023#page=10) · [Independent spin bounds](data/spin-room.json)

## The historical calibration and its uncertainty

Keep the recorded outgoing spin directions, 256 ticks and the elastic spectator from the original calculation. Each of the 25 helium-scaled counts fixes a rotation at 100 eV on the increasing branch. Their median is 0.00841513 radians. The old rule multiplies that angle by an energy-dependent squared orbital overlap. The repair applies it once at each energy. A third rule gives the encounter a fixed path length and scales its duration inversely with speed. The known failure at 50 eV motivated these hypotheses. All 28 values were excluded from parameter calibration. [Original atom and all three replays](data/crossing-34-original.json) · [Source and detector axes](../angular_exchange/heldout.py)

| 50 eV test | Within two displayed bars | Predicted count at 107° | Signed difference in side-specific bars |
| --- | ---: | ---: | ---: |
| Historical squared overlap | 12/28 | 0.00585592 | +4.050 |
| One rotation per encounter | **28/28** | **0.00472048** | **+1.947** |
| Duration proportional to inverse speed | 27/28 | 0.00476862 | +2.036 |
| Published convergent close coupling | 28/28 | 0.00454481 | +1.621 |

The measured 107° count is 0.00366969 Bohr²/sr. Under the original independent two-pixel shift of the training centres, 27 of the 28 predictions stay inside throughout. Moving each 50 eV figure marker and bar to its adverse pixel picks leaves 26 guaranteed passes. The sensitive angles are 107° and 117°. Allowing all 25 training inputs to move across a full plotted bar leaves 24 guaranteed passes. With the independently seeded 34-orbital atom the same prescription reaches 27/28 and gives +2.047 bars at 107°. The 12-orbital seeded control and both 36-orbital controls reach 28/28. Zero rotation lies inside the complete nominal 50 eV interval. These observations measure the energy dependence only in conjunction with the independent training. [Seeded atom](data/crossing-34-seeded.json) · [All controls and signed scores](replay.json)

At 54 eV the old predictions at 20°, 100° and 130° all covered the measured counts. The constant rotation gives signed residuals of −2.86, −2.33 and −2.10 quoted errors. The published optical calculation gives −1.03, −0.74 and −1.00. At 54.4 eV the simpler prescription also loses the old forward 2p success. Both historical and constant rotations still cover the six original elastic-to-excited ratios. The archive retains all three molecular corrections and both generations of optical calculation. [Signed controls and reproducer](controls.py) · [1987 measurements and reductions](../original.py)

The complete angle calculation rules out an energy-only fix on the original rotation branch. Write the intensity as a quartic in the half-angle coordinate divided by \((1+x^2)^2\), with \(x=\tan(\alpha/2)\). Isolate all band crossings on \([-1,1]\), including the turning points, then intersect every admissible interval. The 28 nominal 50 eV counts allow −0.10172 to +0.01051 radians. Even the wider pixel choices stop at +0.02746. At 54.4 eV the forward 2p count and the backward total together require **+0.07549 to +0.15038**. The full-bar upper calibration at 100 eV is +0.04778. Every monotone energy law misses at least one of these conditions. Even an arbitrary angle at 54.4 eV gives at most **1.50477** for the 100° ratio of 2s to 2p, against a measured lower endpoint of **1.54**. On the seeded atom the maximum is 1.47856. Extending the trial to an entire rotation gives maxima of 1.50747 and 1.48127, respectively. A direct detector evaluation reproduces both maxima. This isolates a required change in which outgoing states receive the excitation. [Complete polynomial windows](data/windows-34-original.json) · [Independent target](data/windows-34-seeded.json) · [Band inversion](requirements.py)

## An interaction across one Bohr radius

Use two positions separated by a fixed distance \(d\). For each open excited channel form the bound atomic wave at the first electron and a flux-normalized free projectile wave at the second. Interchanging the positions gives a second amplitude. Add these amplitudes for the spatial singlet and subtract them for the triplet, dividing each by \(\sqrt{2}\). Average products of these pair amplitudes over all orientations and allowed radii to form a positive matrix \(D_{JS}\) for each total angular momentum and spin. The ground channel is a spectator. The unitary update \(U_{JS}=\exp(i\pi gD_{JS}/\Lambda)\) has the reciprocal completion \(USU^T\) on the original scattering matrix. The starting collision supplies Coulomb dynamics, the isolated atomic orbitals, exchange statistics and the detector’s high-angular-momentum completion. [Finite angular and radial rule](material.py) · [Earlier coincident limit](../pair_contact/README.md)

The primary \(d=1\) Bohr radius is the isolated 1s exponential length. Half and two Bohr radii test range sensitivity. The 100 eV coincident scale \(\Lambda=0.16924769\) stays fixed. All 25 helium-normalized counts give one joint strength \(g=0.495401\) by minimizing squared side-specific bar residuals. The continuous search over −1 to +1 encloses the primary minimum between 10.7318369 and 10.7318489. This joint calibration and the historical median procedure answer different questions. [Fit and 25 signed residuals](data/fit-d1-r8-a6.json)

For the smaller radial distance \(r\) and the larger \(s=r+dv\), integrate with weight \(4\pi rs\,dr\,dv\), \(0\le v\le1\), \(r\ge d(1-v)/2\). Include both orderings. At zero distance the previous singlet matrix and the triplet node reproduce to \(6\times10^{-17}\) on the checked sectors. A separate sum over all magnetic projections checks the finite-distance shortcut. Increasing radial and axial quadrature from (8,6) to (12,10) changes the fitted forward count by less than \(4\times10^{-9}\) Bohr²/sr. The eight incident energies retain flux within \(4\times10^{-12}\) on the primary atom. These numerical checks have narrower scope than the physical target and interaction assumptions. [Independent matrix checks and refinement](data/geometry-check.json)

| 54.4 eV primary observable | Experiment | Finite one-Bohr pair | Published reference |
| --- | ---: | ---: | ---: |
| Integrated 2p, James, Bohr² | 2.130 ± 0.213 | 2.31575 | 2.27193, interpolated CCC |
| Integrated 2p, Williams, Bohr² | 2.79 ± 0.24 | 2.31575 | 2.8526, Kingston et al. |
| 10° 2p, Bohr²/sr | 7.54 ± 0.71 | 6.36285 | 6.97, coupled-channel optical |
| 100° 2s + 2p, Bohr²/sr | 0.00601 ± 0.00059 | 0.00410882 | 0.00553, coupled-channel optical |
| 100° 2s/2p | 1.78 ± 0.24 | 1.24710 | 1.73, Kingston et al. |

Williams's widths are the two-standard-deviation widths printed in the paper. James's 10% allowance is an absolute calibration. The 12- and 36-orbital targets give respective totals of 2.36305 and 2.38808 Bohr². Across the primary strength range the forward 2p count per unit integral is at most 2.76861/sr. The forward electron count and the James optical allowance together require at least 2.91507/sr, even with an adjustable common brightness. The fitted shell passes all 28 reserved 50 eV counts. Every shared strength in its stated range also passes that panel. The maximum backward sum is 0.004309 Bohr²/sr. Giving the two spins independent strengths increases the upper bound to **0.004430**, still below **0.00542**. The stronger exclusion covers the full two-dimensional strength square on the specified one-Bohr geometry. [James optical experiment](https://doi.org/10.1103/PhysRevA.55.1069) · [Continuous strength bounds](data/bounds-34-d1-r8-a6.json) · [Independent-spin calculation](spin_room.py)

Bray and Stelbovics independently tabulate integrated 2p values of **2.32 and 2.26 Bohr²** for 70 and 80 coupled states at this same energy. We traced each corresponding angular panel in Fig. 4, including overlapping curves, a two-pixel horizontal allowance and axis placement. Both forward shape intervals straddle 2.915/sr. The 70-state backward sum remains below 0.00542 with either a two- or four-pixel ordinate allowance. For 80 states changing this allowance moves the upper bound from 0.00538 to 0.00554. The 1990 coupled-channel optical reference in the table has its own total of 0.815π Bohr² and its own forward shape of 2.722/sr. These experiments and calculations constrain different parts of the same collision. [Bray and Stelbovics, Fig. 4 and Table II](https://doi.org/10.1103/PhysRevA.46.6995) · [Reconstruction and axis sensitivities](data/reference.json)

## A signed measurement of what the atom remembers

At 16.5 eV Williams measured the fraction \(\lambda\) of the 2p population in the magnetic state with projection zero, and the real and imaginary parts of the normalized coherence \(\langle a_1 a_0^*\rangle\). Both angular and polarization coincidence methods were used. This is a different observable on the apparatus used for the resolved 2s and 2p intensities. The normalized quantities are independent of overall brightness. The seven angles give 21 measurements. At one displayed bar the shell reaches **14/21** and Wang's close-coupling curve reaches **17/21**. Both reach **21/21** at two bars. The raw seeded atom also reaches 14 and 21. The original paper describes agreement within experimental uncertainty. The counts here use the explicitly defined plotted-bar test. Including marker and trace uncertainty, 13 of Wang’s readings pass throughout, three miss throughout and five depend on the picks. [Williams, Fig. 7](https://www.publish.csiro.au/ph/pdf/p98023#page=10) · [Native marker and curve picks](data/williams1998_fig7.csv)

At 20° the measured zero-projection fraction is 0.6997 ± 0.0400. The shell gives 0.7356 and Wang gives about 0.7370. At 60° the measured fraction is 0.8497 ± 0.0498, the shell gives 0.7708 and Wang gives about 0.8109. With one strength the first measurement requires \(g\ge0.2634\) and the second requires \(g\le-0.1257\). Enlarging the experimental endpoints by four native pixels still leaves disjoint intervals. The 20° Wang trace is close enough to an endpoint for its pixel choice to matter. The 60° reference passes throughout its trace allowance. Allowing a different strength for each spin still leaves **zero** admissible cells among the 1,048,576 cells covering their square, even with the enlarged experimental bars. This is an exclusion of this pair-density law at the one-bar criterion. The two-bar data allow many strengths. [Signed density bounds](data/phase-bounds.json) · [Two-strength exclusion](data/spin-room.json)

The next physical target is the **direction and relative phase of the outgoing 2p magnetic amplitudes**. Compute the projectile wave in the collision field when constructing the pair-density matrix. Its free radial wave is an explicit assumption here. Freeze the resulting kernel on independent atomic and incoming collision inputs, then predict the 20° and 60° populations and the 100° sum and split together. Keep the 50 eV return, both absolute optical scales, all 1987 molecular reductions and both 16.5 eV panels in the score. [Project priorities](../../../../../synthesis/counterexamples/README.md#first-priority-for-research)

## Reproduction

The registered measurements and their controls replay with standard-library Python. The finite scattering and quadrature calculations use the existing NumPy/SciPy environment from the [seeded collision study](../spectral_target/README.md). Files named by energy and target store the finite measurements at the stated preparation. The independent-spin square is a relaxation for diagnosing failures. Its strengths are free throughout that test.

~~~sh
python3 -S -m unittest simulator.test_separated_pair simulator.test_pair_contact simulator.test_angular_exchange
python3 -S -m simulator check --case hydrogen-per-encounter-50ev --json
python3 -S -m simulator check --case hydrogen-separated-phase-16 --json
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=build/hydrogen-collision-response/env/bin/python
pkg=quantum.electron_current.collision_light.response.separated_pair
prior=quantum.electron_current.collision_light.response.spectral_target
work=build/hydrogen-separated-pair
mkdir -p "$work"
"$py" -m "$prior.solve" 36 50 54 55 100 200 --directory "$work/collision" --workers 2
for n in 34 36; do "$py" -m "$pkg.crossing_build" "$n"; done
for n in 12 34 36; do "$py" -m "$pkg.crossing_build" "$n" --seeded; done
"$py" -m "$pkg.build" --fit 16.5 19.6 50 54 54.4 55 100 200
for n in 12 36; do "$py" -m "$pkg.build" --states "$n" 16.5 19.6 50 54 54.4 55 100 200; done
"$py" -m "$pkg.build" --fit --orders 12 10 100 54.4 16.5
for d in .5 2; do "$py" -m "$pkg.build" --fit --distance "$d" 100 54.4 16.5; done
"$py" -m "$pkg.bounds" --all
"$py" -m "$pkg.bounds" --orders 12 10
for d in .5 2; do "$py" -m "$pkg.bounds" --distance "$d"; done
for n in 12 36; do "$py" -m "$pkg.bounds" --states "$n"; done
for part in requirements verify_geometry reference phase_build phase_bounds spin_room; do "$py" -m "$pkg.$part"; done
~~~

Both preparations replay 258 registered comparisons. The comparison and parity commands return 1 for the recorded discrepancies. The signed control tables can be rebuilt in the work directory. [Verification, target sensitivities and input hashes](replay.json)

~~~sh
for prep in ideal stage-survival; do
    python3 -S -m simulator check --preparation "$prep" --json > "$work/check-$prep.json" || test $? -eq 1
    python3 -S -m simulator parity --preparation "$prep" --json > "$work/parity-$prep.json" || test $? -eq 1
done
python3 -m unittest discover -s simulator -t . > "$work/unit.log" 2>&1
python3 -S -m unittest simulator.test_separated_pair simulator.test_pair_contact simulator.test_spectral_target \
    simulator.test_material_channels simulator.test_angular_exchange simulator.test_collision_transfer \
    simulator.test_collision_response simulator.test_collision_light simulator.test_orbital_mixing \
    simulator.test_prompt_light > "$work/hydrogen-tests.log" 2>&1
python3 -S -m "$pkg.replay" --work "$work" --out "$work/replay.json"
~~~
