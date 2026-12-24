# Sources and reproduction

## The quench marks and the absolute scale

Kauppila, Ott and Fite compared delayed Lyman-alpha radiation from quenched 2s atoms with prompt light from the collision. Equation 9 converts the measured ratio into a total using the quench polarization −0.323 and a separately measured prompt-light cross section. From 15 to 200 eV that cross section comes from Long et al. normalized to Born at 200 eV. The authors give plotted statistical standard deviations and no shared normalization covariance. Equation 7 uses an effective cascade coefficient of 0.23 on the 3p integral. Experimental uncertainty in that coefficient is unavailable. The signed distances in the replay use the upper or lower bar according to the sign of the residual. Each comparison also reports the common scale interval that would keep all three yields within two bars. The predictions use the published scale. The separate common-gain calculation multiplies the predicted cross sections. Its allowed gain interval is the reciprocal of the allowed observational scale interval with endpoints interchanged. [Author report, experimental method and figure](https://ntrs.nasa.gov/citations/19700001322) · [Frozen choices](quench-protocol.txt)

The report PDF has SHA-256 `497804f358fba29c598627bf78d3ac4bd905210b34ee3ba9b9d06f9c4c7f0060`. Use `pdfimages -f 35 -l 35 -png` on the PDF and rotate the page image 90 degrees clockwise. In the 3246 × 2389 native frame the origin is the upper left. The figure's vertical scale is linear and its horizontal scale logarithmic. The extraction uses the sloping zero and 0.24 lines and the skew of the 10 and 1000 eV ticks. The native marker centers, both bar caps and the solid curve are available as pixels. At 200 eV the curve crosses the mark. Its center is interpolated locally from the printed solid trace on either side. Allowing three vertical pixels separately on each pick gives a nine-pixel allowance at the two-bar scoring edges. Six horizontal pixels give the graphical energy intervals used to identify the three settings. [Picked coordinates](data/fig6-pixels.csv) · [Calibration equations](figure.py)

After scoring the paper’s plotted Born curve we added a second reference from Curtin with the same frozen cascade, measurements and criterion. The reference ZIP has SHA-256 `26c6a2d91b658ab7a581c3b62b903161be26e9a3cd61ab1955e3caeadc181a84`. Its root README gives integrated cross sections in Bohr radii squared. Its filenames put the final state first. Read `2S.1S`, `2P.1S` and `3P.1S` for excitation of ground-state hydrogen. The header in each file confirms the transition direction. The archive uses target angular momenta up to 9, 30−l radial functions and total angular momenta up to 300. For each nominal energy we use linear interpolation of each cross section between its adjacent tabulated energies. We archive both endpoints and the result of log-log interpolation. The quench predictions include the same 0.23 cascade and divide by π to give figure units. The endpoint comparisons quantify sensitivity to the available tabulation. [Curtin table archive](https://atom.curtin.edu.au/CCC-DB/H/I/ELECTRON_IMPACT/e-H_XSEC_LS.zip) · [Method paper](https://doi.org/10.1103/PhysRevA.46.6995) · [Selected source rows](data/ccc-ground.csv)

## Replaying the finite and measured tests

Run from the project root. The following commands use only the standard library and archived collision data.

~~~sh
python3 -S -m unittest simulator.test_orbital_mixing simulator.test_material_channels simulator.test_angular_exchange simulator.test_collision_transfer simulator.test_collision_response simulator.test_collision_light
python3 -S -m simulator check --case hydrogen-material-mixed-s-over-p --json
python3 -S -m simulator check --case hydrogen-metastable-quench-yield --json
python3 -S -m simulator check --case hydrogen-metastable-quench-ccc --json
~~~

The ratio case exits with status 1 for the remaining discrepancies. The quench cases score the same three readings with separate references. Each has a passing finite measurement verdict. The 25-angle fits, full actual channel arrays, signed electron and photon controls, and both independent target spaces are retained. The complete historical one-bar strength envelope is undefined for the active ground-state contact because some lower endpoints lack an inverse. [Primary results](data/results34.json) · [Second target](data/results36.json) · [Historical inputs](../material_channels/README.md)

To regenerate the numerical collision inputs use the NumPy, SciPy and UMFPACK environment used by the preceding material-channel study. Run the following from the root with that environment's Python. The 55 eV capture reuses the same radial mesh, projectile exchange prescription, material radius and 113 partial waves. At this previously unsolved energy the archive records its flux error and an empty prior-column comparison. The detector subtracts the direct contribution once before the same analytic Born completion. The spectral contact uses the newly captured zero-contact column in the baseline and amplitude correction. Using the older detector column in the baseline alone produced a small mismatch against the direct calculation. The regression checks all 25 fitted angular readings against the direct solver. Two numerical projector orders, 144 and 224, differ by less than 0.000005 in the three primary quench yields. Replacing the nominal 55 eV calculation with 54.4 eV moves its prediction from 0.089766 to 0.089994. [Collision generation](quench_capture.py) · [Integrated detector](quench.py)

~~~sh
study=quantum.electron_current.collision_light.response.orbital_mixing
out=build/hydrogen-orbital-mixing
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 34 36; do
    python -m "$study".dipole "$n"
    python -m "$study".calibrate "$n"
    python -m "$study".enclosure "$n"
    python -m "$study".study "$n" "$out"
    python -m "$study".quench_capture "$n" "$out" --workers 5
    for energy in 55 100 200; do
        python -m "$study".quench_projector "$n" "$energy"
    done
done
python -m "$study".ccc "$out/e-H_XSEC_LS.zip"
python -m "$study".optimize_bound
python -S -m "$study".supply
python -S -m "$study".quench
python -S -m "$study".totals
python -S -m "$study".gain
~~~

Recreate the comparison figure with the plot module in an environment containing Matplotlib. For a full verification, save both `simulator check --preparation PREP --json` and `simulator parity --preparation PREP --json` to `check-PREP.json` and `parity-PREP.json`, with PREP set to ideal and stage-survival. Save `python3 -m unittest discover -s simulator -t .` output to `unit.log`. Then run `python3 -S -m quantum.electron_current.collision_light.response.orbital_mixing.replay build/hydrogen-orbital-mixing`. It compares all 222 preceding reports against their frozen hashes, verifies the priority entries and records both new reference choices. [Verified replay](replay.json)
