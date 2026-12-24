# The combined Moon on the original rotation sample

The combined model gives **5.934 cm** equal-night RMS on the same 358 contrasts and 80 nights on which the rigid model gave 20.03 m. The existing DE421 reference gives 5.292 cm. The original tolerance is 10 cm. The new case `lunar-combined-rotation` is a retrospective replacement for this test. The original `lunar-rigid-rotation` remains a failed case.

The [combined calibration](data/combined.json) uses 3,676 observations through 24 December 2018. It adds a moving core, mantle lag and core friction, Earth's figure torque and precession to the earlier setup. It retains the jointly assumed weak-field coefficients and the [station light-time calculation](../rotation/README.md). These observations distinguish the two material approximations under those assumptions. They do not select a unique law of gravity.

The [integrator](reintegrate.py) removes observed flight times and formal errors before passing the 691 Apache Point epochs, reflector identities and weather to the station calculation. It writes nominal and refined round-trip seconds. The common station delay cancels in each difference. The [score](rotation.py) matches every epoch, uses the original Apollo 15 interpolation, formal uncertainties, equal weighting of nights and unmodified DE421 predictions. Halving the time step and forcing spacing gives 5.929 cm. The two prediction vectors differ by 0.642 mm equal-night RMS. This is a refinement check. No bound on all numerical or observational errors follows from it.

The separate [2025 diagnostic](README.md) still gives **10.10 cm** for the same combined model, just outside the original target. The test here cannot become a prospective result by removing the times in software. Preserve both outcomes and predeclare the next station sample before inspecting its residuals.

~~~sh
build/lunar-rotation/env/bin/python -Bm gravity.orbits.lunar_echo.attitude.reintegrate
cmp build/interval-audit/rotation.csv gravity/orbits/lunar_echo/attitude/data/rotation.csv
python3 -S -m unittest simulator.test_combined_rotation simulator.test_brain_transfers
python3 -S -m simulator check --case lunar-combined-rotation --json
~~~

Reintegration uses the [existing ephemeris and Earth orientation setup](README.md). The simulator uses the [sealed round-trip times](data/rotation.csv) and needs only the standard library.
