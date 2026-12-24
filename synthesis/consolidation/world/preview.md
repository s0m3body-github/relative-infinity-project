# Hajduch’s universe · One energy account

Research preview prepared on 22 December 2026. Martin Hajduch originated the physical proposal. These calculations are a proposed reduction for review.

[What the reduction assumes and removes](MODEL.md)

## Run the small replay

Extract the archive into an empty directory and run from its root with Python 3.12. Only the standard library is needed.

~~~sh
python3 -S -m unittest simulator.test_world
python3 -S -m simulator.replay_world
python3 -S -m simulator.replay_world --json
~~~

The replay computes a raised clock, a spherical critical ray, four eccentric orbital derivatives and three circular calibrations. It checks each result against saved numerical tolerances. The input file separates masses, periods, external corrections and geometry from the observed readings. The archived results in `scores.json` provide the broader comparison. The small replay does not refit spectra, integrate the lunar and Mercury trajectories, reconstruct the full calibration ranges or regenerate the entire register.

## How to read the scores

The [public register](https://github.com/s0m3body-github/relative-infinity-project/tree/7124d5133fe3c76b60bc4de8e644d33a5b786d49/repo/publication/evidence) has 261 cases across several fields. This review uses the selected relativity comparisons in both preparation modes. It records **49 direct whole-case successes and 13 reviewed replacements**. Those replacements reuse already counted implementations. The 19 component decisions reuse their experiments. The Brown calibration of J0651 remains conditional. Counting these as 82 independent confirmations would be incorrect.

Each entry in `readings` gives the original criterion, source and signed values. The `hajduch` column preserves the earlier trial. The `reduced` column is the new calculation. The `standard` column is the calibrated comparison. An interval pass can coexist with a central miss. Three adverse whole cases are shared misses, including the EPTA reduction of J1012. The aluminium speed series and the eleven later journal eclipses of J0651 also retain their adverse controls.

The timing-selected Brown example passes at the same masses as GR. Central Brown masses miss. A broad calibration that previously passed the fixed stellar delay now misses for both calculations. A matched trajectory or a common gravitational coupling can carry information from the conventional model. The replay shows compatibility under these assumptions. It does not establish a unique microscopic mechanism or an advantage over GR or SR.

The code and study materials are offered under the included project license. Measurements retain their original attribution and terms.
