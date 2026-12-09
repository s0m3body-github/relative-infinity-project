# Thirteen angles in Michigan

*Hydrogen scattering · 9 December 2026*

Williams measured how hydrogen excitation divides between two states, 2s and 2p. At 54.4 eV we chose a 7:1 mixture of collision paths that brought the ratio at 120° into Williams’s band. We kept that rule and its calibration fixed for a second beam. In 2001, Grafe, Sweeney and Shyn reported the two states together in Michigan’s 30 eV experiment, at thirteen angles from 12° to 156°. [Williams’s experiment](https://doi.org/10.1088/0022-3700/14/7/014) · [8 December scoring commitment](https://github.com/s0m3body-github/relative-infinity-project/blob/36c2c6bdb8db82746bcdbd981b5399e9ae87c615/repo/publication/2026-12-08-hydrogen-mixture.md#the-independent-michigan-test) · [Michigan experiment](https://doi.org/10.1103/PhysRevA.63.052715)

At **36°**, Michigan’s plotted cross section is **0.15356 a₀²/sr**. The upper end of the bar reads 0.17933, or at most **0.18450** allowing for the thickness of the drawing. The frozen rule gives **0.20411** with 34 orbitals and **0.20078** with 36. The two standard curves, PECS and CCC, read 0.17937 and 0.18006. Both overlap the upper end of the bar within the precision of the figure. [Bartlett, Fig. 6.12, p. 107](https://researchportal.murdoch.edu.au/esploro/outputs/doctoral/Complete-numerical-solution-of-electron-hydrogen-collisions/991005541537607891) · [Measured bars and reference curves](../../quantum/electron_current/collision_light/response/distorted_return/data/grafe30.csv)

| Calculation | Inside the plotted bar, out of 13 | Inside for every allowed reading of the figure | Outside for every allowed reading |
| --- | ---: | ---: | ---: |
| 7:1 mixture and preceding rule, 34 orbitals (each) | 12 | 11 | 1 |
| 7:1 mixture and preceding rule, 36 orbitals (each) | 10 | 10 | 2 |
| Propagating exterior complex scaling (PECS) | 12 | 8 | 0 |
| Convergent close coupling (CCC) | 12 | 10 | 0 |

The mixture and its predecessor cover exactly the same angles on each representation of the atom. Both calculations use the same thirteen measurements. With 36 orbitals the excess at 156° also survives the figure-reading allowance. The miss at 12° depends on where one reads the cap. [Predictions and signed differences at every angle](../../quantum/electron_current/collision_light/response/distorted_return/data/grafe30-scores.csv)

There is a limit to what changing the weights could do at 36°. Of the inactive path and the two active paths, even the smallest predicted sum is 0.20409 with 34 orbitals and 0.20051 with 36. Every probability-weighted average of those three paths therefore stays above Michigan’s upper edge at the fixed calibration. An independent measurement of how the excitation divides would still have to resolve the two states. [Absolute cross sections for each path](../../quantum/electron_current/collision_light/response/distorted_return/data/grafe30-paths.csv)

<details>
<summary>Reproduce the angular scores</summary>

The project’s Brain computer ran the two atomic calculations separately. The public replay starts from their archived path cross sections in a₀²/sr. Within active encounters the mixture assigns seven parts to the dipole path and one to the singlet path. The active fraction is common to both rules. From the repository root, this command rebuilds both predictions from the path totals and prints all 78 comparisons.

```sh
python3 -S -m quantum.electron_current.collision_light.response.distorted_return.michigan30
```

The signed difference is prediction minus measured centre. The column in plotted half-widths divides it by the distance to the cap on that side. The nominal score includes either endpoint. The figure-reading classification allows the caps and the drawn reference curves to vary across their digitization ranges. A joint significance level would require the experimental error model. [Scoring code](../../quantum/electron_current/collision_light/response/distorted_return/michigan30.py)

To recover the measurements and both reference curves from the drawing, save Bartlett’s thesis as `bartlett.pdf` and extract PDF page 133 (printed page 107). [Figure extraction code](../../quantum/electron_current/collision_light/response/distorted_return/grafe30.py)

```sh
mkdir -p build
pdftocairo -f 133 -l 133 -svg bartlett.pdf build/bartlett-30.svg
python3 -S -m quantum.electron_current.collision_light.response.distorted_return.grafe30 build/bartlett-30.svg
```

</details>
