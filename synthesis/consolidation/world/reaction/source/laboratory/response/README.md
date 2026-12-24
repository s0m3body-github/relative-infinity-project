# Can one change to gravity explain both tungsten experiments?

23 December 2026 · [Finite source](../README.md) · [Measurements and code](runs.md) · [GR/SR selection](../../../../../../relativity/individual/README.md) · [Independent balance test](balance/README.md)

**Spreading the gravitational response of each piece of matter over a sphere can rescue Stanford alone. The same change loses Florence.** The conflict extends to any positive mixture of those spheres out to 1.024 m in the two finite calculations at the independently chosen strength. A constant phase error at Stanford also fails, this time against a different height in the same experiment. The 8.95 cm discrepancy remains open.

The local proposal starts with a region containing a measured mass density. Neighbouring regions exchange a gravitational field. In the static weak limit, matter on each interferometer path accumulates a phase from potential work divided by ℏ. The laser sequence determines the paths and the two output populations encode their difference. We varied the static response, the path preparation and the camera reduction separately. No inferred parameter enters the simulator.

## A test with two readings

Use the [2022 Stanford measurements](https://doi.org/10.7910/DVN/O9IS7Y) and the [Florence measurements](https://arxiv.org/pdf/1412.7954#page=5). Freeze the original uncertainties, path signs, source shapes and the [Tu et al. torsion-balance value of G](https://doi.org/10.1103/PhysRevD.82.022001). At Stanford the local geometry and the published band give separate position uncertainties. The published Stanford reference is a figure-band midpoint. At Florence distinguish the nominal apparatus calculation from the published simulation transferred to the independent G.

| Reading in radians | Measured ± statistical error | Local model and signed residual | Calibrated reference and signed residual |
|---|---:|---:|---:|
| Stanford upper at 8.95 cm, archive scale ×13 | 0.244850 ± 0.038608 | 0.355177 (+0.110326) | 0.290894 (+0.046043) |
| Florence, close minus far | 0.547870 ± 0.000063 | 0.546630 (−0.001240) | 0.548000 (+0.000130) |

Give the proposed change the benefit of the **passing** Florence apparatus transfer. Add the phase change computed on its nominal geometry to the transferred phase. This assumes the unmodelled apparatus correction is stable. Neither laboratory supplied a detailed apparatus simulation with a modified radial force. The [uncorrected Florence comparison](../../../../../../../gravity/tungsten_phase/README.md) and its original miss are retained.

Let S be the Stanford prediction in archive radians. Let F be the Florence prediction less the fixed 7 µrad ellipse offset. Each must meet its own two-error interval. For the upper Stanford reading the combined error uses 0.027018 rad of position uncertainty. For transferred Florence the combined error is 0.000082392 rad. The following necessary condition uses only those two intervals. It assumes no statistical independence between them.

    S ≤ 0.339096203       F ≥ 0.547698215
    F − (11/16) S ≥ 0.31456957 rad

For a shell of radius b around each mass element, replace 1/r by 1/max(r,b) in the positive potential. A positive distribution of shell radii with unit total weight predicts a weighted average of the individual contrasts. It cannot exceed the largest shell value. The [independent check with round coefficients](two_results.json) gives

| Finite calculation | Largest sampled contrast | Common allowance between knots | Upper limit including allowance |
|---|---:|---:|---:|
| First mesh | 0.30411075 | 0.00023708 | 0.30434783 |
| Refined mesh | 0.30411166 | 0.00023717 | 0.30434883 |

The intervals miss by **at least 0.01022 rad** on both meshes. Replacing 11/16 with 2/3 still leaves 0.00992 rad. The coefficients were selected after the discrepancy was known. These are inequalities checking feasibility, without a new statistical significance claim.

The [interpolation argument](mixture.md) uses convexity in inverse radius, with 4,064 knots and exterior guard points. Below 47 mm every loss vanishes in these on-axis geometries. The largest change in the sampled responses on refinement was 1.69 µrad. This numerical comparison addresses integration accuracy. Only the interpolation step has an analytic bound for the fixed quadratures. The source distribution is a proposed modification to the force. These data do not establish an elementary size for matter.

## What changes if we allow a fit?

[Distance calculation](protocol.md) · [Stanford inversion](distance_results.json) · [Transfer method](transfer.md) · [Florence responses](transfer_results.json) · [Positive mixtures](mixture_results.json) · [Corrected endpoint check](two_results.json)

* **Stanford alone.** All 22 reference successes survive one shell radius between 80.15 and 81.50 mm on the 0.05 mm scan. Including the two shared misses leaves 80.65 through 81.50 mm on that scan. The 81 mm shell removes roughly 0.02779 rad at Florence, far beyond the original allowance. None of the four original minimum-change solutions for the reference successes transfers successfully.
* **A general radial change.** On 1 mm bands with q = 1 beyond 1.024 m, the smallest maximum fractional force change for the Stanford reference successes is 4.065%. Reoptimizing with transferred Florence increases this to 4.767%. A weakening confined to selected bands is still possible at 15.16%. Simple monotone weakening toward the source fails. The result leaves room for a force that varies more intricately with distance. No independent experiment selected any of these profiles.
* **One radius with a free common strength.** The two readings alone leave possible radii. Including the other Stanford reference successes leaves zero possible intervals on both meshes, even with arbitrary positive common strength. We tested the necessary strength interval in each radius cell.
* **Many radii with a free common strength.** Optimizing the two-reading inequality gives a lower bound of 1.03448 times the original strength. A fitted two-shell example at 1.03449 uses radii near 53.67 and 113.49 mm and preserves the 22 Stanford reference successes and transferred Florence. Including both shared misses requires at least 1.10683 times the strength on the refined mesh. Treating the entire Florence apparatus offset as additive still requires at least 1.03463 for the reference successes. Using the nominal Florence geometry directly raises the corresponding bound to 1.04547.

The nominal weak response was calibrated from a torsion experiment. A modified distance law can also change the torque used to infer G. The free-strength examples quantify the size of that question. Treating the published fractional error on G as a separate pointwise bound on every radial band would bypass it.

## The path and detector checks

The [path audit](../../../../../../../foundations/five_dimensional_model/clock_and_fall/ring/timing/README.md) distinguishes incoming momentum from the outgoing momenta after Bragg splitting. Reusing the incoming drift yields +1.949 errors at 8.95 cm. Correcting it gives +2.341, against +1.075 for the reference. Taking the literal drift length before braking gives +2.124. Holding the first-pulse height fixed gives +2.221. The latter two are sensitivities with the original error bars. Both keep the miss. The upper and deflection-subtracted phases at 4.31 cm still miss for both models. All six wide controls pass. The original common-position exclusion, all nine runs, within-run subtraction and the separate [population constraints](../selection/camera/shots/sequence/README.md) remain live.

In the [Stanford experiment](https://par.nsf.gov/servlets/purl/10340035N#page=2) the observable comes from two simultaneous horizontal fringes, a switch of the source and a reversal of fringe direction. The narrow results are already multiplied by 13. A constant bias present with and without the source cancels. An additive change tied to switching the source would have to satisfy incompatible requirements in the same upper channel.

| Upper narrow height | Necessary correction in actual fringe radians |
|---|---:|
| +8.95 cm | at most −1.237 mrad to enter the band, −8.487 mrad to centre it |
| −11.14 cm | at least −0.695 mrad to retain the pass |

The incompatible endpoints also exclude a common shift limited to the narrow fringes or proportional to recoil number. A common fractional gain change between −10.88% and −4.53% can protect the 22 reference successes. It cannot fit all 24. A gain of that size needs its own calibration.

[Readout model and source](fringe.md) · [Fits, masked pixels and phase scans](horizontal_results.json)

A separate Stanford isotope experiment provides 70 horizontal pixels per profile in a single shot. Fitting the plotted curves gives 4.81 mrad at a common origin, while fitting the measured pixels gives 7.23 mrad. Omitting each five-pixel block in turn gives −1.70 to +11.40 mrad. These changes illustrate sensitivity of an individual readout. The plotted curves reuse the observations. No inferred offset or pixel scale from this shot is assigned to the tungsten data.

For a stable winding-one readout, uniform phase cancels a periodic error in the arithmetic mean of a switched phase, even when individual phases are biased. We propagated the two calculated cloud shifts through the earlier profiles, both camera assignments, two fringe directions and four crops. With equal reversal weights, the sum of the two cameras’ error ranges at 8.95 cm was at most 0.181 mrad with matched inversion, or 1.097 mrad with simple harmonic projection, including the fixed residual patterns. These sampled ranges bound the effect of reweighting a common input phase even with an unknown fixed lag. The comparison needs 1.237 mrad. Changes to the camera response or to the phase distribution *between* source settings evade this argument. The original 2022 phase sequences, horizontal origins and reversal weights are unavailable in the nine published triples.

## Decision and next test

Keep the original law and discrepancy. The [independent balance test](balance/README.md) now eliminates the free common strength between the Tu torque and Stanford alone. The fitted two-shell example retains only about 28% of the required spring. The continuous inequality also excludes all other positive mixtures through 1.024 m on the tested apparatus meshes.

The [within-run comparison](balance/README.md#withhold-one-channel-in-each-stanford-run) points to the second +8.95 cm upper configuration. Preserve source state and fringe direction before pooling. A source-dependent origin error changes sign with the fringe direction, whereas the gravitational signal is even after phase reconstruction. The [run record](runs.md) separates the unchanged simulator replay from these diagnostic studies.
