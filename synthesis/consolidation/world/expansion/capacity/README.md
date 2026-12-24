# Can separating energy patterns give each one more updates?

24 December 2026 · [Assumptions and records](protocol.md) · [Grid experiment](grid.md) · [Error bound](moments.md) · [Runs](runs.md)

**Yes, if separation relieves competition faster than the supply per volume falls.** A pattern can receive a larger share of the updates already available. That observation alone tells us nothing about the creation of new capacity. The distinction matters even with identical positions, widths and initial clock readings.

## A controlled separation

Two patterns independently ask to use the same local update opportunities. A conflict costs one of them a tick, with equal chances. A clock counts its successful requests. The [calculation](pair.py) averages over these draws. In the example the initial centre distance is half a profile half-width and the largest individual request probability is 1/4. The three-dimensional profile is a product of fourth powers of compact parabolas. In all four rows the initial fraction of requests lost by either pattern is 2.688%.

| What follows the expansion? | Supply in a comoving volume | Initial log slope of successful updates g | Requests lost after a 25% increase in scale |
|---|---|---:|---:|
| Neither centres nor widths, fixed density (000) | Grows with volume | 0 | 2.688% |
| Only the separation, fixed density (100) | Grows with volume | +0.03527 | 1.866% |
| Only the separation, fixed total (101) | Constant | −0.04759 | 3.644% |
| Separation and widths, fixed total (111) | Constant | 0 | 2.688% |

[Analytic slopes](clocks_results.json) · [Finite changes and numerical comparisons](grid_results.json)

The large scale change is a numerical exercise. For small changes g multiplies the fractional change of scale. The positive response in 100 occurs even though the number of opportunities in a fixed physical volume never increases. In 101, dilution wins at the chosen separation. Farther apart the same rule gives a gain even with a fixed total supply. For the primary profile the response changes sign at 0.73973 half-widths. At 1.5 half-widths it is already small, +0.000464. The sign change shifts from 0.562 to 1.201 across the shape and direction controls. For completely disjoint supports, further separation alone cannot remove any more conflicts.

These are conditional predictions. The model supplies the local density of opportunities, the demand, the transport and the rule for sharing. Measuring cosmological expansion does not establish that the internal centres in a bound device recede at that rate. There is also no measured conversion here between energy density and requests.

## What the two frequency ratios can distinguish

[Wiens, Nevsky and Schiller](https://doi.org/10.1103/PhysRevLett.117.271102) compared a silicon resonator with atomic time through a GPS-monitored hydrogen maser. Their 163-day drift is **+5.9 ± 3.8** in units of 10⁻²¹/s. The signed two-error range is −1.7 to +13.5. We also retain their more conservative magnitude limit of 28 under the assumptions in the [protocol](protocol.md#two-measured-frequency-ratios).

Assume both types of atomic clock track the accepted rate and a fixed silicon cavity does not respond. The optical/Cs ratio then stays constant. The following test uses the same material and readout assignments at both [external expansion rates](../protocol.md).

| Cavity relative to atomic time, 10⁻²¹/s | Microwave input | Local distance input |
|---|---:|---:|
| Fixed reference, or identical rate response in all instruments | 0 | 0 |
| Separation at fixed density (100) | −76.79 | −84.01 |
| Separation with fixed total supply (101) | +103.62 | +113.36 |
| Full stretching of the silicon length alone | −2177.48 | −2381.97 |

Both differential examples fail even the magnitude test at all six H inputs. A common response of the cavity and both atomic rates remains invisible. If only the optical atom responds, [the matched optical/Cs comparison](../README.md#what-the-local-records-say) has much greater sensitivity. The illustrative assignments lack independent material calibration. No observation here selects the supply rule or rules out an arbitrary common rate change. Creep and other unrelated drifts could mask a signal if left free.

## Fixed cells and expanding cells

Represent expansion on a fixed grid by moving demand across faces. On an expanding grid, change the volume of each cell and transport demand relative to the moving faces. In either description the supply in a cell equals its physical volume times the physical density. A deliberately incorrect control kept the number of opportunities per numerical cell fixed. Even in a stationary example it drove the lost fraction from 0.02657 to 0.00000656 just by refining the grid. With the correct volume it went from 0.02657 to 0.02688.

Across 13,320 comparisons the exact transport with cell means met the [numerical targets](grid.md). At 128 cells per initial half-width the maximum collision error was 1.935 × 10⁻⁵. A simple neighbour update gave a much larger maximum error of 0.001301. Even the exact transport followed by cell averaging gave the wrong optical/Cs decision in 78 of 888 settings at the initial scale. Of these, 32 were deliberately close to a change of sign. These are repeated numerical settings of the same observations.

### Which extra information matters?

The [second study](moments_results.json) replayed all 78 changes. It recovered the original loss and slope to 1.17 × 10⁻¹⁵ or better. It then used the distribution inside each cell and the corresponding rate field. At the finest resolution, each row below asks for the **same 888 decisions** per instrument. A decision is unresolved when the numerical error range crosses an observational cutoff.

| Stored spatial information at 128 cells per half-width | Wrong optical decisions using the point estimate | Unresolved comparisons after bounding error in both ratios |
|---|---:|---:|
| Whole cell mean | 78 | 220 |
| Mean and first moment | 0 | 35 |
| Moments through degree two | 0 | 6 |
| Moments through degree four | 0 | 0 |
| Known support edges and moments through degree one on the overlap | 0 | 0 |

For a coexpanding control the exact slope is zero. A fixed grid gave −2.4895 × 10⁻⁶ with means alone and −4.30 × 10⁻¹¹ with the first moment included. With support edges available, degree one also resolved all 888 decisions at 64 cells per half-width. Degree four on the common segment resolved all decisions even at eight. These results use the specified transported profiles and derivatives. The [calculation of the error](moments.md) is in real arithmetic, with a separate 10⁻¹¹ allowance checked numerically. No definite decision under that rule disagreed with the analytic calculation.

### Transport starting with the initial state

The [forward study](carry.md) carries the cell integrals and optionally a limited first moment through local neighbour exchanges. It starts with the initial shape and a prescribed velocity. It includes a reverse trip, two time steps, fixed and comoving grids, two origins, five resolutions and the same two supply laws. This separately measures any drift generated by time evolution.

[Results of forward evolution](carry_results.json) for 128 cells per initial half-width follow. Entries are absolute errors in the fraction of requests lost. The return column compares the computed final and starting readings. The quiet column measures drift when the exact change has magnitude at most 10⁻¹².

| Transported data | Time step | Largest endpoint error | Largest return discrepancy | Largest spurious change on a quiet control |
|---|---|---:|---:|---:|
| Mean | Original | 0.001274 | 0.001278 | 0.000646 |
| Mean | Halved | 0.001301 | 0.001304 | 0.000660 |
| Mean and limited first moment | Original | 8.12 × 10⁻⁷ | 6.22 × 10⁻⁷ | 4.16 × 10⁻⁷ |
| Mean and limited first moment | Halved | 8.89 × 10⁻⁷ | 6.79 × 10⁻⁷ | 4.55 × 10⁻⁷ |

With the first moment, all 1,120 changing readings per setting had the right sign at every resolution and step size. At eight cells per half-width the mean alone gave six wrong signs per step size. One example on fixed cells near the k = 8 reversal predicted an increase of 0.000129 in the fraction lost where the exact change was −0.001967. The first moment improves transport even though halving the time step alone slightly increases the maximum error.

At the finest resolution with the first moment, 160 of the 656 quiet controls at each time step still moved by more than 10⁻¹². The greatest such change on the original step occurred for coincident k = 1 profiles contracting on fixed cells. Across the entire study, the largest marginal mass error was 1.01 × 10⁻¹⁴. The edge rule retained up to 1.31 × 10⁻⁷ of summed marginal mass in a coarse mean-only run. These are numerical effects. The accurate instantaneous clock test above still requires knowledge of the transported profiles or independent bounds on their evolution.

## Research status

All [980 simulator tests](regression.json) passed. The two measurement and parity reports match the earlier reports. The [existing assessment](../../status.md) stands. Full predictive GR/SR parity remains open. To distinguish these capacity laws experimentally we need an independent way to estimate the local request density and how an instrument's frequency responds to it. An agreement obtained by choosing the response bits or the separation from the drift measurements cannot supply that calibration.
