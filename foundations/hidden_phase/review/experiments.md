# What the detectors actually recorded

[Review index](README.md) · [Check the label and track records](check.py) · [Replay the spectral and temporal calculations](replay.py)

These are numerical field experiments. The compact-packet theorem in the [paper](../paper.md) uses scattering and estimates rather than extrapolating these tables. All percentages use the total initial charge 2.4. A percentage point is abbreviated pp. The spatial qualification threshold of 0.25 below is an **absolute charge**.

## Can the same wave look different to two observers?

The same-phase and opposite-phase preparations at separation 12 were compared at time 65.625. Each entry is the signed percentage difference, same minus opposite. A common prediction has minimax error half the absolute difference.

| Spacing in space and time | Central window [−12, 12] | Displaced window [4, 28] |
|---|---:|---:|
| 1/16 | −0.159271 pp | −28.879784 pp |
| 1/32 | −0.038472 pp | −28.904886 pp |
| 1/64 | −0.008173 pp | −28.911157 pp |
| 1/128 | −0.000592 pp | −28.912725 pp |

The central reading admits a common answer at 1 pp on every grid. The other window requires separate answers. At 1/64 a second splitting of the mixing and phase steps, reported during review, gave an absolute central gap of 0.006821 pp. Both discretizations support the distinction. Neither establishes the exact continuum crossing time.

The [window record](data/windows.json) gives the two phases in order 0, π, then times 63 through 68 in steps of 1/8, then readings and net inward currents, each ordered central and displaced. For a window $[L,R]$ the charge derivative is $J(L)-J(R)$ with $J=|u|^2-|v|^2$. Integrating that identity **with future currents supplied** checks consistency. Forecasting is harder. On the finest grid, using the current at 65 gave a crossing at 65.60248. Including a linear trend from 64 gave 65.47718. Direct interpolation on the full simulation grid gave 65.62538. The extra trend worsened the forecast.

The linear part of the same file includes the perpendicular pair at time 200. A simultaneous window centred at 116.25 separates it by about 2.290 pp, while the central window at 407.17 separates it by about 2.622 pp. These are sampled choices. No global optimum is asserted. The [four-time proof](linear/README.md) is a separate calculation.

## The nine-packet experiment

The central packet has charge 1.6. Eight packets have charge 0.1 each. Both field components start equal. Use the same bump as in Section 4 with outer amplitudes one quarter of the central amplitude. Read the mask least significant bit first at positions $12,-12,24,-24,36,-36,48,-48$. A set bit changes the sign. At level $d$, take the first $2^d$ masks.

Window centres are 0, −24 and +24, all with radius 12. Times are 0, 2, 4, 8, 16, 32, 64 and 100. The table gives necessary to sufficient labels at 1 pp for all 256 masks on the finest grid.

| Requested observations | Linear labels | Thirring labels | Linear bits | Thirring bits |
|---|---:|---:|---:|---:|
| Central at 100 only | 12 | 6 | 4 | 3 |
| Central history | 23–25 | 22–23 | 5 | 5 |
| Three windows through 32 | 15 | 10 | 4 | 4 |
| Three windows through 100 | 77–82 | 93–100 | 7 | 7 |

Reflection interchanges the propagation channels and reverses the order of the sites. Swapping the two bits in each adjacent pair gives 16 fixed masks and 120 unordered reflected pairs, hence 136 orbits. The central detector cannot distinguish the two members of any such pair. The three labelled windows separate **97 of 120** pairs under the linear law and **108 of 120** under the Thirring law. Both counts survive the stated mesh sensitivity test. Masks 1 and 2 are an example under both laws.

The [data](data/nine.json) store the fine readings in millionths of a pp, indexed by mask, time and centre. At each of eight levels the four views have a packing and a partition. Pairwise separation greater than $2(\epsilon+\delta)$ forces different labels. Every coordinate range within a part must be at most $2(\epsilon-\delta)$. The coordinate midpoints decode that part. The primary check reserves one integer unit for rounding. The sensitivity check adds the maximum observed change from 1/32 to 1/64 for that view. It is an empirical allowance. The file also preserves 1/16 results and 0.5 and 2 pp comparisons as bit ranges.

These are witnesses. Where the counts differ the exact minimum could lie between them. The rounded bit costs in the table agree at both bounds. With 256 possible inputs the cost can never exceed eight bits.

## What did the frozen spatial detector miss?

At separations 11 and 15 and phases $j\pi/16$, two bounded spectral searches were recorded before evolving the twelve nonlinear fields and their matched linear controls. The original measurements below stay fixed. These separation values differ from the separation-12 theorem.

| Separation / j | Predicted | Observed at 16, 32, 64 cells per unit | Joint verdict |
|---|---:|---|---|
| 11/3 | 3 | 1, 1, 1 | Miss |
| 11/11 | 2 | 2, 2, 2 | Recovered |
| 11/19 | 2 | 2, 2, 2 | Recovered |
| 11/27 | 1 | 1, 1, 1 | Recovered |
| 11/0 | 1 | 1, 1, 1 | Recovered |
| 11/16 | 2 | 2, 2, 2 | Recovered |
| 15/3 | 3 | 3, 3, 3 | Recovered |
| 15/11 | 2 | 1, 1, 1 | Miss |
| 15/19 | 1 provisional | 0, 0, 1 | Ineligible, unresolved and inconsistent grids |
| 15/27 | 3 | 1, 1, 1 | Miss |
| 15/0 | 3 | 3, 3, 3 | Recovered |
| 15/16 | 1 provisional | 0, 0, 1 | Ineligible, unresolved |

**Seven of ten eligible cases recovered.** All 36 linear controls were empty. The [initial roots](data/forecast.json) include both grids and unresolved cells. The [track record](data/spatial.json) includes the rejected candidates, accepted tracks and signed residuals. The [score replay](spatial.py) starts at these recorded roots and tracks. It does not rerun field evolution.

* From the initial roots count $Q=4a\ge0.25$ and $|v|\le0.37$. In the field, select maxima of height at least 0.002 at 1600. Suppress weaker neighbours within 64. Track back every 10 units to 1200, allowing jumps of at most 6. Use the centroid, charge and RMS width in radius 32. Radius 24 is a sensitivity check.
* Require position residual at most 2.5, width at most 16, charge range at most 0.05, mean charge at least 0.25 and absolute speed at most 0.37. The phase along the fitted line supplies the rate. Sort both lists by signed velocity then charge.
* Require the predicted count on both finer grids. Compare signed speed, charge and rate against the prediction within 0.005, 0.05 and 0.002, and across the finer grids within 0.002, 0.02 and 0.001. After a count miss the ordering can pair different structures. Keep the signed residuals but interpret them with that limitation.

At **11/3** the outer tracks break before qualification. The isolated wave would also have given only 0.24512 in radius 32. At **15/27** the outer tracks really fail the charge cut. The finest measured mean is 0.23384 against the isolated 0.25158. In radius 24 it is 0.20607 against 0.23859. The aperture alone does not account for the difference. At **11/0** the predicted count recovered despite the concern about the speed cut.

## Does a second frequency resolve 15/11?

The spectrum predicts two nearly stationary components. One spatial track qualifies. A subsequent diagnostic fits the two proposed angular frequencies 0.95384997 and 0.99245866, whose difference gives a beat period near 162.74. We fit complex amplitudes to integer samples from 800 through 1199 and hold out 1200 through 1600. Relative error is the Euclidean norm of the residual divided by that of the data on the indicated time block.

| Finest spatial grid, held-out samples | First rate alone | Both rates |
|---|---:|---:|
| 15/11, centre | 0.401887 | 0.403105 |
| 15/11, nine sites | 0.402924 | 0.346039 |
| Matched linear field, centre | 0.999857 | 1.611816 |
| 15/0, centre, extra decoy rate | 0.044636 | 0.044673 |

The second rate helps across nine sites and slightly worsens the central prediction. Substantial residuals remain. This is a separate complex-field diagnostic with more information than the original intensity tracker. It neither certifies two isolated waves nor changes the spatial miss.

The [compressed samples](data/signals.json.gz) give each field at positions −4 through 4 in unit steps, first all nine values of $u$, then all nine of $v$. Each of nine cases contains 801 rows with real and imaginary parts separated. The [fit results](data/temporal.json) retain the two single rates and both together, both observation choices, all three spacings, and the controls. The [replay](replay.py) refits all 54 combinations.
