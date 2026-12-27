# Does the same hopping law explain measured pairs?

[Preiss et al., Fig. 3](https://arxiv.org/pdf/1409.3100#page=4) · [Detection, theory and calibration](https://arxiv.org/pdf/1409.3100#page=7) · [Digitized observations, independent predictions and signed differences](walks.json) · [Separate theory-row diagnosis](printed.json)

## What was measured

Two atoms **start together** in an optical lattice. The measured map is the correlation $\Gamma_{ij}=\langle a_i^\dagger a_j^\dagger a_j a_i\rangle$. For a normalized symmetric coordinate wave it equals $2|\psi(i,j)|^2$. Its sum is two. Half its trace is the probability of finding both atoms on the same site. The density is the row sum. No measurement of the asymptotic pair channel was made.

Parity imaging can lose doubles. The authors mapped doubles into adjacent occupations for part of the data, combined weighted histograms, selected zero or two observed particles and assumed parity loss for the missing pairs. They report a check using far off-diagonal entries. We have the figure and calibration table. Trial counts, systematic covariance, exact unrounded setting histories and individual images are unavailable here. The intervals below concern colour resolution only.

Use the 23-site open chain, with $J,U$ below in cycles per second and evolution $\exp(-2\pi i t H)$ with $t$ in seconds. For both observations and the separate printed-theory comparison we calculate with the **same** initial central double. The independent $J$ column uses the paper's single-particle or band calibration. $U$ is calibrated at a different depth and extrapolated, with typical uncertainty 3%. The fitted $J$ used density data, jointly with the adjacent-start walks except at IV. For IV use 34 Hz for Fig. 3, preserving the distinct 42 Hz of Fig. 2.

| Panel | $J$ Hz | $U$ Hz | Duration ms | $J_{\rm fit}$ Hz | Double, displayed range | Independent | At fitted $J$ | At $U=0$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| I | 227 ± 12 | 161 | 2.1 | 274 | 0.1554–0.1743 | 0.15978 | 0.13886 | 0.09472 |
| II | 160 ± 9 | 216 | 3.0 | 168 | 0.33385–0.36685 | 0.29323 | 0.28400 | 0.09395 |
| III | 108 ± 4 | 255 | 5.0 | 109 | 0.51635–0.58305 | 0.50976 | 0.50542 | 0.09226 |
| IV | 59 ± 3 | 299 | 10.9 | 34 | 0.748–0.956 | 0.78678 | 0.90768 | 0.07712 |

We sampled five equally spaced $J$ values across each quoted interval and five $U$ values over ±3%. Signed ranges use smallest prediction minus largest reading through largest prediction minus smallest reading. These are sample extrema. There is no enclosure of unsampled parameters or statistical significance assigned.

| Panel | Double from grid | Grid minus display | Central density read | Independent | At fitted $J$ |
|---|---:|---:|---:|---:|---:|
| I | 0.15097–0.17554 | −0.02333 to +0.02014 | 0.14066 | 0.06662 | 0.14858 |
| II | 0.27417–0.32008 | −0.09268 to −0.01377 | 0.08828 | 0.12631 | 0.13234 |
| III | 0.48082–0.53918 | −0.10223 to +0.02283 | 0.20414 | 0.23170 | 0.22915 |
| IV | 0.76125–0.81003 | −0.19475 to +0.06203 | 1.08938 | 0.07810 | 1.08825 |

The same-site reading misses low throughout the II grid. The central density in IV exposes a much larger discrepancy obscured by summing along the diagonal. Including a static slope of either sign at 20 Hz per site changes the IV central prediction to 0.12062, still low by 0.96877. The authors discuss residual gradients in deep lattices and hopping beyond the nearest site at shallow depths. The fitted values can change the spatial distribution substantially. These inputs are inadequate for identifying a unique microscopic law from this comparison.

## Reading precision and the printed theory check

[Preparation](prepare.sh) extracts the two index streams, palettes, masks and four experimental density polylines without rendering the page. [Decoder](walk.py) uses 23 cells per axis, the embedded 100-colour scale and tick-derived maxima 0.06, 0.11, 0.23 and 1.10. Eight maps reproduce exactly the same colour indices with the sample points displaced by three pixels either way, are symmetric across their diagonals, and have opaque cell centres and exact palette matches. A display bin $j$ is compared with $[j,j+1]$ in units of one hundredth of the maximum. For the reading intervals widen by one further step in both directions, clip at zero, allow the top colour to saturate and constrain by the total two. No centre reached the top colour. For approximate map differences use bin centres except that white contributes zero. The visible sum therefore need not be two. No renormalization is applied.

The vector density plots share the same data. The sums read 1.992, 1.998, 2.003 and 1.993 after conversion by the side ticks. Their graphical rounding and post-selection uncertainty preclude treating the last digits as experimental accuracy. The diagonal extraction and the density curves answer different questions.

An independent occupation-basis diagonalization and a labelled-coordinate sparse exponential agree within $6.6\times10^{-14}$ per cell. Extending to 41 sites changes the double probability by at most $3.8\times10^{-7}$ and the displayed central 23-by-23 map by at most $4.8\times10^{-5}$ per cell in the size controls. This does not account for the theory discrepancy in panel I.

With the printed fitted parameters, the maximum distance outside the **unwidened** printed-theory bins is 31.094, 1.781, 0, 0 bins respectively. In I the total double probability is at least 0.0303 below the widened theory reading. We [diagnosed](print_check.py) this using only the lower row, withholding all cells with $|i-j|$ divisible by three, including every diagonal and the corresponding symmetry copies. The loss is the squared distance to colour intervals of the remaining cells. This retrospective diagnostic had already seen the global discrepancies.

* In I, allowing rounding of ±0.5 Hz and ±0.05 ms left a largest withheld discrepancy of 30.68 bins at the local fit. Holding $U/J$ at the independent ratio gave 11.99. Changing duration alone gave 31.12. Two starts of an unconstrained-by-calibration search within ±20% of fitted hopping and ±45% of $U$ gave approximately 273.2 and 211.8 Hz at 2.1 ms, leaving 1.12 bins. Only products with time are identified. The table gives 161 Hz for $U$. The mismatch remains unexplained.
* In II the rounding search reduced the largest withheld discrepancy to 0.70 bins. III and IV already reproduce every colour interval. One alternative start for IV still misses by more than 45 bins. A local inverse search cannot prove impossibility or uniqueness.

All original scores remain in place. The lattice experiment constrains two-particle motion. It provides no calibration of a three-particle hopping change, the incoming coherent superpositions or the repeated band tests.
