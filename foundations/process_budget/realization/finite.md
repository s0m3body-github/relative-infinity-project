# Making the readings with one position measurement

[Summary](README.md) · [Initial protocol](protocol.md) · [Transfer test](transfer-protocol.md) · [Five-phase test](five-protocol.md) · [Reproduction](runs.md)

## Target and preparation

Start with the three equal-spinor packets in [Hidden Phase, Section 4](../../../repo/publication/drafts/hidden-phase/paper.md#4-a-phase-invisible-to-every-initial-aperture). The two outer amplitudes are half the central amplitude and all three supports are disjoint. With $C$ the normalized centre and $O$ the normalized symmetric outer pair, the orbital is

$$
\psi_\theta=\sqrt{2/3}\,C+e^{i\theta}\sqrt{1/3}\,O.
$$

Put all $N$ bosons in that orbital. The apparatus has no other phase input. It can apply any preparation-independent quantum channel and report one normalized position, with no rejection. Score expected window membership to absolute error 0.01 in **each** cell. On the right measure at 24, 36, 48, 60 with half width 12 and half weight on edges. For two sides also measure at the four negatives. Use $r=1,2$ for the number of sides. This is one common distribution at time 600. A fresh ensemble can estimate it. A single position draw need not identify the phase.

### Independent field computation

[Propagation](field.py) uses a symmetric sequence of half a nonlinear phase step, half a linear mixing step, exact streaming, then the two half steps in reverse. Each substep preserves total charge on the full grid. The fourth-order composition uses signed step lengths $(1,1,1,1,-2,1,1,1,1)h$. Symmetry removes even powers in the formal logarithm and the cubes sum to zero. The net advance is $6h$, while the support allowance is $10h$. This negative numerical step has no physical interpretation. We kept both signs of position and both Simpson and trapezoid integration.

The [finest table](propagation.json) uses 90 points per unit, Simpson weights and phase indices in units of $\pi/32$. The rows below are rounded. The proofs use the stored decimal targets. Reflection specifies identical targets on the left.

| Phase in units of $\pi/16$ | 24 | 36 | 48 | 60 |
|---:|---:|---:|---:|---:|
| 13 | .01050721 | .32374219 | .39165562 | .07926568 |
| 13.5 | .00323901 | .19306100 | .40078386 | .21357124 |
| 14 | .00141686 | .08790221 | .40187203 | .32158479 |
| 14.5 | .00071749 | .04125019 | .39830637 | .37041245 |
| 15 | .00036432 | .02322325 | .39164595 | .38996821 |

With 15, 30, 60 and 90 points per unit, relative field errors for a known travelling wave at 40 were $6.28\times10^{-5}$, $4.00\times10^{-6}$, $2.51\times10^{-7}$ and $4.97\times10^{-8}$. Over the field runs, the largest recorded charge drift was below $2.34\times10^{-11}$ and left/right mismatch below $1.67\times10^{-16}$. The largest final change from 60 to 90 points per unit was below $3.26\times10^{-7}$. These comparisons cannot certify the continuum error at time 600.

### Information for a decoder

A decoder supplied one label can output coordinatewise midpoints for a set of phases exactly when every column has range at most 0.02 in that set. The original three rows are pairwise incompatible. Among five rows only 14.5 and 15 can share. Their largest difference is about 0.01956 in the last column. [The interval check](five.py) verifies this partition even across the two fine grids. Each task therefore costs two fixed-length bits. This is the cost for an informed encoder to describe the desired means. It assumes no physical position has to be produced.

## Three rows, unrestricted measurement

The following two arguments are from the supplied technical contribution. We independently checked them in [ball arithmetic](certificate.py). For the three phases the input Gram matrix is

$$
G_{ij}=\left[(2+e^{i(\theta_j-\theta_i)})/3\right]^N .
$$

Any grouping of position outcomes has positive semidefinite Gram blocks $A_l$ summing to $G$. Their diagonals are the probabilities. Conversely take vectors with these block Grams and send each input vector to the direct sum of its corresponding vectors. Equality of Grams makes this an isometry on the input span. Measure the block. The map can be extended on the orthogonal complement. This is the Gram method for physical transformations, related to [Chefles, Jozsa and Winter](https://arxiv.org/abs/quant-ph/0307227).

**Lower bound.** Take rows 13 and 14. Keep the 36 and 60 windows on each side and pool the rest. The two windows share at most one edge, whose half weights sum to one. For the resulting probability vectors $p,q$, Cauchy–Schwarz on the outcome blocks implies $|G_{12}|\le\sum_l\sqrt{p_l q_l}$. Bound each term by $(w_l p_l+q_l/w_l)/2$. Use weights $5/9,15/8$ for those two windows and 1 for the rest. With target entries $y_{ij}$ and error $e$, the upper bound becomes

$$
1+\frac r2\sum_{j=36,60}\big[(w_j-1)y_{1j}+(w_j^{-1}-1)y_{2j}
+e(|w_j-1|+|w_j^{-1}-1|)\big].
$$

For the two supplied 40-point tables the overlap exceeds that bound at 15 particles on one side and at 32 on both. Smaller sources have larger overlap. At 20 points per unit the two-sided exclusion weakens to $N\ge32$. Raising the allowed error to 0.015 on the 40-point grids gives only the lower bounds 14 and 29. These weaker exclusions do not assert feasibility.

**Construction.** Read two Hermitian matrices $A,B$ from the [supplied integers](input/hp_matrices.txt) in millionths. Put $R=G-A-B$. On each requested side assign Gram blocks $R/100,A/r,24B/(25r),B/(25r)$ to positions of magnitude 18, 42, 54, 66 respectively and put $(1-r/100)R$ at zero. Positivity of $A,B,R$, completeness and each signed residual suffice. At $N=16,33$ the bounds and constructions both survive an additional 0.00006 of componentwise target uncertainty on each 40-point table. Reversing the Gram convention alone breaks the test. Conjugating both inputs and witnesses restores it.

### The original measurements fail to transfer

The original witnesses miss on both 80-point second-order tables and both 60- and 90-point fourth-order tables. Maximum errors at 90 were 0.011195 and 0.011034. Extend the original measurement by sending all weight orthogonal to the input span to the origin. At phases 13.5 and 14.5 the largest errors were 0.015816 and 0.015503 on one side, 0.019552 and 0.017655 on both. Those numbers depend on the extension.

After inspecting the grids we searched for replacement $A,B$ at unchanged particle counts. [One pair per task](transfer.json) works for the **original three rows** across all six tables. Maximum errors were below 0.009703 and 0.009543. The lower bound still applies to each of the six. The replacement certificates tolerate an additional 0.00006 per target. This is a new fit. The earlier losses remain recorded.

## Five rows, all allowed position measurements

Once the two middle rows become design inputs the minimum changes. [The search](five_study.py) uses five-dimensional Gram matrices and allows every membership pattern. The old three-row extension plays no role in this exclusion.

On one side the possible nonzero vectors are $1000,1100,0110,0011,0001$, realized at positions 18, 30, 42, 54, 66. Edge values are convex averages of adjacent vectors, including zero. For equal requirements on the two sides average any feasible measurement with its reflection. It suffices to split each pooled outcome equally between the two signs. This reduction neither adds nor removes feasibility. Write $F_{lj}$ for the five patterns. For positive blocks $A_l$ with $G-\sum_l A_l$ positive semidefinite, the readings are $P_{ij}=\sum_l F_{lj}(A_l)_{ii}/r$.

A witness for impossibility consists of real weights $d_{ij}$ and a Hermitian matrix $H$ such that

$$
H\succeq 0,\qquad H\succeq D_l=\operatorname{diag}_i\!\left[\sum_j d_{ij} F_{lj}/r\right]\quad\text{for every }l.
$$

Then $\sum_{ij}d_{ij}P_{ij}=\sum_l\operatorname{tr}(D_l A_l)\le\operatorname{tr}(HG)$. For one or several tables $Y^m$ the minimum possible worst error is at least

$$
\frac{\sum_{ij}\max_m(d_{ij}Y^m_{ij})-\operatorname{tr}(HG)}{\sum_{ij}|d_{ij}|}.
$$

Each coordinate must meet every requested tolerance, which allows the maximum inside the sum. A product source of larger size can always simulate a smaller one by taking a partial trace. Thus a strict exclusion at $N-1$ and one feasible measurement at $N$ prove minimality.

| Target grids | Sides | Excluded particles | Lower bound on their error, rounded down | Feasible particles | Achieved error, rounded up |
|---|---:|---:|---:|---:|---:|
| 60 | 1 | 16 | .01127482 | 17 | .00989228 |
| 90 | 1 | 16 | .01127479 | 17 | .00989225 |
| Both | 1 | 16 | .01127493 | 17 | .00989239 |
| 60 | 2 | 33 | .01040876 | 34 | .00960680 |
| 90 | 2 | 33 | .01040872 | 34 | .00960677 |
| Both | 2 | 33 | .01040887 | 34 | .00960691 |

The [integer witnesses](five.json) store the five positive blocks at $N$ and the functional and price matrix at $N-1$ in units of $10^{-17}$. For a matrix, take five diagonal entries then real and imaginary upper-triangle pairs in lexicographic order. [Hermitian elimination](five.py) and [leading determinants](five_replay.py) give the [same decisions](five-proof.json) without the search software. The two checks share input loading, the Gram formula and Arb arithmetic. The search used the refined targets after the original failure. Success gives no forecast for an untested phase.

## Restricting the readout

In a passive one-body readout the product state's normalized signal is a single-copy expectation regardless of $N$. The change between 13 and 14 at window 36 exceeds the single-copy trace distance plus 0.02. Measuring only the occupation of the original outer mode also fails at any $N$ since its distribution is phase independent.

For the [fixed quadrature test](count-protocol.md), rotate modes through a specified analyzer and measure just the positive port count. Its distribution $P_{ik}$ is binomial with parameters $N$ and $(1+(2\sqrt2/3)\sin(\theta_i-\alpha))/2$. A calibrated stochastic kernel sends each count to one of the five positions or to zero. Signed positions are equiprobable when $r=2$. For any weights $d$, the maximum score over all kernels is exactly

$$
\sum_{k=0}^N \max\!\left(0,\max_l \sum_{ij}d_{ij}P_{ik}F_{lj}/r\right).
$$

Each count can choose its own maximizing position. If the target score exceeds this by more than $0.01\|d\|_1$, the count is insufficient. A hypergeometric subsample of the total count simulates a smaller sample, extending the exclusion downwards. [The checker](counting.py) verifies these lower witnesses and integer kernels in trillionths. At each of the two supplied 40-point tables and the new 90-point table, with separate fits for three phases, $\alpha=0$ requires 33 or 48 particles and $\alpha=-\pi/8$ requires 33 or 47. The eight original count kernels all missed on the 90-point grid and on the two intermediate phases. We have no optimum over all analyzer directions.

All minima concern expected probabilities on stated numerical tables. They omit the samples required to estimate those probabilities, fabrication error, time, energy and reset. The calculations do not identify a microscopic quantum evolution of the classical wave.
