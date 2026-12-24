# Which quantum behavior does a finite exchange explain?

## A reflecting surface in a weak potential

Start with the [local exchange](../derivation.md) acting on two directional amplitudes per site. The operator rotates by $\exp(-i\theta_j X)$, streams one site, and sends either outward stream at the two ends back with amplitude −1. These are unitary operations on complex states. They assume coherent superposition. All distances below are dimensionless. Put $s$ sites in one length unit and write

$$y_j=(j+1/2)/s,\quad e=\frac1{2\tan(a)s^2},\quad N_j=1+e y_j/a,\quad \theta_j=a N_j^r.$$

The kinetic curvature fixes $\tan a$ for one exchange. A local lapse $N$ represents the weak external field relative to the reference at the lower mirror. The three responses $r=0,1,2$ describe zero, one or two endpoints affected by the contact supply. The ramp is a prescribed test profile. The field source and the value of $\hbar$ remain inputs.

[The finite solver](mirror.py) uses the eigenphase $\omega$ of the actual stream and exchange. Write the right-going amplitude at site $j$ and left-going amplitude at $j-1$ as $(u_j+i v_j,-u_j+i v_j)$. Reflection sets $v_0=v_M=0$ for $M$ sites. Eliminating the real $u_j$ gives a tridiagonal matrix assembled from edge contributions

$$
\frac1{\sin\omega+\sin\theta_j}
\begin{pmatrix}\cos\omega&-\cos\theta_j\\-\cos\theta_j&\cos\omega\end{pmatrix}.
$$

Within the chosen range the two eigenvalues of each contribution are $-\tan((\omega-\theta_j)/2)$ and $\cot((\omega+\theta_j)/2)$. Both decrease with $\omega$. Find consecutive zero crossings, reconstruct the full state and apply the original unitary to check it. [Tests](test_mirror.py) include an independent dense diagonalization and the exact flat box.

At fixed $a>0$ and increasing $s$, $\theta_j=a+rey_j+O(e^2)$ for bounded $y$. The off-diagonal magnitude approaches $1/(2\tan a)$ and the diagonal excess per edge is $-\tan((\omega-\theta_j)/2)$. Dividing the assembled equation by $e$ gives the leading operator $-\partial_y^2+ry$ with eigenvalue $(\omega-a)/e$. For $r>0$ the half-line gaps scale as $r^{2/3}$ times Airy zero differences. For $r=0$ only the finite box confines the particle. The Airy values enter the comparison after solving the finite equations.

The 360 cases cover five angles from 0.02 to 0.4 radians, eight resolutions from 80 to 1,024, boxes of lengths 14, 20 and 28, and all three responses. With $r=1$, the largest absolute relative error in the five gaps from level 1 in the box of length 28 is

| Rest angle | 80 sites per unit | 512 | 1,024 |
| --- | ---: | ---: | ---: |
| 0.40 | 0.001303 | 0.00003189 | 0.000007974 |
| 0.02 | 0.2461 | 0.01225 | 0.003135 |

At 0.4 and 1,024 the 1→6 relative error is negative. Changing the box from 20 to 28 changes the relative gap errors by at most $1.43\,10^{-10}$. The absolute magnitude of the 1→3 position matrix element differs from $2/(z_3-z_1)^2$ by $-7.42\,10^{-7}$ in scaled length units. Doubling the response also converges, to its **own** scaled target, with largest relative gap error $5.88\,10^{-6}$. Across all trials the largest unitary residual is $2.03\,10^{-13}$ or less and the largest entrywise deviation of the six-state Gram matrix from identity is below $2.56\,10^{-9}$. These are numerical checks. The resolution study shows why solver residuals alone cannot certify proximity to the ideal half-line. [Measured frequencies and the outstanding 2021 miss](measurements.md)

## Which information may a finite environment keep?

Use [Karski et al.](https://arxiv.org/abs/0907.1565) and the [existing digitization and pulse convention](../../../../foundations/local_dynamics/motion_phase/README.md). The six balanced operations shift opposite spin states by half a site, reversing the ramp at each step. After each rotation a two-level environment record couples to spin or to the actual displacement. For each contiguous block, tracing one initially balanced record gives a mixture over a sign $\epsilon=\pm1$ fixed throughout that block. It multiplies the two spin amplitudes by opposite phases $\exp(\pm i\epsilon\theta/2)$. For direction records also reverse the sign on alternate steps. Retaining the joint record lets the inverse undo its rotation. A fresh record on the inverse has a new independent sign for each block.

[The experiment](register.py) enumerates all 32 partitions of six steps for each of the two rules. Bit zero sets a break after step 1. Scan 361 angles from 0 to 90° in quarter-degree increments. Choose by unweighted probability RMS on the seven symmetric position bins of Fig. 1D only. Keep all ties within $10^{-13}$. Forecast the seven other-preparation bins (1E), 42 spin-resolved values (3A) and thirteen reversal bins (4B). These are retrospective transfers on published data already known to the project. Errors are descriptive. The zero at site −3 in panel 3d has no resolved error bar and stays in the score. The panels share experimental controls and lack raw covariance.

| Record | Symmetric training | Other preparation | Spin | Reversal with fresh records | Predicted central return |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fully coherent | 0.05971 | 0.06946 | 0.06136 | 0.17165 | 1.000 |
| Direction, breaks after 2 and 4 | 0.05471 | 0.05374 | 0.05299 | 0.08662 | 0.713 |
| Direction, mask 27 | 0.05471 | 0.05202 | 0.05241 | 0.08051 | 0.694 |
| Spin, break after 3 | 0.05478 | 0.05662 | 0.05481 | 0.09780 | 0.750 |
| Independent records at every step, fitted | 0.05541 | 0.05411 | 0.05456 | 0.08950 | 0.726 |

The three-block direction variant uses 27.75°. Masks 10, 11, 26 and 27 tie at the minimum across record counts. They cannot be separated by the training panel. The experimental central return is $0.4213\pm0.0276$. Even the 0.694 prediction misses badly. Reversing all records jointly predicts unit return in every case. The real apparatus need not reverse its environment. A fresh record at every step at 90° instead gives the exact binomial probabilities. Its symmetric error is 0.12183 and its error on the deliberately dephased long-wait preparation is 0.01747, as expected for that different control.

**One displacement record cannot be calibrated from these forward readings.** Its phase depends only on the final displacement. All paths to the same site acquire the same factor, including paths ending in different spin states. Every one of the 361 angles ties in training, and even site-resolved spin tomography at the end cannot distinguish them. With fresh records the limiting grid choices of 0° and 90° give central returns of 1 and 0.5703 respectively. Using a reversal to select the angle would spend that observation as calibration.

Finite memory can change interference and reversal differently. No tested record supplies a complete readout model. The observed data do not establish that the atom has any of these particular records, and the quantum probability rule is assumed throughout.

[Runs and evidence](runs.md) · [Research conclusions](README.md)
