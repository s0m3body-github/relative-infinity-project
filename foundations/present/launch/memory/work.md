# Can a spring write one answer into a moving mass?

[Design](work-plan.md) · [Physical map](quench.py) · [Work readings](work.json) · [Diagnostic design](audit-plan.md) · [Refinements](audit.json)

We wanted to replace a long search after storage with one local physical interaction at release. The primary proposal **missed its target**. It wrote 110 correct answers on 128 new flights against a forecast of at least 112. A more general coupling wrote 127. Here is where the remaining error entered.

## A kinetic record

Keep the [field, memory and first switch account](law.md). At the local disconnect, let a second, precharged unit mass cross a step in the released springs' Hamiltonian. Its incoming kinetic energy is $E_0=10^{-5}$. Write $x=(\nu_1q_1,p_1,\ldots,\nu_8q_8,p_8)^T$ in model units. A compact way to specify the ideal crossing with store position $s$ and momentum $P$ is

$$
H=\frac{P^2}{2}+\frac{x^Tx}{2}-\Theta(s)\frac{x^TWx}{4096}.
$$

The ideal trigger arranges the crossing at disconnection. The oscillator variables are continuous at a sharp step, since the finite jump affects their rates. The store experiences the impulse. Energy conservation for positive transmission gives

$$
K=I-W/2048,\quad
P_+=\sqrt{2(E_0+x^TWx/4096)},\quad
\dot x=J_\nu Kx,\qquad
J_\nu=\bigoplus_j \nu_j\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
$$

All tested trials transmitted. A nonpositive radicand would invalidate this crossing rule. The Frobenius norm of $W$ is at most 1,032 after rounding, hence $K$ is positive definite. The kinetic energy remains in the free store. The apparatus can read just its change relative to $E_0$, rounded to $10^{-10}$. Positive means fresh, negative means older, zero gives no decision. The classifier has no access to the release vector, elapsed hold time or trajectory. Computing that change in the simulator implements an ideal kinetic measurement with a known incoming calibration.

The code [propagates the changed modes](quench.py) for 4,096 units by diagonalizing $iK^{1/2}J_\nu K^{1/2}$ in the energy coordinates $K^{1/2}x$. The largest absolute total energy defect on the new flights was below $5.1\times10^{-21}$. In each active family the rates changed on every new release. Setting the change to zero left every reading unresolved. The mass, calibrated step, trigger and meter are extra resources. There is no physical model here for recharging, latching a bit, catching the moving mass, a finite switching duration or reading its energy with that sensitivity.

## Where the decision rule comes from

Use only the original 136 coarse releases. Round to $10^{-5}$ and normalize each vector $v$ separately. Project $vv^T$ onto the chosen symmetric matrix family to get $F$. For the mode-energy family the projection has a scalar diagonal two by two block per mode. Form the Gram matrix $G_{ij}=\operatorname{tr}(F_iF_j)$. Use $+1$ for fresh and $-1$ for older in $y$. Then

$$
c=(G+0.01I)^{-1}y,\quad B=\sum_i c_iF_i,\quad
W=\operatorname{round}(1024B/\|B\|_F).
$$

The rounded matrices are [archived](work.json) under the training result. The primary design couples positions among themselves and momenta among themselves. It changes stiffness and inverse inertia. The full design additionally allows position–momentum terms. Those terms need a physical orientation sensitive to momentum reversal. The step is a prescribed Hamiltonian, with no derivation from the original field. Training is external.

## What reached the kinetic store?

Use $h=1/64$, 16 separations 52.1875 through 67.1875 in steps of one and $a=\pm0.045,\pm0.075$ with both histories. These starts and distances were reserved. Only the third column below represents an unresolved physical reading. The last two columns give separate controls on the same inputs.

| Coupling | Correct | Zero | Wrong | Guaranteed correct under perturbation | Correct pooling the two switch accounts |
|---|---:|---:|---:|---:|---:|
| Mode energies only | 78 | 1 | 49 | 68 | 76 |
| Positions only | 85 | 2 | 41 | 77 | 72 |
| Two blocks, primary | **110** | 1 | 17 | 89 | 74 |
| Full symmetric | **127** | 0 | 1 | 114 | 79 |

The forecast required both 112 correct and an improvement over mode energies. Only the second condition held. The full rule was a registered comparison. It cannot replace the primary result. It got 136/136 on calibration, 256/256 and 127/128 on the two earlier main sets, 62/64 outside calibration and 1/6 on quiet inputs. Replacing the complete state erased every difference. Adding the first switch credit directly to the signal can corrupt it, even with exact total energy accounting.

The stress test allows every real coordinate to vary independently by half a detector unit. In units of $10^{-7}$ represent the input by an integer vector $b$. Allow 51 units per coordinate including representation. Then the change of $b^TWb$ has absolute bound $102\|Wb\|_1+51^2\sum_{ij}|W_{ij}|$. Additionally cover $4096\times5000$ for the half-unit energy threshold. A sign beyond the bound is sufficient. The archive separates guaranteed mistakes from unresolved cases. Each nominal work sign was also checked in rational arithmetic on the represented floating inputs.

## Why did the full switch fail?

The [audit](audit_study.py) recovered every stored sign. On exactly those releases, immediate nearest-template comparison got 128/128. Three matched references at amplitude 64 also certified 128/128 for arbitrary matched delays. Rounding the oscillator components before applying the full work rule gave 126/128. The nominal error was already present before that rounding.

Let $T$ reverse every momentum. Write $W_e=(W+TWT)/2$ and $W_o=(W-TWT)/2$. The full rule has both parts. Keeping its even part alone got 71/128, the odd part alone 74/128 and reversing the odd part 66/128. The separately fitted two-block matrix has different coefficients. This experiment tests what the fitted rule uses. It supplies no impossibility result for other even rules.

For the fresh source at $L=53.1875$ and $a=+0.075$, the even contribution was **+209.817** and the odd contribution **−227.623** in energy readout units. The resulting **−17.807** wrote the older answer. The odd terms which helped overall outweighed the correct contribution here.

| Pitch | Full work in energy units of $10^{-10}$ | Two-block work | Immediate distance advantage in units of $10^{-5}$ |
|---|---:|---:|---:|
| 1/16 | +27.67 | −16.97 | +42.47 |
| 1/32 | −8.51 | −68.09 | +36.29 |
| 1/48 | −10.21 | −70.32 | +35.57 |
| 1/64 | −17.81 | −79.98 | +34.45 |
| 1/80 | −16.67 | −78.53 | +33.61 |
| 1/96 | −20.59 | −83.46 | +32.51 |
| 1/128 | −21.92 | −85.12 | +32.19 |

The coarsest grid conceals this failure. All six finer grids keep the wrong work sign alongside a positive calibrated distance advantage. The calibrated information is accessible in the memory. The loss occurs in selecting a scalar work signal. The refinement supports this diagnosis without proving a continuum limit.
