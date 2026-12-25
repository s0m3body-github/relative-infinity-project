# Can an oscillator read the sign without a second preparation?

**Relative Infinity™ · Active Observability · 25 December 2026 UTC**

We have seen the [component swap and phase-control results](bridge-forecast.md). A swap cannot distinguish conjugate preparations in the original detector. A coherent preparation can. Here we place a phase-sensitive interaction inside the apparatus instead. OpenAI Codex contributed to this proposal. Its tests are unrun at registration.

## One change to the apparatus

Keep the [closed dynamics](local-forecast.md), initial actuator, wave, field, canonical conventions, point oscillator, errors and sampling. Use a single preparation per reading. Everywhere replace the interaction $gf^2 R$ by

$$
gf^2 R_Y,\qquad R_Y=i(u^\dagger Yv-v^\dagger Yu),\qquad
Y=\begin{pmatrix}0&-i\\ i&0\end{pmatrix}.
$$

Thus the two propagation equations have drive terms $gf^2Yv,-gf^2Yu$ and the reaction in $\pi_t$ is $-2gfR_Y$. The same matrix enters the material force $-R_Y\partial_x(gf^2)$. It is Hermitian and has operator norm one. The two drive eigenvalues remain $\pm gf^2$. The new interaction fixes a relative phase reference. Only the common component phase rotation is guaranteed to remain a symmetry. A choice of basis without an independently fixed preparation and interaction reference has no such meaning.

For the resting data $c^\dagger Yc=2h$. Thus the field already sees $2hR_*$ at first order in actuator amplitude, where $R_*$ is the one-component resting bilinear. Weak return contrast can be linear even though the matter drive is quadratic. This is a new physical assumption about the transducer. It does not change the impossibility result for the previous coupling.

## Predictions and controls

1. Use $\theta=j\pi/8$, $0\le j<16$, $p=(1-\cos\theta)/2$, $h=\sin\theta/2$, $\lambda=1/3$. With actuator peak 3 predict that all seven conjugate pairs separate in the largest absolute difference of $q$ or $s$ at $x=1$ over the samples from 2 through 6, with error $10^{-6}$ per coordinate. Report all other pairs as exploratory. The earlier coherent clock is not available to the decoder.
2. Repeat the two $p=1/2$ signs at peaks 0.25 and 0.5. Predict a ratio of late peak contrasts (larger drive over smaller) between 1.8 and 2.2. Repeat the negative sign at peak 3 with negative $g$. Predict the positive-sign, positive-$g$ oscillator record and centroid to $10^{-8}$. A diagonal sign change in the second component reverses $Y$. The coherent clock need not agree.
3. At $\lambda=0$ and peak 3, test $j=2,6,10,14$. For the pairs with the same $h$ but different $p$, predict identical oscillator and centroid traces to $10^{-8}$. At zero projected coupling, constant unitaries commuting with $Y$ relate vectors with the same expectation of $Y$. Predict continued detector separation for opposite signs with common $p$ on this control.
4. Use the same three resolutions and allowance convention as the [oscillator comparison](bridge-forecast.md). Require absolute symmetry differences below the stated tolerance on both 64 grids and Fourier 128, and use interval division for the amplitude test. Apply the previous conservation, point work, matter force, phase gradient and silence gates on fine solutions. Report a dark or aliased clock separately. It precludes a clock claim. Keep the two implementations and any discrepancies.

A failed separation rejects the proposed finite-time discrimination at those inputs. Energy or momentum failure blocks the physical accounting. Success in the model alone cannot identify a laboratory interaction or exclude conventional dynamics.
