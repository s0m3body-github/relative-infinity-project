# Can a physical oscillator carry the information?

**25 December 2026 UTC · Internal numerical evidence**
[Mathematical manuscript](receiver-paper.md) · [Registered tests and receipts](runs.md) · [Research cards](cards.md)

## Reading the sign with one copy

The original detector is blind to $h\mapsto-h$ by an exact component phase symmetry. Turning the preparation coherently on a second copy works on the [tested grid](receiver-paper.md#4-numerical-decision-for-the-physical-oscillator). We next changed just the internal matrix in the material–field interaction, keeping its strength and updating the reaction, impulse and energy checks consistently. This changes which material property the instrument senses.

For the Hermitian matrix $Y$ in the [prospective specification](selective-forecast.md), $c^\dagger Yc=2h$. The linearized field coefficient now includes $2g(2h)R_*$ where $R_*$ is the one-component resting bilinear. It can already distinguish opposite signs at first order in the actuator amplitude. In the original apparatus $c^\dagger Ic=1$. The first-order contrast cancels. No information has been obtained for free. The new hardware has to define a relative phase reference aligned to the prepared components.

| Instrument or control | Predicted record | Observed in the model |
|---|---|---|
| Original oscillator, including a swapped copy | Conjugates indistinguishable | In the 96-input test every conjugate pair survives the swap |
| One oscillator with $Y$ coupling | Split seven nontrivial sign pairs | All seven first split at sample 2.375 on the registered late window. The weakest peak is 0.00572310 in velocity at 5.5, with lower estimate 0.00572308 against a threshold of 0.000002. |
| Reverse both the sign and $g$ at $p=1/2$ | Same oscillator and centroid | Largest sampled discrepancy $8.89\,10^{-16}$ or less |
| Remove the projected current term | Same $h$ can hide different $p$ | The two selected equal-$h$ controls agree within $8\,10^{-16}$. Both opposite-sign controls separate. |
| Double weak amplitude from 0.25 to 0.5 | Detector ratio between 1.8 and 2.2 | Estimated interval 1.99698 to 1.99700 |

**One failure of complete identification.** The one-copy contrast between $p=0$ and $p=1$ peaks at $1.46132\,10^{-6}$ with estimated upper limit $1.47997\,10^{-6}$. Those two error boxes intersect. The model separated every other pair on this 16-angle grid. The positive prediction concerned the seven sign pairs only. The new instrument demonstrably loses a distinction available to the original instrument at the same accuracy.

At $\lambda=0$ unitary rotations commuting with $Y$ preserve the equations. Matching $c^\dagger Yc$ and total norm fixes the two spectral weights. Their remaining phases can be changed by just such a unitary. This proves the equal-$h$ ambiguity under that control. At positive $\lambda$ we claim only a finite-precision overlap of the two endpoints.

[Forecast results and original failed test](selective_results.json) · [Assigned jobs](selective_jobs.csv) · [Fourier equations](local.py) · [Separate differential implementation](selective_fd.py)

### Numerical objection and resolution

The first comparison job returned a gap. Eleven of twelve unit checks passed. The [failed check](selective-test-failure.txt) used half-width 8 for an instantaneous comparison. A decaying complex profile has different imaginary tails at the two ends of a periodic box. Dropping four edge cells cannot remove a Fourier derivative's sensitivity to that jump.

We left the old score intact and [isolated the discrepancy](seam_results.json). For the positive sign, 64 cells per unit length, the maximum difference in the first propagation derivative over $|x|\le4$ was 0.000211703, $1.075\,10^{-7}$, $1.137\,10^{-10}$ and $1.249\,10^{-11}$ at half-widths 8, 16, 24 and 32. The original short-box discrepancy over the larger window was 0.01510833. Subtracting the same derivative with the drive disabled isolated the coupling to within $5.56\,10^{-17}$ in that component. We reproduced the short-box failure and ran the same comparison at half-width 32 without loosening its tolerance. All 32 [diagnostic and regression checks](seam.py) passed. The original production width was 24. Near the outer edge even that width misses the $2\,10^{-8}$ pointwise test. No global derivative guarantee is asserted.

## Energy, force and detector work with the original apparatus

The initial source is a compact patch of displaced oscillators. Neither a prescribed field nor an after-release intervention is required. At unit occupation the initial bare actuator energy is 1.76742554 and total energy 4.77254716. At time 6 the actuator region retains 1.37074291 and the initially quiet detector region contains 0.00836607. The field, remaining oscillators, matter and interaction terms are present in the [signed accounts](local_results.json). The point oscillator change and the energy integrated over its region are different quantities.

| Primary diagnostic | Fourier 128, unit occupation |
|---|---:|
| Peak absolute energy drift | $5.34\,10^{-11}$ |
| Peak translation momentum drift | $9.56\,10^{-13}$ |
| Matter momentum change / integrated force, time 6 | −0.06055839303785 / −0.06055839304033 |
| Point detector energy change / integrated input, time 6 | +0.00663600994718 / +0.00663600994718 |
| Drive splitting gradient / negative differential impulse, time 6 | −0.14967054017233 / −0.14967054017236 |

At error $10^{-6}$ on each coordinate the original detector first resolves the endpoints at 2.875. The velocity contrast was $-1.72950\,10^{-6}$ at 2.75 and $-6.65899\,10^{-6}$ at 2.875. Its largest magnitude is +0.00130206 at 6. The maximum signed centroid and phase contrasts were +0.01483652 and −0.00454327. The separate evolution and refinement checks passed the registered gates. At the conjugate midpoint the detector remains blind even though the coherent phase split peaks near 0.00238031.

**Adverse control.** Remove only the reaction on the field. The material trajectories still differ by up to 0.01310776 in centroid, while the two detector traces agree exactly. Evaluating the original Hamiltonian now shows drifts of 0.06333 and 0.06491. The omission removes both the return channel and the basis for using the same closed energy balance.

**A limit with a price.** Multiply the initial displacement by $b$ and divide $g$ by $b^2$. In variables $f/b,q/b$ the matter drive is unchanged in form, but feedback is suppressed by $1/b^2$. On a regular finite interval the scaled dynamics approach the prescribed solution. For unit occupation, increasing $b$ from 1 to 8 increased initial oscillator energy from 1.7674 to 113.1152, while peak deviation of the centroid from the one-way solution fell from 0.00955165 to 0.00012651. A different [singular short-time limit](local-review.md#rotation-as-a-limit) recovers a rotation at one instant and leaves a continuing drive. Neither limit implements ideal readout of the complex ports.

## How long can a weaker source take?

In the [finite aperture study](protocols.md) three shapes at four common energies act on each endpoint. The receiver averages the physical array over a half-unit window. Decisions use the time history, so a resolved reading remains available to the mathematical decoder. An agent storing that history physically would need a further memory model.

| Deadline | Lowest tested resolving energy | Selected cosine power | Maximum centroid disturbance through deadline | Phase disturbance |
|---|---:|---:|---:|---:|
| 4 | 0.19638062 | 12 | 0.00212067 | 0.00412085 |
| 6 | 0.04909515 | 12 | 0.00172007 | 0.00188154 |

At nominal amplitude 0.25 even the largest peak among the three shapes was only $1.126\,10^{-6}$. All three resolved by time 6 at 0.5. We broke ties by centroid disturbance. For the eighth power the detector contrast ratio was in [8.0045, 8.0070] and the centroid disturbance ratio in [3.99462, 3.99463]. These support the [weak-input analysis](cost-review.md). The optimum is limited to this menu. Amplification, controller cost and reset are outside this model.

[Deadline-by-deadline choices, raw contrasts and allowances](aperture_results.json) · [73 jobs](aperture_jobs.csv) · [Implementation](aperture.py)
