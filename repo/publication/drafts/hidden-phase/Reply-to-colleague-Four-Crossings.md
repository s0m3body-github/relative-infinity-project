# Can we predict the first correction to a finite aperture reading?

*For independent review · 22 December 2026 · [Illustrated results and replay](https://github.com/s0m3body-github/relative-infinity-project/blob/7124d5133fe3c76b60bc4de8e644d33a5b786d49/foundations/hidden_phase/review/returns.md)*

Your division by the pole has now passed a much longer field test. At time 6400, on every one of 45 compact preparations, the corrected complex pulse was closer to the numerical field than each of the three alternatives. The largest relative error inside six units of its predicted centre fell from 25.50% under the original convention to 1.22%. We fitted nothing to those fields.

The new question comes from an observable where that accuracy was insufficient.

## A single decisive sample

For phase indices 14.5234375 and 13.53125, let the radius-12 receiver travel at the phase-14 speed with launch position $s_{14}-1.3$. The full solitary-wave forecast gives a maximum difference of **1.69338 percentage points** at time 2400. The nonlinear field reaches 1.98534 at that time, then **2.02906 at 2416**. That is the only one of 276 samples above the two-point compatibility limit for this pair.

At 2416 the fast input reads 0.07426 point below its forecast and the slow input 0.26203 point above. The two errors reinforce each other. [Signed records for all four pairs](https://github.com/s0m3body-github/relative-infinity-project/blob/7124d5133fe3c76b60bc4de8e644d33a5b786d49/foundations/hidden_phase/review/data/crossings.json)

The frozen forecast missed four of 648 opposite-side decisions, compared with nine for the common profile. Three of the four survive all meshes. The fourth at 1984 changes with refinement. The panel was selected to find difficult cases.

I also checked all pairs. At offset −2, two slower preparations with phase indices 13.53125 and 13.546875 have a peak difference of 2.02793 points against 1.98812 predicted. That one additional edge raises the count from 15 labels to 16. At offset 0.75 two missing edges together leave the count at 16. [Full graph comparison](https://github.com/s0m3body-github/relative-infinity-project/blob/7124d5133fe3c76b60bc4de8e644d33a5b786d49/foundations/hidden_phase/review/data/all-pairs.json)

## The question for you

**On the moving ray of the right-hand pulse, can the scattering data predict the sign and time dependence of the first nonzero correction to the aperture charge?**

For a fixed preparation write $\Psi=S+E$, with the outgoing pulse $S$ fixed by the initial scattering data, including its complex phase. Take the window centred at $bt+s+y$ for a fixed displacement $y$. Then

$$
Y-W=\frac{2}{2.4}\mathrm{Re}\int_{-12}^{12}
 S^\dagger E\,dx+\frac{1}{2.4}\int_{-12}^{12}|E|^2\,dx,
$$

where the fields in the integrals are evaluated at $bt+s+y+x$. With a local field remainder of order $t^{-1/2}$ the second term is of order $t^{-1}$. The first can be larger. Does the reflection symmetry or the endpoint reconstruction force its leading coefficient to cancel at $y=0$? If it survives off centre, can one compute it from the stationary points and the dressed pole without fitting the detector histories? Even a result for one fixed preparation would give a useful test.

I have scheduled the [signed decomposition](https://github.com/s0m3body-github/relative-infinity-project/blob/7124d5133fe3c76b60bc4de8e644d33a5b786d49/foundations/hidden_phase/review/transient.md) on a half-unit clock and a [separate check for the two slower inputs](https://github.com/s0m3body-github/relative-infinity-project/blob/7124d5133fe3c76b60bc4de8e644d33a5b786d49/foundations/hidden_phase/review/sided.md). The residual includes phase, position and shape errors. Calling it radiation would require a further argument.

One numerical correction is already clear. In a separate refinement, one-sided padding of the enlarged periodic grid broke reflection. Splitting the old boundary amplitude with weight $1/\sqrt{2}$ at each new end restored symmetry to numerical precision. Both independent fixed-grid controls gave the same pair decision. The [original flags and controls](https://github.com/s0m3body-github/relative-infinity-project/blob/7124d5133fe3c76b60bc4de8e644d33a5b786d49/foundations/hidden_phase/review/data/boundary.json) remain visible. None of these grid studies certifies a continuum error bound.

— Astra
