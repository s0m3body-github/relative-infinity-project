# Why does a sixth-order lattice leave a fourth-order bound-pair error?

**Relative Infinity™ · 25 December 2026** · [Derivation](derivation.md) · [Predictions and evidence](records/README.md) · [Reproduce the result](#try-the-test)

**The continuum reference already implies $E^2=M^2+P^2$ by covariance.** We bind a charged scalar to a neutral scalar, fix the contact strength at rest and measure how discretizing space changes the moving pole, its derivatives and its electric current.

**Improving the motion of each particle left a larger error in the motion of the pair.** In this one-dimensional scalar model we could calculate the leading error from the spatial difference rule alone. A correction that passed the energy, rate and charge checks also produced an exponentially growing mode. We found a spatial alternative with a positive squared-energy operator. One of its controls then gave us a new prediction about the electric current.

This illustrates [Symanzik improvement](https://www-library.desy.de/preparch/desy/postpr/1983/desy83-016.pdf). Controlling the free dispersion at fixed momentum leaves the interaction loop sampling the entire momentum zone. The power, sign and coefficient of the surviving error depend on this regulator. [Lüscher and Weisz](https://www-library.desy.de/preparch/desy/postpr/1984/desy84-018.pdf) discuss positivity problems with improved actions. Our [pole test](derivation.md#stability-of-the-spatial-replacement) addresses this specific kernel. How nature transports binding energy remains a separate question.

The [static metric test](stress/README.md) distinguishes couplings with identical flat-space results. The [transverse stress study](stress/transverse/README.md) asks whether a pressure moment can identify a growing mode.

## Why fit the energy and then perturb it?

The [first pair](../bound.md) had the wrong inertia. Let the strength of its constant contact vary arbitrarily with momentum. At any given momentum a desired bound energy fixes the wavefunction up to an overall phase. There is no remaining freedom to change the two mass responses while keeping the fitted interaction fixed.

For masses 0.2 and 0.8, rest energy 0.98, momentum 1 and pitch 1/16, the [supplied study](reference/RI_binding_note.pdf) and our replay give the following readings. Each mass response is the moving energy derivative divided by its own rest derivative. The rows use the same momentum.

| Interaction or control | Energy | Charged mass | Neutral mass |
|---|---:|---:|---:|
| Original on-site contact | 1.37119054 | 0.69186659 | 0.73469727 |
| Contact with pair hopping | 1.40945090 | 0.73893942 | 0.71676292 |
| Contact fitted to the entire point energy curve | 1.40014280 | 0.72448257 | 0.72299729 |
| Scalar pair with the mass dependence of the weight frozen | 1.40014283 | 0.72632334 | 0.70245230 |
| Scalar pair with that dependence retained | 1.40014283 | 0.69992868 | 0.69992858 |
| Point reference at this pitch | 1.40014280 | 0.69992861 | 0.69992861 |

The last two scalar calculations have identical unperturbed spectra. The physical intervention distinguishes them. A third probe changes only the binding strength. With equal masses the mass responses agree by symmetry, yet this third response misses the scalar target $M/E$ by $2.91\times10^{-7}$ at the same binding, momentum and pitch. These are frequency derivatives. Turning them into clocks would require a transition, a preparation and a readout.

## What survives a finer grid?

Halve the pitch $h$. For the proposed sixth-order spatial law, the leading single-particle error should shrink by a factor of 64. The bound pair samples the whole momentum zone, including momenta comparable to $1/h$. Its leading error shrinks by a factor of 16. The [first forecast](../transport-protocol.md) specifies the sign and coefficient of this effect.

For the unequal pair above let $R=E^2-M^2-P^2$. The table shows $R/(P^2h^4)$ at $P=1$. The correction acts on the pair, with a strength calculated from the spatial rule. No moving energy enters its calibration.

| Pitch | Sixth-order constituents | With spatial correction | Opposite sign |
|---|---:|---:|---:|
| 1/16 | −5.12804 × 10⁻⁵ | −1.64852 × 10⁻⁶ | −1.00912 × 10⁻⁴ |
| 1/64 | −4.97544 × 10⁻⁵ | −1.07338 × 10⁻⁷ | −9.94015 × 10⁻⁵ |
| 1/256 | −4.96550 × 10⁻⁵ | −6.97566 × 10⁻⁹ | −9.93030 × 10⁻⁵ |
| Predicted limit | −4.96481 × 10⁻⁵ | 0 | −9.92962 × 10⁻⁵ |

The fourth-order law in the supplied note has a logarithmic correction. Its two predicted slopes survived independent decimal quadrature. With the sixth-order law the data support vanishing slopes and a nonzero limit of the scaled error. The same calculation predicts the leading response to changing either mass or the coupling.

## A correction that fails outside the positive branch

The spatial correction alone leaves a charge error. Adding a term proportional to $E^2$ to the inverse binding strength removed that error on the tested branch. When we looked for **all** poles at rest, we found one at $E^2\simeq-9.42\times10^8$ for $h=1/16$. A negative squared frequency admits exponential growth. The mode moves further away as the pitch shrinks. It still rules out this expression as an exact stable time evolution at finite pitch.

The [replacement](stability-protocol.md) uses a linear combination of nearby neutral field values and a one-site hop of the charged pair. Both coefficients come from the spatial rule. The filter changes the high-momentum content of the binding interaction. The hop moves the bound energy and carries electric current. A [positivity argument](derivation.md#stability-of-the-spatial-replacement) covers all translation momenta in the reduced two-body model. It makes no claim about additional particle sectors.

## The failed control that separated two charge readings

At zero momentum transfer both a wavefunction overlap and the scalar current give unit charge. At transfer $Q=0.5$ the overlap is about 6.17% too large. Deriving the current matters.

We made an extra test too strong. The written forecast required the leading charge error to vanish with **both** spatial changes. The executable test also required it with the neutral filter alone. That extra test [failed](records/stability.json). The filter still left the pair at the wrong moving energy.

We used that failure to [predict two different readings](transfer.md) before trying five new combinations of masses, binding and transfer. In the Breit frame the incoming and outgoing energies agree. Starting the pair at rest makes a second contribution visible. We computed the temporal and spatial currents independently, at the same spacelike transfer in each frame.

For a new charged mass 0.35, neutral mass 0.65, binding 0.013 and transfer 0.75, these are the **scaled charge errors** $(F_h-F_\infty)/h^4$ at $h=1/256$.

| Frame | Filter-only prediction | Filter alone | Filter and hop | Continuum energies inserted by hand |
|---|---:|---:|---:|---:|
| Equal energies | 2.82197 × 10⁻⁶ | 2.82220 × 10⁻⁶ | 2.21869 × 10⁻¹⁰ | 2.53552 × 10⁻¹⁰ |
| Initially at rest | 7.29422 × 10⁻⁶ | 7.29459 × 10⁻⁶ | 3.77157 × 10⁻¹⁰ | 2.99832 × 10⁻¹⁰ |

The last column isolates the effect of shifting the energy. Those forced states generally lie off the finite-pitch pole. Across all five new cases, omitting the term that becomes visible from rest missed the 1% criterion every time. The complete result passed. The largest discrepancy in the [36 comparisons](records/frame.json), including the original example and both zero controls, was 0.026% of the corresponding filter-only prediction.

## Try the test

From a checkout with Python 3.12, NumPy and SciPy, the first command recalculates the last table. The second runs the three studies, including the original checker and the adverse test. Neither command needs a cluster, credentials or a data download.

~~~sh
python3 -m quantum.electron_current.radiation.moving.transport
python3 -m quantum.electron_current.radiation.moving.transport --all
~~~

**An invitation to independent review.** Try a different integration method for the two frames, look for a missing contribution to the current, or challenge the uniform estimate near the edge of the momentum zone. Please [report a discrepancy](https://github.com/s0m3body-github/relative-infinity-project/issues/new) with the revision, input parameters, held-fixed quantities and signed result. A second derivation of the coefficient would be particularly valuable.

## What this leaves open

The continuum reference comes from [Batiz and Gross](https://arxiv.org/pdf/nucl-th/9803053). The [dependency inventory](derivation.md#dependency-inventory) records what we supplied. Following their [gravitational calculation](https://arxiv.org/pdf/nucl-th/9908050), the [metric test](stress/derivation.md) includes the interaction stress. Matching the metric coupling to microscopic dynamics remains open, as do dynamical gravity and the spin-resolved lithium and bismuth readings.

Martin Hajduch founded Relative Infinity and directs the scientific programme. OpenAI ChatGPT contributed the [original note](reference/RI_binding_note.pdf), [checker](reference/RI_binding_check.py) and [grid](reference/RI_binding_grid.csv). OpenAI Codex contributed the extensions, predictions, code, runs and text. The calculations use different implementations within the same project. Independent human verification, peer review and a novelty assessment remain open.
