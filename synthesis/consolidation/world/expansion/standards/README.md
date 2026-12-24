# What must a theory of expansion explain?

24 December 2026 · [Observable and assumptions](protocol.md) · [Radial distance test](contrast.md) · [Runs](runs.md) · [Cell dynamics](../capacity/README.md)

**An observer can compare how far a signal travels per atomic cycle at different epochs.** Explaining why that ratio changes is the deeper problem. Our studies have used a supplied expansion history when computing light propagation, the acoustic scale, material strain and local competition. None of those tests derives the history from a finite local process.

## Four records worth keeping separate

| Record | What it constrains | Dependence on interpretation |
|---|---|---|
| Spectral lines from galaxies | Frequency ratios relative to laboratory transitions | Motion, material standards and propagation all contribute. The [nearby directional map](../../../../../cosmology/directional_expansion/README.md) includes peculiar velocities. |
| [DES supernovae](https://arxiv.org/abs/2406.05050) and [spectral ages](../../../../../cosmology/spectral_aging/README.md) | Arrival intervals broaden with spectral redshift. | The published 1,504-object exponent is 1.003 ± 0.005 statistical ± 0.010 systematic. Our [direct observer-date fit](../../../../../cosmology/supernova_dilation/README.md) gives 0.866 ± 0.038 on 698 and 0.948 ± 0.048 on a narrower 377. Wavelength selection and calibration matter. Retain the difference and the overlapping samples. |
| [Molecular excitation toward PKS 1830−211](https://arxiv.org/abs/1212.5456) | A distant absorber sees a hotter microwave background in molecular units. | At z ≈ 0.89 Muller et al. infer 5.08 ± 0.10 K against the adiabatic prediction of 5.14 K. This requires an excitation model. A changing molecular standard must predict the level populations too. [Present temperature](https://arxiv.org/abs/0911.1955) |
| [DESI acoustic pattern](https://arxiv.org/abs/2503.14738) | A preferred separation measured transversely and radially over many redshifts | The observed angles and redshift spacings test the light path and history. The calculation below assumes one preserved coordinate ruler. Its absolute scale can be eliminated from a ratio. |

A process that removes energy from a photon but leaves pulse spacing unchanged needs an additional explanation of supernova durations. Matching the arrival intervals alone leaves considerable freedom. The observer never compares a dimensional rate with a clock outside the universe.

## 1. Can light come the long way around?

Infinite flat space already has no edge. A finite flat space can instead have periodic identifications. A three-sphere is a finite example without a boundary and without any noncontractible loop. Curvature and topology are different questions. [ESA overview](https://www.esa.int/es/articles/about-us/directorates/science/is-the-universe-finite-or-infinite-an-interview-with-joseph-silk) · [Planck analysis](https://arxiv.org/abs/1502.01593)

On a circle of circumference L, a source at coordinate x can be reached along x and L−x. The longer path normally shows an earlier epoch. It may show a time before the source existed. In three periodic dimensions the image vectors have the form x + (i,j,k)L. Their directions need not be opposite. A source may have no visible copies or many. Searching for repeated circles on the last scattering surface compares a common early epoch. Planck saw no convincing signal. For a cubic torus its reported limit on the inscribed radius exceeds 0.97 times the comoving distance to last scattering. The limit depends on the topology and search.

For a prescribed path, the available coordinate travel is ∫v dt, equivalently ∫(v/F)dT in the [clock comparison](protocol.md). In the standard description this is ∫c dT/A. The past integral starts when the source emitted. The future integral applies to a signal sent now. Recession at a particular distance can equal or exceed c without preventing an eventual arrival. For example, with linear growth forever, the integral grows logarithmically without bound. For exponential growth forever, its future limit is c/H, so some paths remain unreachable. [Horizon discussion](https://arxiv.org/abs/astro-ph/0310808) · [Calculated examples](distances.json)

## 2. What would grow in a finite model?

Three possibilities have different requirements.

* **Fixed neighbours with changing transit times.** Store the delay in ticks of the local reference process and let phase and demand cross each shared face. No new cells are needed to change a measured radar distance. A spatially uniform change could instead be a change of the clocks. Include an independently modelled rod or a second process.
* **Fixed physical cell volume.** In a freely expanding comoving region in three dimensions the number of cells must grow as A³ on average. Its fractional creation rate is 3H. This bookkeeping relation specifies neither where to split nor the source of the new state capacity. If the cells are physical, define what passes from a parent to each child, the energy and phase accounts, connections to neighbours and what signals can reach the new state. An arbitrary random insertion may leave measurable fluctuations. An ordered grid can leave preferred directions. [A result on Lorentz symmetry for Poisson sprinklings](https://arxiv.org/abs/gr-qc/0605006) concerns spacetime events and does not by itself supply a growth rule for spatial cells.
* **Numerical refinement.** A simulation can split a region to improve precision while conserving the same physical supply. Our [forward and reverse experiments](../capacity/carry.md) show that keeping too little information inside each cell can create apparent drift. Convergence of a numerical method says little about whether physical space is discrete.

## 3. Could the spatial relationships themselves emerge?

Give each region an event record, a finite state, a list of allowed exchanges, a phase reference and a rule for delays. Send a pulse from A to B and return it immediately. Count cycles at A. For a short interval under stationary reciprocal propagation, half that count is an operational distance in local light ticks. For extended evolution retain the emission, reflection and reception events. A common time slice for distant objects requires another convention.

A growing network has to explain why an observer counts approximately R³ accessible regions within radar radius R over a suitable range, why pulses are nearly isotropic, and how light crosses a void. If there are no available links where matter is absent, a pulse cannot cross that region. A persistent vacuum state or a direct causal relation could play this role. In GR geometry has its own dynamics even in vacuum. [Emergence from entanglement in special gravitational theories](https://arxiv.org/abs/1609.00026) gives motivation, with no established identification of our universe with this proposed network.

## 4. Can entropy supply the driving law?

A two-region counterexample helps. Take normalized fractions x and 1−x of a conserved demand on a fixed pair. Exchanging a fraction λ of each with its neighbour gives x′ = (1−λ)x + λ(1−x). For 0 < λ < 1 and x ≠ 1/2, concavity raises the binary mixing entropy while the separation remains fixed. This is a coarse description of mixing. A physical temperature and a thermodynamic entropy require microscopic states and a heat account.

Conversely, an ideal adiabatic photon bath cools as 1/A and its entropy density falls as 1/A³. The entropy in the comoving volume stays constant while separations grow. [Thermal history](https://pdg.lbl.gov/1998/bigbangrppbook.pdf) · [Expansion and pressure](https://www.damtp.cam.ac.uk/user/tong/cosmo/cosmohtml/S1.html)

A useful proposed mechanism would have to derive the signed change of link delays or neighbourhoods from local exchanges. Equal loads everywhere are an important control. Any rule driven strictly by a *difference* of neighbouring loads turns off in a homogeneous state, which still permits cosmological expansion. A rule using the absolute load or internal stress could behave differently. It needs an independent rate scale, an energy account and a prediction of expansion, contraction or equilibrium from specified inputs. The [previous competition example](../capacity/README.md) derives the rate change conditional on an imposed separation and therefore cannot be used backwards as a cause of separation.

## 5. Would slower computation look like a larger universe?

Write F for cycles of an actual oscillator per unit model time and v for coordinate advance of a light signal per unit model time. A maximum possible rate enters the observable only through a law relating the oscillator and propagation to it. For fixed endpoints, homogeneous conditions and phase-preserving transport,

    1+z = (v/F) at emission divided by (v/F) at reception.

Take today's F and v as units. In these examples A grows from 1/2 to 1.

| Evolution | Earlier F | Earlier v | Received 1+z |
|---|---:|---:|---:|
| Stable oscillator, ordinary expanding coordinates | 1 | 2 | 2 |
| Oscillator slows while propagation stays fixed | 2 | 1 | 1/2 |
| Both slow together | 2 | 2 | 1 |
| Oscillator slows and propagation slows more | 2 | 4 | 2 |
| Fixed propagation, faster oscillator today | 1/2 | 1 | 2 |

The last two successful redshift examples describe different assumptions. A consistent transformation of all clocks, paths, rulers and evolution laws preserves the observables. [Lombriser](https://arxiv.org/abs/2306.16868) gives a static-geometry representation. The distinction becomes empirical once a different law predicts the evolution **per material tick**.

### A difference that DESI can detect

In the [specified family](protocol.md), p describes the oscillator F = A^(−p) and q describes how the background history scales in the chosen time. Only p+q changes the measured history. At q = −p every power returned the original distances. For q = 0 the following are squared residuals against all 13 [DESI DR2 distances](https://arxiv.org/abs/2503.14738) with the original correlations. The project threshold is 22.362. Columns use different external inputs.

| p with q = 0 | Microwave | Local network | Red giants |
|---|---:|---:|---:|
| −0.01 | 18.64 | 67.39 | 19.63 |
| 0 | 20.56 | 58.41 | 15.39 |
| +0.01 | 29.23 | 51.03 | 12.48 |
| +0.03 | 67.52 | 41.05 | 10.65 |
| +1 | 97,238.42 | 4,926.88 | 4,412.57 |

[All powers, signed residuals and resolution checks](distances.json) · [Original discrepancy](desi_replay.json)

For the strong p = 1 example the rate halves as A doubles. Light slows fourfold. The standard redshift still follows. However, the supplied history per external time now produces a different radial separation per redshift. The measured high-to-low radial ratio at z = 2.33 and 0.51 is **0.39480**, with a 1.96-error interval **0.37769–0.41309**. This branch requires at least **0.67339** for every positive common ruler length, H₀ and matter fraction between zero and one in the flat matter plus constant term family. At the nearest limit the signed measured contrast is −6.091 ± 0.306 in ruler units. The [endpoint calculation](contrast_results.json) uses the [same data again](contrast.md). This rules out that specific extra law. With the consistently transformed law the identical slowdown has the original distances. No absolute cosmic rate of computation is measured.

### Would heat death be the last computation?

If all available free-energy gradients disappear, there may be no means to power a reliable record, reset an instrument or correct errors. A system in thermal equilibrium can still have microscopic motion. A maximum rate that tends to zero also need not imply finitely many remaining updates. With a specified independent time, rates proportional to 1/(1+t) and 1/(1+t)² both decay to zero. The first has an infinite integral, the second a finite one. A global redefinition of time alone cannot alter the number of events. [Krauss and Starkman](https://arxiv.org/abs/astro-ph/0404510) discuss limits under specific future horizon assumptions. The fate of the universe and the finiteness of any observer's future record require a physical model.

**Next experiment.** Hold the network and clock preparation fixed. Compare uniform loading with a gradient of the same total demand and with an empty packet path. Record emission, reflection, reception, the material oscillator and the work spent on each link. A candidate law must predict a change of light travel per material tick without inserting the measured expansion history as its input. Keep the existing gravity and clock failures live.
