# A local count of energy exchanged with one mode

[Can a pair form without training?](assembly/README.md) A third particle can carry energy away. Two launches that agree on all initial pair measurements give distinct later double counts. [Measured two-atom walks](assembly/walks.md) constrain the hopping model but leave these three-body alternatives open.

[Can collisions store a useful bit?](assembly/memory/README.md) Exchanges between a carrier and two visitors give a test of memory without selecting survivors. The same task has a fully deterministic solution with four encounters.

The [rubidium weak-measurement study](excitation_time/README.md) follows every exchange forward and compares seven signed excitation ratios and an earlier fitted peak. The transmitted output can have a negative phase response while the total stored excitation remains nonnegative. [Three-page explanation](excitation_time/Hajduch-forward-change.pdf)

The silicon-spin experiment tests two neighbouring drives operating together. The measured phase rules out halving the available service time for each drive. [One spectator spin, two simultaneous drives](simultaneous_drives/README.md)

For the controller itself, the [drive-energy study](drive_energy/README.md) predicts the outgoing pulse and tests it on 32 measured settings with both qubit outcomes.

An oscillator can accumulate phase while its energy remains constant. A more direct starting point for Hajduch's computational term is the probability that an identifiable excitation has passed from one physical subsystem to another. In a superconducting qubit coupled to a resonator, the subsystems can repeatedly exchange one microwave photon. For each prepared photon number the simplest model has just two states. An atom crossing a microwave cavity provides a second physical realization. Neither apparatus establishes a smallest oscillation in nature. [Hofheinz et al., Figs. 1–3](https://doi.org/10.1038/nature07136) · [Brune et al., Fig. 2](https://doi.org/10.1103/PhysRevLett.76.1800)

The [coherent-state follow-up](coherent/README.md) applies this calibration to eleven additional spectral peaks, tests six population histories, checks the observation window and compares with independently extracted atomic emission peaks. [Illustrated report](coherent/Hajduch_Local_Energy_Exchange.pdf)

The [archived detuning and optimal-swap study](detuning/README.md) tests how quickly energy moves and how much reaches the destination.

The [post-pulse cavity study](tomography/README.md) compares the exchange-rate prediction with the measured one- and two-photon maps and tests how much cavity energy those maps identify.

The [signed-current and phase-transfer comparison](phase_current/README.md) tests a candidate extra cost for shared energy and checks which phase information the local state must retain.

A resonant pair needs one complex coherence to give both current and interaction energy. The three-site example shows where a pairwise description stops predicting a local readout. [Minimal state, tomography and the finite-loop calculation](shared_phase/README.md)

The same exchange law determines the central mode's weight in a three-cavity optical device. Its nominal prediction for a held-out quantum-dot lifetime leaves a shared measurement gap. [Cavity emission study and resumption point](cavity_emission/README.md)

## A mathematical starting point

The circuit and moving-atom readouts put different constraints on erasing the atom–field exchange phase. With a known preparation, one accumulated interaction angle advances the occupied resonant pairs. [Returning energy and the local memory calculation](cavity_memory/README.md)

Prepare the qubit in its lower state with exactly n ≥ 1 photons in one mode. In the rotating-wave approximation only two configurations communicate during the isolated exchange, |g,n⟩ and |e,n−1⟩. On resonance a completed transfer raises the qubit energy by hνᵣ joules and lowers the mode energy by the same amount. The resonator frequency νᵣ fixes the size of the quantum. The capacitive coupling sets a different frequency f★, the spectroscopic splitting at one excitation in Hz. Quantum mechanics gives the matrix element of photon annihilation as √n. In this basis a choice of phase gives the effective Hamiltonian, up to a common offset,

    Hₙ = (h/2) [[−δ, f★√n], [f★√n, δ]],
    fₙ² = δ² + n f★².

Here δ is the detuning in Hz. For a constant setting let C be the phase cycles of a co-moving reference oscillator between preparation and qubit readout, calibrated at νref Hz. The excited population is

    Pₑ(C) = (n f★²/fₙ²) sin²(π fₙ C/νref).

On resonance the mean qubit energy gain is hνᵣPₑ, and the local exchange power is hνᵣνref dPₑ/dC in watts. The transfer reverses after its maximum. Starting in |g,n⟩ the joint energy standard deviation is h f★√n/2. On resonance the first complete transfer reaches an orthogonal state in 1/(2 f★√n) proper seconds, saturating the Mandelstam–Tamm bound for this ideal doublet. Thus two distinct quantities, the energy moved and the available speed of change, already have measurable representatives. Loss, detuning and preparation errors affect an actual trace. A finite two-state sector supplies an exact evolution for each specified n under these assumptions. [Project speed-limit assumptions](../../foundations/process_budget/process_budget_theory_baseline_v1_2.md) · [Earlier finite exchange rule](../energy_concentration/hajduch_energy_contraction.md)

## First comparison from a published figure

Hofheinz et al. measured a resonant splitting of 36.0 ± 0.6 MHz by spectroscopy. At another operating setting they prepared one through six photons and recorded qubit populations versus interaction duration. We extracted the centers and both half-power endpoints of all six Fourier peaks from their Fig. 2d. The independent input is the spectroscopy readout in the same apparatus. Use the one-photon peak at the exchange setting to set δ², then predict the other five frequencies with fₙ² = f₁² + (n−1)f★². This eliminates an unknown common detuning and uses no per-state parameter. [Primary paper with the figures](https://qudev.phys.ethz.ch/static/website-2008-2015/content/courses/QSIT08/pdfs/Hofheinz2008.pdf) · [Extracted peaks and predictions](cavity_peaks.csv)

The photonic ladder is visible. At four photons the peak is near 79.3 MHz and the fixed-coupling prediction is 75.4 MHz. All five comparison peaks lie above their central predictions by 2.2–4.5 MHz. They share a calibration and a 100 ns Fourier window. The plotted −3 dB endpoints describe spectral width. Converting them to statistical errors would require additional measurement information. No significance for the residuals is assigned. The paper discusses operating-point detuning and imperfect pulses. Our check already allows one constant detuning. Other pulse effects, decay and mixtures need assessment in the population traces before a residual could motivate a new law. Preparation itself used pulses informed by the expected scaling. The paper's coherent-state protocol supplies a separate preparation in the same device. [Hofheinz et al., Figs. 2 and 3](https://doi.org/10.1038/nature07136)

The CSV quotes MHz to three decimal places so the extraction can be reproduced. The numerical prediction interval is at most 0.001 MHz wide for the adopted central inputs. It excludes digitization, spectroscopy uncertainty, the shared uncertainty of the first peak, window effects and model error. The underlying repeated single-shot records are absent from this analysis.

## Motion, gravity and the independently testable claim

A common clock factor dτ/dt changes both fₙ and νref per unit of the chosen laboratory coordinate time. It cancels in their local ratio. Along one worldline the rule can therefore be expressed entirely in local counts. Distinct worldlines can accumulate different counts between specified comparison events. In a weak stationary field with Newtonian potential Φ negative near an isolated attracting mass and small speed v in the chosen asymptotically inertial chart, dτ/dt ≈ 1 + Φ/c² − v²/(2c²). A difference in gravitational potential or a stated reference for motion is required for the remote comparison.

* **Motion.** Opposing laser beams interrogating lithium ions at 0.338c tested the relativistic frequency relation to ±2.3 × 10⁻⁹. This tests the transport of an atomic resonance. [Botermann et al.](https://doi.org/10.1103/PhysRevLett.113.120405)
* **Gravity.** Raising one aluminium-ion clock by 33 cm increased its fractional rate relative to the other by (4.1 ± 1.6) × 10⁻¹⁷. This tests weak terrestrial gravity. [Chou et al.](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=905055)
* **Local differential response.** The Paris Rb/Cs fountain ratio gives c² d ln(νRb/νCs)/dU = (0.11 ± 1.04) × 10⁻⁶ in the authors' solar-potential convention. Its common multiplier cancels. A proposed differential coupling has to predict how these specific hyperfine energies respond before this number can constrain it. [Guéna et al.](https://arxiv.org/abs/1205.4235) · [RIP fountain analysis](../../clocks/rb_cs_hyperfine/README.md)

These measurements probe different systems. None varies gravity or relativistic motion while measuring the cavity's local exchange-to-reference ratio. The first research priority is to predict the coherent-state trace from the same exchange matrix elements, using independently constrained preparation and loss, then check whether the atom-cavity data support the same dependence on occupation with their own physical coupling and mode profile. Brune et al.'s published time-domain fit imposed the square-root frequencies. Use the measured population or unconstrained spectral peaks for that test. For Hajduch, a deeper law could derive the matrix element and common proper-phase transport from one local interaction. A claim of a new observable needs a specified physical change and a predicted dimensionless ratio after common transport cancels. The evidence above allows agreement with quantum mechanics and GR and gives no strong-gravity extrapolation. [Atomic measurement](https://doi.org/10.1103/PhysRevLett.76.1800) · [Local composition test](../../gravity/compact_binary/README.md#what-would-give-the-computational-term-independent-physical-content)

## Reproduce the six peaks

Use Python 3 and Poppler's pdftocairo. The extractor reads the vector peak markers and the five interior frequency-axis ticks on PDF page 2. It checks axis linearity and uses rational operations before rounding for display. The source PDF used here has SHA-256 b561f0834c779d7e4ef3a478bbf8abcb105b3489a6d1eee64d4ac3b7d97a7f1f. [Extraction script](cavity_peaks.py)

```sh
mkdir -p build/oscillator-exchange
curl -fLsS https://qudev.phys.ethz.ch/static/website-2008-2015/content/courses/QSIT08/pdfs/Hofheinz2008.pdf -o build/oscillator-exchange/Hofheinz2008.pdf
python3 -m quantum.energy_exchange.cavity_peaks build/oscillator-exchange/Hofheinz2008.pdf --out build/oscillator-exchange/peaks.csv
cmp build/oscillator-exchange/peaks.csv quantum/energy_exchange/cavity_peaks.csv
```
