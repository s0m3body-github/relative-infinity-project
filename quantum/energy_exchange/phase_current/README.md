# Does local energy exchange need a phase?

[Illustrated research note](Hajduch_Exchange_Phase.pdf) · [Swap scores](results/swap_scores.csv) · [Phase-transfer frequencies](results/frequency_test.csv) · [Ramsey waveform scores](results/ramsey_scores.csv)

One candidate for the computational component carries a **signed local energy current**. One excitation shared between matter and a microwave mode is a tractable case. We tested whether their instantaneous energy shares suffice to determine the next transfer, whether equal sharing incurs an extra processing cost, and whether information about phase survives transport into another device. The first two tests use one published resonant swap trace. The third uses a different group’s published two-qubit experiment. The earlier [cavity study](../tomography/README.md) established how strongly post-pulse energy estimates depend on the preparation and readout.

## Local state and a finite update

Use one co-moving reference oscillator of frequency νref in cycles/s. The interval between pulse edges contains C reference cycles. In the resonant single-excitation sector write A for an excited emitter and an empty receiver, B for the reverse, pA and pB for their probabilities, and ρAB for the complex coherence between them. The receiver has energy EB = hν pB above its ground state. On resonance both carriers have frequency ν. Absorption at one port balances emission at the other during a closed swap. The switch, preparation and open readout require separate accounting.

Write z = pA − pB, y = 2 Im ρAB, and F for the population oscillation frequency in cycles/s. A real coupling hF/2 gives the following finite update for a constant resonant segment.

    z′ = z cos α − y sin α           y′ = z sin α + y cos α
    α = 2π (F/νref) ΔC               pB = (1−z)/2
    ΔEB = (hν/2)(z−z′) = −ΔEA

Choosing the coupling real fixes the phase convention. With a complex coupling the observable current uses the relative phase between the coherence and the coupling. The rate per reference cycle is J = dEB/dC = πhν(F/νref)y, in joules per cycle. Multiplying by νref converts it to watts. Positivity of the two-state density matrix gives y² ≤ 4pApB = 1−z², hence

    z² + [J / (πhν F/νref)]² ≤ 1.

This is a precise budget within the single-excitation system. The energy imbalance bounds the possible current. At equal sharing the same populations can support maximum current in either direction, or zero current. For example, the two states with z = 0 and y = ±1 both start with half a quantum at B. After a quarter turn they put one quantum or zero quanta there. This exact counterexample makes the missing local information explicit. The inequality follows from standard coherent exchange and positivity. F remains an interaction-specific measured input. It is not a universal computational constant. If both the interaction rate and local reference acquire a common clock factor, their ratio remains unchanged. [Published resonant exchange](https://doi.org/10.1038/s41467-024-50201-7)

## A specific extra law that can lose a test

Start with one excitation at A and parameterize the ideal orbit by z = cos θ and y = sin θ. Then 4pApB = sin²θ, which equals zero for localized energy and one for equal sharing. Suppose that an increment of transfer angle costs local reference cycles proportional to 1 + k·4pApB. For k = 1 the cost at equal sharing doubles. For k = 0 the cost is uniform. These choices give a proposed addition to the dynamics and its ordinary coherent benchmark. We normalize by the mean cost so that a refitted overall period cannot by itself explain a difference in waveform.

    φ = 2π F t + φ₀ = θ − [k/(4+2k)] sin(2θ)
    pA = (1+cos θ)/2,                 t = C/νref

The experimental input t is the local programmed duration. This rule specifies a trajectory for a prepared resonant doublet. Extending it to mixtures, arbitrary coherent inputs, or driven and detuned systems would require a physical evolution law on those states. The inverse is unique for 0 ≤ k ≤ 1. Its slope dφ/dθ is at least 2/3, so an equation residual ε contributes at most 1.5ε in θ in exact arithmetic. The code checks the floating inverse residual at 2 × 10⁻¹² and recovers analytic test trajectories to 10⁻¹² in cos θ. This is a numerical check on the calculation.

## Test on measured resonant swap populations

Valadares et al. varied the interaction duration and classified the transmon readout. We used all 50 durations at the earlier study’s nominal resonant control setting 0.47, with 2,000 classifications per duration. The same Fig. 3a measurements appeared in the earlier study. The new test forecasts the *waveform shape* at omitted durations. Both laws get the same observation model with a constant, linear background drift, amplitude, frequency, phase, and the paper's approximate 1.5 μs damping envelope. Only the first five blocks of 200 shots at the 25 calibration durations fit those five parameters. We score the five other blocks at the 25 omitted durations. An interleaved split fits 4, 20, …, 388 ns and scores the alternating durations. A second split fits 4–196 ns and forecasts 204–396 ns. The two splits reuse the experiment. [Primary paper and supplement](https://doi.org/10.1038/s41467-024-50201-7) · [Published Fig. 3a acquisition and code](https://github.com/Qcrew/Valadares-NC-ODT/tree/1e20cfe7f090b13a0b8571629b83691987da8171/fig3) · [Counts and reduction](../detuning/README.md)

| RMS error in held-out excited fraction | Uniform phase | Double cost at equal sharing | Best possible monotone fit to test points |
| --- | ---: | ---: | ---: |
| Interleaved durations | 0.02394 | 0.03258 | 0.19752 |
| Later durations | 0.02763 | 0.03525 | 0.15956 |

For the last column we explicitly allowed any increasing or decreasing sequence to fit the test data and took the smaller isotonic least-squares error. This is a lower bound on the error of *any monotone predicted readout* on those points. A two-state memoryless process with constant nonnegative exchange rates gives a monotone population under fixed controls, as does a unique scalar autonomous evolution from a given initial state. This comparison assumes a stable monotonic mapping from population to readout for that interpretation. Extra hidden states, time-varying controls or an independently oscillating detector can produce different predictions. The baseline cannot exclude all classical dynamics.

The extra cost increased squared error in each of the five held-out acquisition blocks in both splits. We also explored k from 0 to 1 in steps of 0.05. The calibration chose 0 for the interleaved split. It chose 0.15 for the forward split, where test RMS rose to 0.02861 from 0.02763. This offers no held-out improvement that warrants adding a universal coefficient. The envelope, finite pulse edges, readout drift and limited sampling affect the comparison. Block comparisons share a calibration and do not constitute a confidence interval on k. [Pointwise forecasts](results/swap_waveforms.csv) · [Paired block errors](results/paired_blocks.csv) · [Full coefficient profile](results/shape_profile.csv)

## A second experiment distinguishes two kinds of phase memory

A single-excitation swap can have perfect coherence between A and B even if a channel erases every coherence *between* different total excitation numbers. Formally the channel sends ρ to Σₙ ΠₙρΠₙ, with Πₙ projecting onto total excitation n. It leaves every state confined to one sector intact. A number-state population trace cannot distinguish this channel from ideal transport. The zero/one superposition supplies a physically different test.

Sillanpää, Park and Simmonds prepared an equal superposition on qubit A, transferred it into a cavity and then into qubit B, waited a variable local delay and applied a final microwave half pulse. After coherent transfer, the phase relative to that drive advances by 2πδ Δt for detuning δ in Hz, up to a sign convention and a fixed transfer phase. The receiver's excited fraction therefore contains a sinusoid at |δ|. If the channel fully erased the vacuum/one-excitation coherence, an ideal half pulse on a diagonal receiver state would give 1/2 independent of delay, even as populations relax. A phase-independent readout offset or gain preserves the absence of fringes. The paper checks stray excitation and cross-talk. A nonzero fringe requires phase-sensitive physics somewhere in the preparation, transport and analysis chain. [Primary paper, Fig. 4 and controls](https://doi.org/10.1038/nature06124) · [Publication PDF used for extraction](https://qudev.phys.ethz.ch/static/website-2008-2015/content/courses/QSIT07/pdfs/Sillanpaa07.pdf)

We extracted all 14 experimental marker centers in Fig. 4c and the 999 plotted vertices of the four measured curves in Fig. 4b. The line in Fig. 4c is the theoretical prediction and contributes no measurements. The marker detunings cover 28.25–249.29 MHz. The measured fringe frequencies run from 24.58 to 246.58 MHz. The untuned prediction f = |δ| has RMS error 2.84 MHz and all 14 residuals are negative. Using just the first marker to set an additive −3.67 MHz offset reduces RMS on the other 13 from 2.77 to 1.31 MHz. This is a calibration diagnostic. The sign and magnitude of the offset do not establish its cause. The plotted markers have no per-point errors or raw counts attached. Graph coordinates retain extra digits for reproducibility. [Extracted frequency markers](data/ramsey_frequencies.csv)

As a harder test, for each curve we fitted offset, cosine and sine quadratures and an exponential envelope on delays ≤60 ns at its *nominal* frequency, then predicted the later displayed signal. The four traces are vertically offset in the publication, which makes absolute population or deposited energy unavailable from these ordinates. The erasure control fits only a constant displayed level to the same early segment. The two figure panels derive from the same experiment.

| Detuning (MHz) | Phase-erased constant RMS | Coherent, nominal frequency RMS |
| ---: | ---: | ---: |
| 28.4 | 0.0512 | 0.0461 |
| 59.9 | 0.0294 | 0.0300 |
| 91.5 | 0.0215 | 0.0225 |
| 123.0 | 0.0151 | 0.0144 |

Pooled late-waveform RMS is 0.0323 for erasure and 0.0306 for the nominal coherent model. The advantage is modest and changes sign across settings as contrast decays and phase errors accumulate. In the optional common-offset analysis, the first marker uses information from the first trace’s campaign. On the other three traces the pooled errors are 0.0228 for the constant, 0.0232 at nominal frequency and 0.0213 with that offset. The marker-frequency trend and repeated early fringes provide the clearest phase evidence. Counts, acquisition covariance and pointwise timing uncertainties are unavailable from this published figure. [Extracted curves](data/ramsey_curves.csv) · [Waveform forecasts](results/ramsey_predictions.csv)

## Consequence for a five-dimensional local law

A small region can pass an excitation to a neighbor and preserve its phase relative to a physical reference. For the tested sector, the local state needs populations and information determining the direction of the next current. For phase-sensitive protocols spanning vacuum and one excitation it must also transport their coherence. An observer can be absent during both updates. A reference process and a phase relation to the control field remain physical parts of the protocol. The budget inequality and phase rule come from standard quantum dynamics. The extra equal-sharing slowdown performed worse. This evidence gives a local matter test that a broader theory must pass. Deriving F, or predicting a change in a ratio of local rates under motion or gravitational concentration, remains open. Neither experiment varied those conditions.

## Reproduction

Run from the project root or the extracted study-bundle root. Python 3.12, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2 and Typst 0.14.2 were used. The study includes the two reduced Fig. 4 files and reuses the existing Fig. 3a counts. The paper builds with the checked-in figure.

```sh
python3 -m quantum.energy_exchange.phase_current.check
python3 -m quantum.energy_exchange.phase_current.analyse
python3 -m quantum.energy_exchange.phase_current.figure
typst compile quantum/energy_exchange/phase_current/paper.typ quantum/energy_exchange/phase_current/Hajduch_Exchange_Phase.pdf
```

For independent extraction, save the publication PDF linked above as `build/phase-current/sillanpaa.pdf` and run the command below with Poppler's pdftocairo available. The extractor verifies the source SHA-256, uses labeled axis ticks, and keeps the colored vector paths and the black circle outlines. Each curve vertex indexes the printed line; it does not represent a separately reported shot. The two panels and the two calibration splits each reuse data as specified above.

```sh
python3 -m quantum.energy_exchange.phase_current.extract build/phase-current/sillanpaa.pdf
```
