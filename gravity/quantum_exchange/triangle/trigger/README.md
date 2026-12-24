# What can a pulse trigger tell a circulating excitation?

The independently measured interference probability predicts which destination receives energy first. The prediction survives replacing an ideal open link with a physical switch that takes time to open. The switch has a separate observational consequence. A single reversible gate operating at the circuit hopping rate predicts the wrong destination at 200 ns for both applied flux signs. A finite pulse that opens a latch as it passes recovers both reversals but delays and distorts the measured population waveform. The early-time figure from the experiment has insufficient information to extract the interference probability. [Original experiment, Figs. 2 and S3](https://arxiv.org/pdf/1606.00077v3) · [Original finite-controller baseline](../full_controller/README.md)

## A phase recorded inside the apparatus

At the preparation event the laboratory excitation occupies site 1. At a later laboratory time the readout distinguishes sites 1, 2 and 3. In the original circuit the two finite supplies A and B have levels 0 through 2n. The exchange rate is j = J/ℏ = 2π × 2 MHz. The excess energy of site 3 and the supply spacing in the original model are ε = h × 35 MHz. The flux Φ controls the relative phase between the two supply links. A third finite register R supplies a physical comparison for their common phase. Work in the sector with fixed count a+b+r = 4n. The map

    I |s,a,b⟩ = |s,a,b,4n−a−b⟩

is an isometry on the *entire* old finite circuit. On either detuned link replace a lowering of the supply by a lowering of that supply and a raising of R. Its reverse raises the supply and lowers R. Call this paired lowering on the 1–3 link L. Direct 1–2 hopping leaves R alone. Every old move has precisely one lifted move of the same real strength, including at both ladder ends. The diagonal energy in this sector can be taken to be H₀ = ε(Nₐ+Nᵦ+|3⟩⟨3|) plus Eᵣ(Nₐ+Nᵦ+Nᵣ), which is a constant addition. The lifted Hamiltonian intertwines exactly with the old full Hamiltonian, including the fast terms. Site probabilities agree at every time for correspondingly prepared states. The construction uses the trigger at the compact apparatus. It assumes both couplers have access to this reference and a common switch. Propagation delays between separated devices would require their own physical model. [Physical moves](relational.py) · [Original Hamiltonian](../full_controller/README.md#the-same-move-at-two-time-scales)

The fixed count is a bookkeeping symmetry. The energy relevant to a paired shift is the supply spacing *minus* the reference spacing. Keeping the original calibrated gap ε therefore requires spacings Eᵣ+ε and Eᵣ, respectively. A degenerate reference uses Eᵣ=0. Assigning all three ladders the same nonzero spacing would cancel the supply energy change. This construction does not determine the absolute energy of a physical oscillator. Quantum treatments of a bounded physical phase reference provide precedent for encoding a relative phase this way. [Bartlett et al., finite reference systems](https://arxiv.org/abs/0812.5040)

Use the original triangular weights wₘ = min(m,2n−m). An aligned preparation has amplitudes proportional to wₐwᵦ exp(−iΦb) in the lifted basis. A controlled phase operation exp(−iθNᵣ) changes the phases of both supplies by θ relative to R. It preserves the total count. The initial alignment is a physical preparation assumption. A mismatch δ between the setup and the switch changes the predicted θ to θ+δ. A printed zero on a pulse generator alone cannot calibrate δ. The comparison below can measure precisely the part of this mismatch that affects the onset.

There is a simple way to prepare that alignment within the model. During preparation restrict each arm to its interior 1,…,2n−1, compensate its bare energy gradient, and use the same real paired shifts with hopping −K. Use diagonal energy 2K everywhere and reduce the middle level by 2K/n. The discrete second difference of w vanishes everywhere except at its peak, where the middle-level shift cancels it exactly. For any interior amplitudes v the quadratic form in units of K is Σ wₘwₘ₊₁ |vₘ/wₘ−vₘ₊₁/wₘ₊₁|². It vanishes only for v proportional to w. The sum of the two arm Hamiltonians therefore has one ground state, the real aligned product in the reference sector. Open the endpoints for circulation and imprint the known loop phase by exp(−iΦNᵦ). Preparing that ground state with real transfers aligned to the subsequent couplers replaces an arbitrary common-phase fit with a physical preparation condition. It requires control of the boundary, detuning and middle-level energy, and a way to prepare the ground state. This is a construction for the model, not a reported step of the experiment. [Exact finite preparation check](relational.py)

A finite preparation record makes the meaning of reading and ignoring the trigger explicit. Program a degenerate memory with label ℓ, apply the conditional rotation with θℓ = 2πℓ/D, and keep that label. Take D = 4n+4 so that both quarter turns are available. Reading an orthogonal label preserves its associated supply state. If the labels were prepared uniformly and discarded, averaging exp[iθℓ(a+b−a′−b′)] kills every unequal-total matrix element exactly. This holds because the largest possible difference is 4n < D. The unread state produces the continuous uniform-phase average of the *finite product* predictions for every subsequent label-independent evolution, including the active switch. Nonuniform labels require their actual preparation weights. A single known alignment keeps its relative coherence when a label is simply left unread. The old fixed-total **pair** occupies one supply sector and gives a different state from the uniform mixture. A spectator tag attached to that original pure pair cannot produce a missing phase by conditioning. [Finite-time mixture check](test_dynamics.py)

There is also a controlled connection to the earlier *classical* phase-averaged reference. In a single normalized triangular arm a shift differs from multiplication by its ideal phase by state norm η = √[6/(2n²+1)], from the adjacent-weight overlap. In the interaction picture embed each classical site state with the same free supply packet. The forward and reverse shifts on one link then give an error operator of norm at most 2jη on the embedded states, and the two links together at most 4jη. The shared latch projection has norm one. Integrating the difference gives an absolute error at most 8jtη in any norm-one site readout, uniformly in the phase label. Averaging preserves the bound. Thus the finite unread-tag construction approaches the classical uniform average at fixed time, while its finite-n identity is with the phase-averaged finite product.

## A phase measurement that predicts the onset

Use an identically prepared calibration trial. Let the two paths of a balanced interferometer transfer one count from B to R or from R to B, and recombine the paths at two ports. The plus-port amplitude on the supplies and reference is (L+L†)/2. The minus port uses the difference. The triangular packet vanishes at the endpoints, so both paths are available with unit norm and the two output probabilities sum to one. For preparations with support at a boundary, a failed-shift outcome completes the measurement. All these transfers conserve the joint count. This ideal measurement still requires a calibrated balanced splitter and relative path sign. A separate trial avoids disturbing the packet used for circulation.

With the circuit already open, the first hop to site 2 has amplitude −ijtχ. The first hop to site 3 has amplitude −ijt(L+L†)χ. For the same preparation χ, therefore,

    lim(t→0⁺) P₃(t)/P₂(t) = ‖(L+L†)χ‖² = 4 p₊ .

Here p₊ is the independently observed plus-port probability. The expression also holds for mixtures by linearity. No fit of a common phase, a visibility or a hopping rate enters the ratio. It measures the real two-count coherence relevant to this onset. Predicting the whole waveform requires more state information.

For a tagged triangular product the ratio is 2[1+κ₂ cos 2(θ−Φ)], where κ₂ = Σwₘwₘ₊₂/Σwₘ². For Φ = π/2, n = 24 and nominal alignment the ratio is 93/4612 ≈ 0.0202. Moving the physical preparation by a quarter turn gives 18355/4612 ≈ 3.9798. Ignoring a uniformly sampled tag gives exactly 2. The old fixed-total pair also gives 2 at onset because the two routes end in orthogonal supply sectors. Its subsequent dynamics can distinguish it from the mixture. These are predictions for specified preparations. Roushan et al. reported neither this calibration observable nor these internal reference states. [Exact results at four widths](results/onset.csv)

## A switch that acts

Keep the reference and introduce a two-state latch. Only the ON state permits the original interaction V = Vᵣ+V꜀. Let a finite pulse move along positions x = 0,…,M on an open path. It starts at x = 0 with the latch OFF. Crossing the bond 0–1 flips the latch in either direction. At all other bonds the pulse moves without changing the latch. The invariant sector reached from this preparation has the latch ON precisely when x ≥ 1. Thus an actuator located at one bond can leave the links open after the pulse has moved on. A return to the starting position closes them. This model describes a reversible latch on a finite interval.

In the reduced sector the time-independent Hamiltonian is

    H = H₀ + H_pulse + Πₓ≥₁ V
    ⟨x+1|H_pulse|x⟩/ℏ = Γ √[(x+1)(M−x)].

The full joint state evolves, including backreaction on the pulse. Total energy is conserved. A prescribed gate probability multiplying V would omit correlations between the moving pulse and the circuit. The M = 1 path gives the single reversible switch. Hopping J and detuning ε come from the circuit protocol. For the switch examples we choose Γ = j. We choose M = 16 for the passing pulse and retain it for every phase, observation time and waveform comparison. Neither Γ nor M is an independent measurement of the experimental trigger. Engineered paths of this form realize a finite spin rotation and have been studied for coherent state transfer. [Christandl et al., original transfer construction](https://doi.org/10.1103/PhysRevLett.92.187902) · [Autonomous clock control](https://arxiv.org/abs/1607.04591)

Starting OFF changes the order of the first transfer. The pulse must cross the first bond before the excitation can change sites. To leading order,

    P₂(t) = M Γ² j² t⁴/4 + O(t⁵)
    P₃(t) = M Γ² j² t⁴ ‖(L+L†)χ‖²/4 + O(t⁵).

For either switch, dividing the two probabilities cancels the opening rate and the first pulse matrix element. The same 4p₊ prediction survives. With distinct opening mechanisms for the two links their amplitudes need not cancel. The probabilities here are unconditional on the final latch reading. The laboratory still supplies the comparison interval from the preparation event. There is no external command to turn on the links during that interval.

For the free pulse the amplitude remaining at the start is cosᴹ(Γt). This follows by treating the path as the symmetric excitation-number basis of M two-level systems with identical flip rate Γ. At Γ = j the free half-opening time is 62.5 ns for M = 1 and 16.50 ns for M = 16. The free pulse returns after 250 ns. The first link has rate 4j in the 16-link model and its strongest link has rate √72 j. A quicker latch has a physical cost. A longer path with every link capped at j would have different dynamics.

## What the observations distinguish

The comparison retains the original six Fig. 2c readings of D = P₃−P₂, the laboratory time origin, the nominal 4 MHz modulation and the three programmed fluxes. The finite model uses n = 24 and the tagged nominal alignment. The conventional reference integrates a site excitation driven by classical cosines, coupled to the same quantum pulse and latch under the same initial conditions. It has no finite supply ladders. The original n = 128 fixed-pair baseline and the prior n = 24 locked calculation remain available. [Earlier six contrasts](../full_controller/results/contrasts.csv) · [Signed residuals, graphical ranges and latch occupations](results/contrasts.csv)

| Flux | Time | Measured D | Already open | Single switch | Passing pulse, 16 links |
| --- | ---: | ---: | ---: | ---: | ---: |
| +π/2 | 100 ns | +0.865 | +0.985 | +0.372 | +0.872 |
| +π/2 | 200 ns | −0.784 | −0.950 | +0.810 | −0.861 |
| 0 | 100 ns | −0.065 | −0.035 | +0.003 | −0.002 |
| 0 | 200 ns | −0.096 | −0.030 | +0.030 | −0.008 |
| −π/2 | 100 ns | −0.818 | −0.985 | −0.373 | −0.875 |
| −π/2 | 200 ns | +0.854 | +0.947 | −0.808 | +0.863 |

The respective six-point RMS errors are 0.1180, 0.9802 and 0.0591 for the finite models and 0.1281, 0.9816 and 0.0642 for their conventional counterparts. The equal-rate single switch gets the 200 ns signs wrong far beyond the graphical reading ranges. This rejects that assignment of rate, initial OFF state and common gating protocol. The passing pulse gets all four nonzero-flux directions right. Two of its six point predictions still fall outside the corresponding graphical ranges. Those ranges describe reading the figure and have no assigned confidence level.

### Carrying the same switch through the whole trace

Fig. S3 provides a stronger test of the 16-link choice. The following comparison freezes the pulse path, rate and zero and uses the same bright marks, time windows and ripple filter as the earlier study. These readings come from the same experimental programme. They probe times between and beyond the six Fig. 2c samples. In the table every entry is an RMS error in site probability units.

| Population or ripple | Window | Initially open | Single switch | Passing pulse |
| --- | --- | ---: | ---: | ---: |
| Population | 0–300 ns, 364 marks | 0.06593 | 0.48260 | 0.26348 |
| Population | After 300 ns through 1,400 ns, 1,342 marks | 0.24171 | 0.35153 | 0.37170 |
| Ripple | 0–300 ns, 287 triples | 0.01903 | 0.01756 | 0.01803 |
| Ripple | After 300 ns through 1,400 ns, 1,096 triples | 0.02248 | 0.02047 | 0.02001 |

The first Q3 peak of the passing pulse arrives late, even though its amplitude near 100 ns happens to agree well. The pulse returns to the latch on subsequent circulations. Over 300–1,400 ns the driven standard reference also gets worse when the same passing pulse is added, from 0.27136 raw population RMS to 0.39587. Letting each observed value vary anywhere in its vertical graphical range keeps the passing-minus-open **population mean squared error** positive, from +0.0496 to +0.0829 early and from +0.0586 to +0.1001 later. These are deterministic graphical sensitivity bounds. They exclude unmodelled horizontal and readout errors. The corresponding ripple intervals include zero. A model that suppresses changes can score well on that filtered observable while missing where the energy went. The 16-link pulse is a constructive example of an internal trigger, and the full trace favors the simpler already-open dynamics for this apparatus. [All finite and standard scores](results/waveforms.csv) · [Graphical bounds](results/graphic_comparison.csv) · [Signed readouts](results/waveform_residuals.csv)

![Measured Q3 populations alongside the initially open circuit and the autonomous 16-link passing pulse, through 300 and 1,400 ns.](results/trigger_waveforms.png)

### What the first marks can measure

The first quarter of the 35 MHz modulation lasts 7.14 ns. Only one Fig. S3 column in this interval has bright marks for both destination sites. At 2.11 ns their central readings are P₂ = 0.033722 and P₃ = 0.022049. The sum of their *lower* graphical endpoints is 0.046692. For an excitation initially confined to site 1, any of these gates gives P₂+P₃ ≤ 5(jt)². Indeed the norm of the hop from site 1 into its complement is at most √5 ℏj, from one direct hop and two unit shift paths to site 3. Evolution inside the complement is unitary, and integrating the incoming amplitude yields the bound, including for an entangled switch. Even allowing half a column to the right and using π < 22/7 gives an upper bound of 0.00793. Reaching 0.046692 ideally requires at least 7.69 ns. Site 2 already reads 0.0285 in the nominal zero-time column. These records cannot give an experimental value of the onset ratio under the ideal preparation, readout and time origin. Marker widths, readout offsets, initial preparation and timing all matter here. The discrepancy does not identify which one dominates. [Early measured marks and signed residuals](results/early_marks.csv) · [Authors’ waveform and protocol](https://arxiv.org/pdf/1606.00077v3)

## How accurately can a passing pulse recover the already-open circuit?

Consider the free pulse together with a circuit that is already open. The difference of its Hamiltonian from the coupled switch model is confined to x = 0 and has norm at most 4ℏj on that branch. Duhamel’s identity bounds the difference of the two joint states by 4j ∫₀ᵗ |cos(Γs)|ᴹ ds. This comparison uses the free pulse only inside the bound and includes backreaction in the actual evolution. The error in D is at most twice this norm distance.

For Γ = j and t ≤ 200 ns, jt ≤ 4π/5. For even M the integral from 0 to π/2 of cosᴹ x is (π/2) binom(M,M/2)/2ᴹ. Bound the remaining interval by (3π/10)(81/100)ᴹ since |cos(4π/5)| < 0.81. With π < 22/7 this gives a rational bound independent of the supply width or phase. At M = 128 it is 0.88486 rounded upward. The magnitudes of all four computed nonzero-flux already-open contrasts exceed 0.946, so this conservative estimate suffices to preserve their signs. At M = 16 the bound is uninformative and the table uses the direct evolution. For fixed t in this interval one can reach any positive tolerance by increasing even M. The binomial factor tends to zero since its product over k = 1,…,M/2 is bounded by (1+M/2)⁻¹ᐟ², and the tail is geometric. The increase in physical link strengths is part of this result. [Rational bound and onset calculation](relational.py)

## Reproduction

Run from the project root. The onset and uniform-error checks use the standard library. The joint evolution and scientific plot use NumPy, SciPy and Matplotlib with the same environment as the parent study. The finite pulse calculation uses a sparse matrix exponential. The conventional driven calculation uses an independent DOP853 integration. These waveform values are floating-point predictions. The onset identity, count-sector equivalence and analytic error bound have separate finite derivations. The paper supplies graphical readouts and no independent calibration of the switch transfer function or common phase at the chip.

```sh
python3 -S -m gravity.quantum_exchange.triangle.trigger.relational
python3 -S -m unittest simulator.test_triangle_trigger
python3 -m unittest gravity.quantum_exchange.triangle.trigger.test_dynamics
OPENBLAS_NUM_THREADS=1 python3 -m gravity.quantum_exchange.triangle.trigger.study --out build/triangle-trigger
python3 -m gravity.quantum_exchange.triangle.trigger.plot build/triangle-trigger
python3 -S -m unittest discover -s simulator -t .
python3 -S -m simulator check --case triangle-circulation --table
```

The full report regenerates the six signed comparisons, the early-time audit, the onset fractions, the Fig. S3 RMS summaries and the per-column signed residuals in `waveform_residuals.csv`. The complete original simulator reports, under both preparation settings, reproduce their pre-study values. Its five existing measurement gaps remain. The earlier gravitational source proof concerns the Hamiltonian with the links open. This enlarged system also stores pulse and latch-dependent interaction energy. Its gravitational coupling has not been inferred from these population data.
