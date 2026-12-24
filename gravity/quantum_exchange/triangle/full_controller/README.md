# One circulating excitation, two energy supplies and a pulse trigger

One local Hamiltonian predicts circulation, tracks energy exchanged with both controls and restricts the weight of that energy in a conserved gravitational source. In the original finite preparation, conservation along **one circulating history** suffices to fix the relative weights of stored and interaction energy. The gravitational inference is conditional. The qubit experiment measured populations. Its published figure resolves the direction of circulation much more clearly than the phase of the fast population oscillations. [Original six-point comparison](../README.md) · [Roushan et al., article](https://doi.org/10.1038/nphys3930) · [Authors’ manuscript and supplementary Fig. S3](https://arxiv.org/pdf/1606.00077)

The [finite trigger and passing-pulse study](../trigger/README.md) now makes the phase reference part of the circuit. It derives a calibration for the initial destination ratio and tests two autonomous switches on the same records.

## The same move at two time scales

Work in the one-excitation manifold of a stationary apparatus. The laboratory pulse trigger sets the initial event. At a later laboratory reference time, read which site is excited. Sites 1 and 2 are degenerate, site 3 costs an additional ε = h × 35 MHz. Subtract the common one-excitation energy. Each supply has levels 0 through 2n with spacing ε, unit adjacent shifts and vanishing shifts past its boundaries. A acts on link 2–3, B on 1–3. Write Tᵢ = |3⟩⟨i| and Sᵢ for lowering the adjacent supply. With the positive direct hop on 1–2 the model is

    H₀ = ε (Nₐ + Nᵦ + |3⟩⟨3|)
    Vᵣ = J (|1⟩⟨2| + T₂Sₐ + T₁Sᵦ + Hermitian conjugates)
    V꜀ = J (T₂Sₐ† + T₁Sᵦ† + Hermitian conjugates)
    H  = H₀ + Vᵣ + V꜀ .

On each detuned link this is one real site flip times one real register displacement. In the interaction picture of H₀, Vᵣ stays constant. The two parts of V꜀ acquire phases exp(±2iωt) with ω = ε/ℏ. Averaging one fast period gives the previous resonant generator. The full calculation retains these terms with the same hopping strength. The nominal experimental modulation is 4 MHz and its resonant half-amplitude gives J/h = 2 MHz. Equal effective links, closed unitary motion, time-independent square pulse parameters during circulation, equally spaced finite supplies, and frequency-independent shift amplitudes are idealizations. Neither the microscopic controller states nor the turn-on waveform at the chip were reconstructed.

Both preparations put the excitation on site 1. With wₘ = min(m, 2n−m), the normalized supply amplitudes are proportional to

| Preparation | Amplitude at (a,b) | What sets the phases |
| --- | --- | --- |
| Fixed total | δₐ₊ᵦ,₂ₙ wₐ exp(iΦa) | Φ is relative to the other supply. A common phase rotation is a global phase. |
| Trigger-locked product | wₐ wᵦ exp[iα(a+b)−iΦb] | The two phases relative to the pulse onset are α and α−Φ. |

Each individual supply has exactly the same energy distribution in both preparations. The correlations and total-energy spread differ. The published phase of the 2–3 modulation is zero and the 3–1 modulation sets the flux. Take α = 0 as the literal trigger convention, orient positive Φ to reach site 3 first, and vary α separately. The published description provides no independent common-phase calibration at the chip. The standard reference integrates the three-site Schrödinger equation with two real prescribed cosines. Their hopping frequencies are 2j cos(ωt−α) and 2j cos(ωt−α+Φ) for j = J/ℏ. The direct link has hopping j. For the fixed-total comparison, average the reference populations uniformly in α. Equal supply marginals and equal relative phase do not make the finite entangled packet exactly equal to this classical ensemble.

There is a direct way to see why the trigger matters. At short times, P₃/(jt)² tends to the squared norm of (Sᵦ + Sᵦ†)χ. For the fixed total, the raised and lowered states occupy orthogonal total-energy sectors, and the coefficient is exactly 2. For the locked state it is 2[1+κ₂ cos 2(α−Φ)], where κ₂ = Σwₘwₘ₊₂ / Σwₘ². For Φ = π/2 and α = 0 this tends to zero as the phase reference sharpens. The two preparations already make different onset predictions at identical individual stored energies. Merely increasing n cannot give the fixed-total pair a trigger phase.

## Energy at a shared boundary

The closed evolution conserves H. In units of ε, the measured-site probability and the calculated energy changes obey

    P₃ + Δ⟨Nₐ⟩ + Δ⟨Nᵦ⟩ + ⟨Vᵣ⟩/ε + ⟨V꜀⟩/ε = 0 .

Both interactions have zero initial expectation. To assign energy to each part, give half of each site–supply interaction to either side and the direct 1–2 interaction wholly to the sites. For any such assigned operator E, the current into that part is i⟨[H,E]⟩/ℏ. Its complement has exactly the opposite current. The half split specifies a bookkeeping convention. The total energy and the cut balance are independent of how a shared interaction is divided. Calculated changes for Φ = +π/2 with the original n = 128 packet illustrate the point.

| Time | Stored in sites (P₃) | Stored in A | Stored in B | Resonant interaction | Fast interaction | Sites including their share | A including its share | B including its share |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 ns | 0.992105 | −0.332783 | −0.660944 | −0.004865 | +0.006487 | +0.992938 | −0.332201 | −0.660737 |
| 200 ns | 0.009081 | +0.321398 | −0.327279 | +0.000264 | −0.003463 | +0.008071 | +0.319245 | −0.327316 |

At 200 ns almost all the excitation is back on a lower-energy site. Supply A has nevertheless gained about 0.32 quanta and B has lost about 0.33. A site-only energy measurement misses this transfer. The experiment did not read either supply. [Both preparations and all signs](results/energy.csv)

## One history fixes three relative source weights

Consider a compact system in a locally uniform, weak gravitational potential. Suppose the integrated source energy has the constant-coefficient form Q = aH₀+bVᵣ+dV꜀ and its expectation is conserved along the chosen closed history. Exact conservation of H reduces this premise to

    (a−d) Δ⟨H₀⟩ + (b−d) Δ⟨Vᵣ⟩ = 0 at every time.

It suffices for the two energy changes to be linearly independent as functions of time. They can be tested at preparation, without fitting a curve. Measure energy in h × 1 MHz and write u = 2π × 1 MHz × t. For the fixed-total Φ = +π/2 packet at n = 128, let κ = Σwₘwₘ₊₁ / Σwₘ² = 1−3/(2n²+1). Applying the finite Hamiltonian through three state derivatives gives

| Derivative at u = 0 | Stored energy ⟨H₀⟩ | Resonant energy ⟨Vᵣ⟩ |
| --- | ---: | ---: |
| Second | 560 | 0 |
| Third | −3360κ | −1120κ |

The second derivative forces a = d. Because κ is nonzero, the third derivative then forces b = d. The determinant is −627200κ = −6850278400/10923. The independent exact calculation for the trigger-locked product at n = 24 gives determinant −1883834596000000/1532808577. The calculation starts from integer packet amplitudes with phases 1, i, −1, −i. It builds ψ⁽ᵏ⁾ = (−iH)ᵏψ and applies the product rule to ⟨ψ|O|ψ⟩. Normalization is the final integer division. An arbitrary multiple of the identity can be removed from H in these derivatives. [Exact calculation](source.py)

This weakens the earlier premise of conservation in every possible preparation. Under the resonant reduction H₀ and Vᵣ are separately conserved, so the same argument leaves their relative weight undetermined. The physical premise of a conserved source, its three-term form, the ordinary mass normalization and the coupling to a gravitational field are distinct assumptions. The circuit measures none of them. No restriction on a general position-dependent source, stress response or nonlinear function of H follows from the determinant.

## Comparison with circulation data

The original Fig. 2c contrast is P₃−P₂ at 100 and 200 ns for Φ = +π/2, 0, −π/2. Keep the original n = 128 resonant calculation as the baseline. All four nonzero-phase directions survive the full evolution. The six-point RMS errors are 0.13577 for the original finite reduction, 0.13504 for the full fixed packet and 0.13522 for its phase-averaged standard reference. For the n = 24 locked packet and the corresponding driven reference the errors are 0.11804 and 0.12808. The four directional amplitudes are still overpredicted. The finite width is a model choice. There is no independent apparatus measurement of it. [Observed contrasts and signed differences](results/contrasts.csv)

Fig. S3 gives a longer positive-circulation record from the same experimental programme. It shows bright measured marks and darker fitted traces. We extracted 1,706 site–column readings from the bright marks alone. The horizontal tick calibration uses t = (x−116) × 1400/663 ns. The vertical coordinate is P = (395.5−y)/385.5. The typical half-column time resolution is about 1 ns. Where several bright pixels occur in a column, use the median and keep the whole vertical extent with an additional pixel on each side. The dots can overlap across time and some are obscured by the fit. Column readings share marks, and the paper gives no per-column shot uncertainty or covariance. [Measured marks](figure_s3.csv) · [Image extraction](extract.py)

The main diagnostic cancels a constant offset and a local linear trend. For each site and column k use Fₖ = (2Pₖ−Pₖ₋₃−Pₖ₊₃)/4 only when all three marks are visible. This retains 97% of a 70 MHz sinusoid's amplitude. It also retains graphical noise and other short-time structure. Every model uses the same columns. Score the first circulation up to 300 ns, then the remainder to 1,400 ns. There are 287 and 1,096 usable site–column triples respectively. No visibility, amplitude, rate, phase or time shift was fitted for the primary comparisons.

| RMS ripple error in probability units | First 300 ns | Later |
| --- | ---: | ---: |
| Original packet shape, resonant, n = 24 | 0.01588 | 0.02007 |
| Same fixed-total packet, full | 0.01582 | 0.02004 |
| Phase-averaged standard, full | 0.01582 | 0.02004 |
| Trigger-locked packet, resonant, n = 24 | 0.01588 | 0.02007 |
| Same trigger-locked packet, full | 0.01903 | 0.02248 |
| Trigger-locked standard, full | 0.01911 | 0.02352 |

The narrow early improvement for the fixed packet and the worsening for the nominal locked packet are both smaller than what the graphical ranges permit. For example, the fixed packet changes early mean *squared* error by −0.00000186. Letting each observed triple vary over its graphic range gives a conservative interval [−0.0000280, +0.0000277]. For the locked packet the figures are +0.000110 and [−0.000476, +0.000738]. These are outer bounds on graphical sensitivity. A confidence level would require a measurement error model. Restricting to sites where the nominal resonant probability is below 0.2 gives first-window RMS values of 0.00936 fixed and 0.01399 locked, against 0.00942 for the resonant driven reference. Changing n from 24 to 12 moves the full early RMS by 0.000005 fixed and 0.00021 locked. [All sites, windows and widths](results/scores.csv) · [Paired graphical sensitivity](results/paired_mse.csv)

![First circulation of Q3 above a close-up of its fast variations. Vertical bars span the graphical reading ranges.](results/circulation.png)

Two checks qualify the interpretation. First, giving the driven model 16 common phases and choosing the best one on the first 300 ns picks 11π/16. Freezing that choice gives 0.02110 on the later ripple record, versus 0.02009 for the resonant reference. Second, the authors fitted 4.1 MHz to this record. Using that rate in our nominal locked driven reference improves the later raw population RMS from 0.271 to 0.109, while the ripple RMS moves from 0.02352 to 0.02404. Both are retrospective sensitivity checks. [Phase-selection record](results/phase_sensitivity.csv) · [Rate comparison](results/scores.csv)

As a check on what the figure itself can resolve, we digitized the authors’ darker fit separately. On columns where both it and the data are visible, its early ripple error is 0.01708 versus 0.01664 for the nominal resonant reference. Later it improves to 0.01968 versus 0.02026. The published fit tracks the later *population* envelope much better (0.088 versus 0.279). Our own 4.1 MHz reconstruction still differs from the authors’ plotted population fit by 0.118 RMS in that later window. The archived plot supports the coarse circulation and the authors report resolving fast structure in their fit. This reduction cannot identify the common trigger phase or establish a unique finite supply preparation. [Published fit pixels](figure_s3_fit.csv) · [Common-column check](results/published_fit_check.csv) · [Authors’ interpretation](https://arxiv.org/pdf/1606.00077)

## Numerical checks and reproduction

The finite calculation builds the real Hamiltonian from the original terminal moves and uses a Chebyshev expansion for each time step. Subtract the middle bare energy and bound the spectral radius by half the bare energy span plus 4J. For exp(−izX) with ‖X‖ ≤ 1, the omitted tail past p is bounded by 2uᵖ⁺¹/((p+1)! [1−u/(p+2)]), with u ≥ |z|/2 and p+2 > u. This follows from the integral bound |Jₖ(z)| ≤ (|z|/2)ᵏ/k! for real z. A rational upper bound uses π < 22/7. Factorial growth guarantees termination. The code takes the first p meeting 10⁻¹⁵ per step, giving a polynomial-truncation norm bound (1+10⁻¹⁵)⁶⁶³−1 over Fig. S3 in exact arithmetic. Floating-point evaluation has a separate error. Checks include a direct matrix exponential for a small full circuit, the original rational resonant solver, norm conservation, summed energy and the short-time onset coefficient.

For the six-point fixed-total replay at n = 128, retain bare sectors within 32 counter-rotating steps of the initial sector. In the interaction picture of H₀+Vᵣ every V꜀ changes that sector by one and has norm at most 2J. The full and projected Dyson sums acting on the packet agree through order 32. The unitary remainder in each evolution bounds their state difference by 2(2jt)³³/33!, below 3.3 × 10⁻¹⁴ at 200 ns. For the complete S3 waveforms we evolve all sectors through n = 24 and repeat at n = 12. The independent classical reference uses DOP853. Doubling the phase quadrature from 8 to 16 points changes the averaged positive-flux population by less than 4 × 10⁻¹³ on the plotted grid.

Run from the project root. The exact witness and frozen simulator use Python's standard library. The waveform study uses NumPy, SciPy and Matplotlib. The optional image reduction also uses Pillow and Poppler.

```sh
python3 -S -m gravity.quantum_exchange.triangle.full_controller.source
python3 -S -m unittest discover -s simulator -t .
python3 -S -m simulator check --case triangle-circulation --table
python3 -m unittest gravity.quantum_exchange.triangle.full_controller.test_dynamics
OPENBLAS_NUM_THREADS=1 python3 -m gravity.quantum_exchange.triangle.full_controller.study --out build/triangle-full/report
```

The report writes the signed finite-minus-observed and standard-minus-observed ripple residuals and their direct difference to `ripple_residuals.csv`. The [signed ripple residuals](results/ripple_residuals.csv), all summary CSVs and the plot are included here and regenerated by that command. The 13 original simulator records retain their existing criteria. As Fig. S3 reuses the circulation procedure and lacks pointwise uncertainties, its graphical score is reported here separately.

To check the digitization, save the [arXiv v3 PDF](https://arxiv.org/pdf/1606.00077v3) under `build/triangle-exchange/roushan.pdf` (SHA-256 `4e9833dc600b49ecb5c594095e7a60209a27867d108ad974c52a1149295721ba`). Extract the native raster on PDF page 11. The extractor verifies the decoded RGB checksum before reading either series.

```sh
pdfimages -f 11 -l 11 -png build/triangle-exchange/roushan.pdf build/triangle-exchange/ripples
python3 -m gravity.quantum_exchange.triangle.full_controller.extract build/triangle-exchange/ripples-000.png > build/triangle-exchange/bright.csv
python3 -m gravity.quantum_exchange.triangle.full_controller.extract --fit build/triangle-exchange/ripples-000.png > build/triangle-exchange/dark.csv
```
