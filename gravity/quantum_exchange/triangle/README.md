# Can a local energy budget tell an excitation where to go?

Three superconducting qubits form the smallest loop where direction of transfer distinguishes preparations with identical local energies. A finite model with one real exchange amplitude predicts the measured reversal by keeping track of the relative phase of two energy supplies. The same interaction gives an exact energy balance and restricts its possible gravitational weight. The circuit experiment tests the transport prediction. Its readout contains no measurement of the gravitational field. [Illustrated paper, pages 8–9](../Hajduch_Exchange_and_Gravity.pdf) · [Published experiment](https://doi.org/10.1038/nphys3930) · [Six signed comparisons](comparison.csv)

## One physical move

Place one excitation on site 1, 2 or 3 of a compact apparatus at rest. Sites 1 and 2 have the same transition energy. Site 3 costs an additional ε = h × 35 MHz, using the experimental frequency difference. Two local energy supplies A and B each have a finite ladder of states with spacing ε in joules. A serves bond 2–3, B serves bond 1–3. The remaining bond connects sites 1 and 2 directly. The observable is the difference in local detection probabilities D = P₃−P₂ after a specified number of cycles of the laboratory reference following preparation on site 1. Its sign identifies the more populated destination. Effective time τ in seconds stands for those calibrated cycles.

The full interaction can be specified by one real site flip multiplied by one real register displacement. A constant matrix element between adjacent interior levels follows if the move is invariant under shifting the register labels. Hermiticity fixes the reverse amplitude. Equal coupling of the raising and lowering displacements is an additional physical symmetry of the chosen interaction. The matched strength of the direct link comes from the apparatus setting. These assumptions select a move law from the many dynamics consistent with scalar energy conservation.

Let H₀ = ε(mₐ+mᵦ+1₍site 3₎), omitting the common rest energy. For a resonant move that raises the site energy, lower the adjacent register by one. Reverse the move with the same real amplitude J in joules. The direct link leaves both registers alone. Call the sum of these moves and their reverses Vᵣ. At ladder endpoints, allow only transitions between existing states. Each move preserves H₀. With H = H₀+Vᵣ, the interaction energy is conserved separately. In a sector with bare energy Mε, **the registers lose exactly εP₃ in mean energy from a preparation on site 1**. The local excitation gains it. This accounting includes the fact that hopping between detuned sites in the actual experiment needs energy from the controls.

The working matter principle assigns energy 2J Re(ψᵧ*ψₓ) to each allowed pair of configurations x,y. Adding the energies and using the quantum phase action gives iℏ dψ/dτ = Hψ. The oriented probability current into y from x is (2J/ℏ) Im(ψᵧ*ψₓ), in inverse seconds, with equal and opposite current at the other end. Multiplication by ε gives the corresponding resonant register power when that move changes the register. This presumes complex coherent amplitudes, the canonical phase action, the local move graph, and equal unit-shift matrix elements away from ladder ends. A harmonic pump would instead have square-root occupation factors. Equal amplitudes are a model for a phase reference, not a microscopic derivation of a transmon or its modulation circuit.

## Where direction comes from

Fix M = 2n. The joint configurations in this sector form a single open path in the order

    (2,m), (1,m), (3,m), (2,m+1), (1,m+1), …

Here m counts quanta in A. B contains M−m on sites 1 and 2 or M−m−1 on site 3. Both registers range from zero to M. Dropping the last unavailable site 3 leaves 6n+2 configurations. Every edge has the same real amplitude J. There is no handed coefficient in this Hamiltonian.

Prepare the excitation on site 1. Give the registers joint amplitudes proportional to wₘ exp(i m Φ), where wₘ = min(m,2n−m) for 1 ≤ m < 2n. Their total stored energy is exactly Mε. Each individual register has the same reduced density matrix for every Φ. The preparations +Φ and −Φ are complex conjugates. The real symmetric Hamiltonian therefore gives even the same full energy distribution for them. The physical difference appears in a joint comparison of the two supply paths,

    W = Sᵦ⁺ Sₐ⁻,       ⟨W⟩ = [1−3/(2n²+1)] exp(iΦ).

The S operators shift the adjacent register by one with unit matrix element. The formula follows by summing adjacent products of the triangular weights. In particular Σw² = n(2n²+1)/3, and Σ(wₘ−wₘ₋₁)² = 2n including the ends. Let x = Jτ/ℏ. Expanding the two destination amplitudes through x² gives

    P₃−P₂ = 2 x³ Im⟨W⟩ + O(x⁴).

The direct hop and the route through the third site interfere. Reversing Φ changes which destination is preferred. Losing the relative phase removes the cubic directional signal while leaving all individual energy populations intact. Rephasing a site changes the phases assigned to its two neighboring hops and preserves the loop phase. A single common clock multiplier also cancels from a comparison with a co-located reference. An account that records only the local scalar budgets at preparation is therefore missing physical information for this experiment. The finite circuit can store that information in its initial state with the same exchange law in both directions. The extended quantum registers are a candidate representation of the controls. The data do not establish that the experiment prepared these specific register states.

## Which gravitational law follows?

For an autonomous compact system one can couple the same energy to a uniform weak lapse N = 1+Φgrav/c². The coordinate-time phase action then contains −N⟨H⟩. Varying the state gives the local exchange generator, and varying N gives the integrated source energy Q = ⟨H⟩. With a reciprocal Newtonian field, changes of this energy correspond to changes in mass ΔE/c². Universal coupling to proper time is an assumption of this construction. The earlier physical-capacitor study used a different way to restrict that assumption. [Component derivation](../coupler/README.md)

There is an obstruction to inferring the source from **resonant** exchanges. Because [H₀,Vᵣ] = 0, every Q = H₀+bVᵣ is conserved, with any dimensionless b. These are equally local source candidates even when the ordinary stored-energy scale is fixed. They give exactly the same field-free circuit observations. The projected dynamics alone cannot determine b.

One can go further using the actual algebra of a real two-way interaction. On a detuned link let the matter transition and its reverse couple to the register displacement S⁺+S⁻. Their product contains both the resonant moves and terms that raise **both** site and register or lower both. Call the latter V꜀. They change H₀ by ±2ε. This restores the two partners with the same J before the rotating-wave approximation, without choosing another coupling strength. Let H = H₀+Vᵣ+V꜀ and try a weak source Q = aH₀+bVᵣ+dV꜀ with constant weights. For a closed system conserve Q in every preparation. Then

    [H,Q] = (d−a)[H₀,V꜀] + (d−b)[Vᵣ,V꜀].

Two matrix elements suffice. Configurations below are (site,mₐ,mᵦ), with each register able to reach 2.

| Initial → final | [H₀,V꜀] / (εJ) | [Vᵣ,V꜀] / J² |
| --- | ---: | ---: |
| (2,1,1) → (3,2,1) | 2 | 0 |
| (1,1,1) → (3,2,1) | 0 | −1 |

The first is a direct off-resonant move. The second has a unique two-step contribution via site 2. It follows that **a = b = d**. Once the ordinary normalization is specified, a separate gravitational coefficient for exchange is redundant *in this three-coefficient class*. This requires a conserved source, the full two-way interaction, and the stated class of responses. A general operator-valued source, stress in a spatially varying field, the strength of gravity and the value of J remain open. The full H conserves total energy. The simple register identity in the first section belongs to its resonant reduction, where H₀ is separately conserved.

## Published comparison

Roushan and colleagues prepared one excitation on qubit 1, controlled the relative phases of the couplers and measured occupations of all three qubits. We use the nominal g₀/(2π) = 4 MHz and their equal effective hopping J = ℏg₀/2, hence J/h = 2 MHz. The supplemental 4.1 MHz fit uses circulation data and was excluded from the prediction. For the two detuned links, multiplying a real cosine modulation by the site-transition phase and averaging leaves one half-amplitude complex hopping term. The unmodulated resonant link takes the matched effective hopping of their Eq. 2. Its factor is an apparatus input. Orient the forward loop as 1→2→3→1 and define its product phase Φ. Positive Φ produces a preference for site 3 at the first hop in this convention. [Original paper and Fig. 2](https://doi.org/10.1038/nphys3930) · [Authors’ manuscript with supplement](https://arxiv.org/pdf/1606.00077)

An ideal ring with Φ = ±π/2 reaches its first two destinations at about 96 and 192 ns. We sample the neighboring labeled time scale at 100 and 200 ns for **all three** applied phase settings. The standard reference uses all three Fourier eigenmodes with energies 2J cos(Φ/3−2πk/3), k = 0,1,2. The finite prediction evolves the 770 joint configurations at n = 128 with real hops. This width was chosen for a well-defined phase reference; the physical register width was never measured. Neither calculation fits a direction, visibility, time offset or rate to these six points. Both use the resonant reduction. The authors discuss counter-rotating corrections in their full driven calculation. Their rotating-frame energies cannot be used as absolute gravitational energies of the apparatus. [Supplement, Fig. S3](https://arxiv.org/pdf/1606.00077)

| Applied phase | Interval (ns) | Measured D | Finite D | Standard D |
| --- | ---: | ---: | ---: | ---: |
| +π/2 | 100 | +0.865 | +0.993 | +0.993 |
| +π/2 | 200 | −0.784 | −0.974 | −0.974 |
| 0 | 100 | −0.065 | ≈0 | 0 |
| 0 | 200 | −0.096 | ≈0 | 0 |
| −π/2 | 100 | −0.818 | −0.993 | −0.993 |
| −π/2 | 200 | +0.854 | +0.974 | +0.974 |

Both calculations get the four nonzero-phase directions right and overpredict the size of every one of those contrasts. The RMS contrast errors over all six points are 0.136 for each. Any prediction insensitive to the phase setting must use one value at each time. Choosing even the best such values *after seeing the data* gives an RMS floor of 0.680. The simulator verdict tests direction and improvement over that floor. It makes no claim to fit individual probabilities within experimental precision.

The CSV contains graphical readings of Fig. 2c, not independent shot records. The reduction uses the median red and green vertical coordinates in a three-pixel column around each time. The colored stroke extrema, two pixels of allowance on their difference and axis scale variation give the reported graphical reading ranges. Both zero-phase ranges include zero. Individual statistical uncertainties and covariance are unavailable here. The short time window, ideal resonance, finite reference preparation, fast oscillatory terms, and readout errors limit what can be inferred about the discrepancy. None was fitted away. [Figure readings and ranges](figure2.csv) · [Signed errors](comparison.csv)

## Finite errors and reproduction

In the path basis the adjacency matrix A has norm at most 2. Integer Horner evaluation of the degree-36 Taylor polynomial for exp(−ixA) has state-norm error at most η = (2|x|)³⁷/37! by the integral remainder for a unitary exponential. A norm-one observable, including D, has expectation error at most η(2+η). Argument rounding contributes at most 4|δx| to D. At the two selected times the combined numerical bound is below 7 × 10⁻¹³. This controls time evolution for the stated finite states. It does not bound apparatus error.

There is also a control on the phase-reference idealization. Embed the ideal site basis with the same register packet χ on sites 1 and 2, and with Sᵦ⁻χ on site 3. The boundary amplitudes vanish, so this is an isometry. The 1–2 and 1–3 bonds intertwine exactly. The 2–3 mismatch, in units of J, has norm at most √[6/(2n²+1)] from the overlap above. Its two nonzero columns land on different sites. Integrating the difference of evolutions bounds the absolute contrast difference from the ideal three-mode calculation by 2|x|√[6/(2n²+1)]. This tends to zero for a sharpening phase reference. A physical value for n would require information about the controls. The largest actual finite–standard difference here is about 0.00040.

From the project root, run

```sh
python3 -S -m unittest simulator.test_triangle_registers
python3 -S -m simulator check --case triangle-circulation --table
python3 -S -m gravity.quantum_exchange.triangle.report
python3 -S -m unittest discover -s simulator -t .
python3 -S -m unittest -v simulator.measurement_tests
```

The report regenerates the signed comparison and plotted contrasts. To reproduce the figure reduction, download the linked arXiv v3 PDF (SHA-256 `4e9833dc600b49ecb5c594095e7a60209a27867d108ad974c52a1149295721ba`) as `build/triangle-exchange/roushan.pdf`. The extractor verifies the decoded source pixels. It requires Pillow and Poppler only for this optional step.

```sh
pdfimages -f 2 -l 2 -png build/triangle-exchange/roushan.pdf build/triangle-exchange/fig
python3 gravity/quantum_exchange/triangle/extract.py build/triangle-exchange/fig-002.png
```

## Simplicity verdict

One real local move plus a relative preparation phase accounts for the direction change. Closing the energy ledger exposes why a gravity coefficient survives the resonant approximation and how the complete two-way coupling can remove it. Standard theory uses the same interference and physical coupling mechanism. This calculation establishes no reduction in physical inputs compared with standard theory for the same observables. It does establish what a proposed scalar computational budget must be supplemented with, or be able to derive. The full-controller study now carries out the two-way evolution for both the original packet and a trigger-locked preparation. Conservation along one circulating history fixes the three relative source weights. The Fig. S3 ripple readings leave the common trigger phase unresolved. [Derivation, energy balances and measured waveform comparison](full_controller/README.md) The [finite trigger study](trigger/README.md) adds a local phase comparison and asks when a physical switch can start this circulation.

The [square-root oscillator study](oscillator/README.md) tests whether the flat supply shift follows from the cavity exchange law. Its finite-time bound includes spreading. The broad locked preparation loses the persistent oscillations in a separate single-link measurement.
