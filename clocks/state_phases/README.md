# From a finite state update to a clock reading

The [five-page paper](Hajduch_State_Phases.pdf) resolves how a clock phase is selected in a finite, coherent matter–field model. The proposed rule updates a physical state. A local probe couples states or excites field modes, and the readout records the resulting phase over an interval delimited by local comparison events. A clock running at twice a readout frequency and an electronic stage that doubles a signal have different physical roles. Both can be treated using the same state and readout rule.

## What is derived

- A unitary update U with eigenphases φₐ gives a probe correlation ∑ᵦ|Dᵦₐ|² exp[−in(φᵦ−φₐ)] for a system prepared in state a. This follows by expanding ⟨a|(U†)ⁿD†UⁿD|a⟩. Energy origins and changes of basis cancel. For a tensor-product update and a local probe, the degrees of freedom of an uncoupled spectator cancel exactly. A varying speed coupled only to the count of these updates gives a zero differential boost coefficient. Phase is unwrapped along the observed branch. A phase modulo a turn alone cannot identify elapsed cycle counts.
- A universal function of an observable gap must preserve sums if every coherent path gives the same phase. On a commensurable grid with all intermediate sums admitted, F(kε) = kF(ε) follows by finite induction. Across arbitrary real gaps, continuity suffices to extend proportionality. The theorem assumes universality of the gap-only response. Material-specific level shifts can satisfy all cycle sums. For the earlier per-gap Cayley prescription a three-level equal-superposition density matrix acquires determinant −12/99937 at one rational test input. Positivity fails even before any comparison with a clock. This example is an algebraic counterexample, not a measured boost.
- An ideal cavity is constructed as a folded delay line. Eliminating its links at a reversible local scatterer gives the mode polynomial zᴸ⁺¹ − hc zᴸ − cz + h. A direct calculation with the full finite update verifies the identical polynomial on each basis vector. In the zero-exchange limit the poles are the round-trip modes and the isolated material pole. This describes how fields select phase. Device-specific mirrors, dielectric response and loss are empirical physical inputs.
- A finite molecular grid has rovibrational level vectors and dipole matrix elements. Measuring a weak-probe transition gives a phase difference between levels coupled by that dipole. The code independently computes a two-site, two-manifold correlation by evolving the dipole on the separation grid and by summing over spectral lines. It verifies the equality after a common phase shift. These small matrices check the identity. Actual iodine frequencies, potentials and linewidths are not calculated from first principles in this work.
- At fixed setting an explicit completion uses Uᵖ in a local block of d opportunities, giving common delivered fraction p/d. All unwrapped phases share this factor. Products of finite unitaries remain finite, and the rational complex scattering example preserves norm exactly. If desired, an arbitrary finite list of eigenphases in turns can be represented to resolution 1/M relative to one chosen reference level. Nearest-grid rounding errors of two level phases give at most 1/M turn per gap per update and n/M after n updates. M ≥ n/ε suffices for ε turns. Combining differences of the same rounded levels preserves closure exactly. M is an arithmetic resolution choice.

## Material coefficients an underlying theory must supply

For a nondegenerate stationary level of H(ξ), differentiate H|a⟩ = Eₐ|a⟩ to obtain dEₐ/dξ = ⟨a|∂H/∂ξ|a⟩. At small perturbations, the fractional sensitivity of a positive gap is therefore

    d ln ν_ba / dξ = (⟨b|∂H/∂ξ|b⟩ − ⟨a|∂H/∂ξ|a⟩) / (E_b−E_a).

For a lossless cavity discretized at fixed coordinates with stiffness K, metric M and mode vector e satisfying Ke = ω²Me, the corresponding expression is

    d ln ω / dξ = e†(∂K/∂ξ − ω² ∂M/∂ξ)e / (2ω² e†Me).

The cavity expression assumes a simple nondispersive eigenproblem. Dispersion can be incorporated by adding material degrees of freedom. Within a degenerate subspace one first diagonalizes the projected perturbation. These formulas make explicit which *physical* derivative is needed. Static spectra by themselves do not specify it. For example adding an arbitrary local upper-manifold perturbation that vanishes at the calibration setting leaves every baseline frequency unchanged but alters its subsequent beat response. Both the common-count law and this family preserve state-phase closure.

The Paris hydrogen maser provides a selective test because the leading ground-state spin gap equals its hyperfine interaction strength J. If J receives an extra factor 1+λ(q−1) while the sapphire response is common, the normalized ratio is 1/[1+λ(q−1)] and P = λ/[2(1−u₀)]. The full extra factor λ = 1 is incompatible with the measured speed coefficient. Nothing in the spin Hamiltonian alone requires this extra boost dependence. The [computed Gaussian interval for λ](hydrogen_selective.csv) uses the published combined coefficient and a separate row for a coherent readout normalized to 12 GHz. These correlated conventions describe the same experiment. The [iodine result](iodine_band.csv) instead assumes only an extra upper-band offset, a stable doubled-laser transfer phase and a common cavity response. It gives a bound on the differential slope, with the GHz conversion using a nominal 564 THz carrier. The hypotheses were considered with the measurements already known. [Hydrogen ground-state spin transition](https://doi.org/10.1103/PhysRev.138.A972) · [Tobar et al., Eq. 8](https://arxiv.org/pdf/0912.2803) · [Braxmaier et al., optical readout](https://doi.org/10.1103/PhysRevLett.88.010401)

## Water measurement and numerical checks

Tóbiás et al. reported frequency-comb-referenced, cavity-enhanced saturation spectroscopy of water. The published line uncertainties include statistical and systematic contributions. The authors extrapolated line centers to zero pressure. They used network closure during assignment and validation, and supplemented their measurements with selected literature results. Our analysis uses every row of the two experimental tables. It excludes calculated lines, effective Hamiltonian predictions, and virtual ortho–para transitions. [Paper and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7136255/) · [Original source-data archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC7136255.1/41467_2020_15430_MOESM3_ESM.rar)

| File | Content |
| --- | --- |
| [sd1.txt](sd1.txt), [sd2.txt](sd2.txt) | Original unmodified Source Data 1 and 2. Central frequency and quoted uncertainty in kHz, six quantum labels for the upper and lower levels, line ID. The first source also has a measurement-role column. |
| [water_network.csv](water_network.csv) | Number of measured lines, connected components, labeled levels, independent loop constraints and their joint chi-square. The subsets are nested. |
| [water_cycles.csv](water_cycles.csv) | Every signed loop built in source order, the sum of its measured frequencies and outward bounds on its conditional standard error. ID signs reproduce each sum. |
| [hydrogen_selective.csv](hydrogen_selective.csv), [iodine_band.csv](iodine_band.csv) | Calculations using the [Paris estimates](../process_rates/tobar_boost.csv) and [optical and apparatus inputs](../phase_updates/inputs.csv). |

An edge extending the spanning forest fixes a reference path. For any additional edge, the tree path minus the new measurement forms a cycle. If B is the resulting full-row-rank matrix and V the diagonal matrix of squared line errors, the exact statistic is (Bν)ᵀ(BVBᵀ)⁻¹(Bν). Shared edges correlate different cycles even when original line errors are independent. The 184 edges have 160 vertices in two connected components and hence 26 independent cycles. The primary tables do not specify a full error covariance between measured lines. A common-mode or within-run uncertainty can change the statistical interpretation. The low chi-square and the source's use of closure in data validation preclude treating this as an independent detection of a new law. The calculated closures contain no information on how they vary with velocity.

**Reproduce** from the project root with `python3 -m clocks.state_phases.hajduch_state_phases --output build/hajduch-state-results`. The fixed-size rational linear solve, finite tree searches and finite recurrences terminate. Covariance diagonal square roots are enclosed using integer square roots. The finite cavity and molecular checks use rational complex arithmetic. The [paper source](paper.typ) builds with `typst compile --root . clocks/state_phases/paper.typ clocks/state_phases/Hajduch_State_Phases.pdf`. Its optional [loop diagram](water_loop.svg) is regenerated with `python3 -m clocks.state_phases.draw` using Matplotlib. The original archive and its two reproduced members have SHA-256 hashes listed below.

```text
dd91f110f32f3f2c87424afc380e6829fa6d793a62bec558c2b1b228caa27b37  41467_2020_15430_MOESM3_ESM.rar
1f8790d0142bd1ffde3308f9a0f6f620574b1f66d6cb28fb7749f682624bcf38  sd1.txt
c0dcc2c1973c89a3a57ad03ba96c8f3d0116811c4b79e167c1a58bf5db4e563c  sd2.txt
```

Source Data 1–2 are by Roland Tóbiás and colleagues, distributed with the 2020 publication under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/). The CSV analyses and illustration are project derivatives.

## Status of the previous bound

The [8.8-attosecond result](../phase_updates/README.md) remains a conditional calculation for its two designated carriers. A universal independent application of the gate to every gap is mathematically inconsistent for a multilevel system. A consistent local state update does not supply an attosecond ceiling from those readings alone. A nonzero Hajduch prediction now requires an independently justified perturbation of matter and field interactions and its propagation through the readout.
