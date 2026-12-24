# What must a place remember when energy can return?

Two preparations can share an excitation equally and carry zero current while their interaction energies have opposite signs. Apply the same local phase change and let the sites exchange again. One preparation sends the excitation to the first site with certainty and the other sends it to the second. A ledger of site energies and instantaneous flow would predict the same future for both.

For an isolated resonant pair the missing information has a compact form. Keep the population difference and one complex coherence relative to the link. Its two real components give the interaction energy and the signed exchange current with the same coupling constant. On a network, even every adjacent pair's complete record can leave a future population undetermined. This is a concrete constraint on the proposed computational dimension, the capacity for internal change. The experiments studied here use laboratory clock cycles and calibrated microwave controls. [Hajduch in plain words](../../../foundations/five_dimensional_model/hajduch_in_plain_words.md) · [Comparison protocol](protocol.md)

## The minimal state depends on what the apparatus can do

Take two resonant configurations A and B with total probability one. Let K = H_BA be the calibrated nonzero link matrix element in joules, and remove a common diagonal energy. Define

    z = P_A − P_B
    x + i y = 2 (K/|K|) ρ_AB
    E_int = |K| x                  dP_B/dt = |K| y / ℏ.

The product Kρ_AB is invariant under a change of phase convention for either basis state. Reversing the direction used to define the link reverses its current. For a known transferred quantum ε, the corresponding power into B is ε dP_B/dt. With only this link acting for a calibrated local interval t, y and z rotate by α = 2|K|t/ℏ, and x stays fixed. A physical phase shift ξ on B acts on x+iy by multiplication by exp(−iξ). The two controls thereby specify the complete update. Positivity is the ball x²+y²+z² ≤ 1. The simulator's +i transfer convention corresponds to a negative real K. [Finite rational rotations](pair.py) · [Independent matrix and sign checks](test_model.py)

| Admissible preparations and controls | Information required for the specified readout |
| --- | --- |
| Known localized start, fixed resonant link, populations over time | One accumulated exchange angle, with the rate fixed by the apparatus. |
| Arbitrary input, fixed resonant link, populations at any later interval | Two real numbers, z and y. A population now and after a quarter rotation recover them. |
| Arbitrary normalized mixed input, site phase changes and resonant exchange | Three independent real coordinates. Measuring P_B directly, after a quarter rotation, and after a quarter phase change followed by a quarter rotation recovers z, y and x on repeated preparations. |
| Pure input with the same controls | Two continuous degrees of freedom on the unit sphere. A single phase angle does not specify an arbitrary preparation. |

The third row gives an operational minimum. Any two distinct density matrices differ on at least one of those settings. For a fixed K the states x = ±1, y = z = 0 already have interaction energies separated by 2|K|. A quarter phase change followed by a quarter exchange rotation gives opposite certain destinations. For a channel preserving both populations for every input, each Kraus operator must send |A⟩ and |B⟩ back into their own spans, since their pure projectors are fixed. All Kraus operators are diagonal, so they send ρ_AB to λρ_AB with |λ| ≤ 1. No such universal physical channel erases just x while preserving y. Omitting x from a fixed-link population calculation has a narrower domain.

## When two-site information stops being sufficient

Take three sites in a line with equal real nearest-neighbor matrix elements J. The states (|1⟩ ± |3⟩)/√2 give identical populations, zero coherence on both links, zero current, and zero mean interaction energy. The symmetric combination couples to the middle site with matrix element √2 J. The antisymmetric combination is dark. At t = πℏ/(2√2 |J|) their middle-site probabilities are **one and zero**. The distinction is the phase between two histories that can still arrive at the same place. It is present even on an open line with no magnetic flux. [Independent three-site propagation](test_model.py)

The general reason appears in iℏ dρᵢⱼ/dt = Σₖ(Hᵢₖρₖⱼ − ρᵢₖHₖⱼ). A local Hamiltonian can make a nearest-neighbor coherence depend on a more distant one. For any specified measurement programme, propagate each allowed detector operator backwards through the allowed controls. Two initial states are indistinguishable exactly when their difference is orthogonal, under the trace, to the span of these operators. Selective swaps and site phase rotations on a connected graph allow arbitrary pairs to be brought together and both quadratures measured. The unrestricted single-excitation problem then resolves the whole density matrix. A passing pulse with fresh outgoing intervals, a returning cavity excitation, and a finite-duration loop offer different opportunities for histories to meet. [Passing-pulse study](../drive_energy/pulse_mode/README.md) · [Returning-cavity study](../cavity_memory/README.md)

## Tests at the original calibrations

Each error is a root mean square in that row's original unit. All three experiments use local preparation, timed evolution, and qubit readout. Each keeps its own coupling, preparation and detector. Dense samples of a plotted trace share experimental data.

| Observable | Scored readings | Reduced rule | Full finite rule | Conventional reference | Phase-erasure control |
| --- | ---: | ---: | ---: | ---: | ---: |
| Valadares interleaved excited fraction | 25 | 0.02394 | 0.02394 | 0.02394 | 0.13135 |
| Valadares forward excited fraction | 25 | 0.02763 | 0.02763 | 0.02763 | 0.18655 |
| Sillanpää receiver frequency (MHz) | 14 | 2.841 | 2.841 | 2.841 | Flat fringe, frequency unresolved |
| Sillanpää later displayed signal (offset ordinate) | 499 | 0.03060 | 0.03060 | 0.03060 | 0.03233 |
| Roushan destination contrast, occupation separations through 5 | 6 | 0.13577 | 0.13577 | 0.13596 | 0.68012 |

**Returning excitation.** The Valadares analysis reuses the original disjoint calibration and test shot blocks and the fixed 1.5 µs envelope. The forward split calibrates at 4–196 ns and forecasts at 204–396 ns. The two splits reuse one acquisition. Erasure at 200 ns preserves the populations. Its larger error shows that the signed exchange phase still affects the returning excitation. The reduced and full predictions differ by at most 1.51 × 10⁻¹⁰ on both splits. [Published acquisition and reduction](../detuning/README.md) · [Valadares et al.](https://doi.org/10.1038/s41467-024-50201-7)

**Transported phase.** The relevant coherence in the Sillanpää receiver is between vacuum and one excitation. Two ideal transfers multiply the occupied branch by i² while the vacuum remains in place. Under the chosen analyzer convention the receiver then reads (1−cos θ)/2. Erasure gives 1/2 at every delay. Rotating the analyzer by π interchanges the high and low populations while preserving every extracted frequency. The 14 markers constrain phase advance, leaving a constant phase offset undetermined. For the four vertically displaced traces, the offset and sine/cosine coefficients come from delays ≤60 ns with the previous early-fit decay. The phase-sensitive prediction has the lower pooled error and wins on two of the four individual traces. Arbitrary display offsets and fitted quadratures preclude absolute phase inference here. [Analyzer reversal](results/ramsey_phase_check.csv) · [Extraction, offsets and per-trace scores](../phase_current/README.md) · [Sillanpää et al.](https://doi.org/10.1038/nature06124)

**Three-site loop.** The original 770-configuration calculation uses a sealed, fixed-total pair of supplies, a triangular initial packet with n = 128, and the published nominal hopping J/h = 2 MHz. The detector is D = P₃−P₂ for an excitation prepared on site 1. The reduced sum retains initial register occupations separated by at most five quanta. Its maximum error relative to the full calculation is below 4.87 × 10⁻⁷ for every phase and duration through 200 ns. At +π/2 and 200 ns, both give −0.974 against the measured −0.784. Both overpredict all four nonzero-flux magnitudes. A real phase-randomization channel that removes distant correlations must also attenuate some nearby coherences. In the specified family of globally band-limited phase distributions, the sharp cutoff for 0.001 accuracy is 145. Neither number estimates the physical size of the experimental controller. [Derivation, lower bounds and boundary conditions](register_bound.md) · [Measurements and graphic intervals](../../../gravity/quantum_exchange/triangle/figure2.csv)

## The interaction energy in the same hardware

Roushan and colleagues prepared one-excitation W and W-like states by exciting one qubit, opening equal couplings for 40 ns, and applying local phase rotations. They performed full three-qubit state tomography. For each prepared branch they evaluated Tr(ρ H_eff) with the assumed rotating-frame Hamiltonian. Each ideal branch has equal site probabilities and a link coherence of magnitude 1/3. Summing the real parts of the three link products gives E/J = 2 cos[(Φ+2πm)/3] for m = 0, +1, −1, where J is the effective link in the dimensionless plot convention. A model that physically dephases the qubit states in the site basis gives zero for all three interaction energies. The observable here is reconstructed interaction energy. Its absolute scale and its interpretation inherit the paper's Hamiltonian. [Published experiment](https://doi.org/10.1038/nphys3930) · [Authors’ reconstruction, supplement Fig. S5](https://web.physics.ucsb.edu/~martinisgroup/papers/Roushan2016.pdf)

We read one point per colored branch at the centers of 32 equal flux intervals in arXiv Fig. S4c. The axis shows −1 to +1 and says radians. The group's other copy shows the upper crossings at ±π and the endpoints at ±2π, and describes the crossings explicitly. Thus the numerical coordinates of the first plot are in **turns**. The energy plot is marked S5c in the graphic of the group copy and S5b in its caption. Sorting by energy at each flux and calibrating that second set of axes independently reproduces the curves to RMS 0.0148. The same measurements appear in both versions. [arXiv supplement, p. 12](https://arxiv.org/pdf/1606.00077v3) · [Group copy, p. 13](https://web.physics.ucsb.edu/~martinisgroup/papers/Roushan2016.pdf)

| Reconstruction at fixed branch labels | RMS of 96 curve readings (displayed link units) |
| --- | ---: |
| Retain both quadratures, with flux in turns | 0.06767 |
| Interpret the first graphic's numbers literally as radians | 1.30373 |
| Use half the displayed link strength | 0.65109 |
| Erase all site-basis coherences | 1.35766 |
| Allow any single energy per flux, fitted to its three measured branches | 1.35746 |

The three branch errors are 0.0478, 0.0934 and 0.0522 for black, olive and orange. The half-strength sensitivity matters because the circulation experiment's modulated link has an explicit factor of one half. The tomographic panel alone cannot independently calibrate that dynamical hopping rate. The 96 readings characterize the plotted curves. The publication supplies neither the shot counts underlying these points nor their individual errors. The extraction saves calibrated pixel positions, stroke widths and a one-pixel allowance. The difference between 0.06767 and zero is a descriptive discrepancy, with no sampling p-value assigned. [Digitized measurements](data/energy_curves.csv) · [Every signed comparison](results/energy_predictions.csv) · [Sensitivity by branch](results/energy_scores.csv)

The group copy also overlays gray currents from Tr(ρ I_circ)/6 with colored numerical derivatives of the measured energy. For an ideal branch the displayed signed current is −(2/3) sin[(Φ+2πm)/3]. A fixed grayscale and minimum-stroke rule recovers one unlabelled gray segment in 22 of the 32 sampled columns. Assigning the visible values to the nearest or farthest allowed branch gives pooled RMS 0.107 or 0.940 respectively, compared with 0.408 for zero current. The nearest assignment is selected using the data. Occlusion and missing labels prevent treating 0.107 as a branch-resolved forecast. Both energy and gray current use the same state tomography. [Visible segments](data/visible_current.csv) · [Assignment bounds](results/current_assignments.csv)

![Recovered energy branches with ideal predictions, and a uniform bound on error from dropping more distant supply correlations](results/relative_phase.png)

## What this says about the five-dimensional proposal

One phase-sensitive link rule can generate both the signed flow and the interaction energy for a resonant pair. A separate fitted cost for sharing an excitation is unnecessary in these tests. Coherent amplitudes and their exchange dynamics are inputs from quantum mechanics. Deriving them from the proposed finite process budget would add physical content. The exact three-site counterexample gives a criterion for such a derivation. Whatever a region carries forward must preserve distinctions that a later local interaction can expose.

Gravity leaves a separate ambiguity. In a resonant sector [H₀,V] = 0, so every Q = H₀ + bV is conserved. Preparations with x = ±1 would differ in source mass by 2b|K|/c² *if* Q sources the weak field. All the field-free readouts here are identical for different b. The earlier result fixing equal weights assumes a full two-way interaction including its off-resonant terms, a closed conserved source for every state, and a restricted class of local source operators. A common matter–geometry law still needs independent physical input. [Source derivation](../../../gravity/quantum_exchange/triangle/README.md) · [Foundations audit](../../../foundations/local_dynamics/README.md)

The follow-up asks which properties of a physical mixer suffice to derive this phase rule and whether a minimum over the whole history predicts the observed winding. [Budget derivation and tests of global objectives](../../../foundations/local_dynamics/phase_carrier/README.md)

## Reproduction

From the project root use Python with NumPy, SciPy, Pillow and Matplotlib for the study. The simulator replays use the standard library. The stored curve measurements suffice to reproduce all results. To repeat the extraction, pass both cited primary PDFs to the energy command using `--archive` and `--group`. It checks the source files by SHA-256 and calls Poppler's pdfimages. The two input versions have different page counts.

~~~sh
python3 -m quantum.energy_exchange.shared_phase.study
python3 -m quantum.energy_exchange.shared_phase.energy
python3 -m quantum.energy_exchange.shared_phase.figure
python3 -m unittest quantum.energy_exchange.shared_phase.test_model
python3 -S -m unittest discover -s simulator -t .
python3 -S -m simulator check --json > build/shared-phase/replay-ideal.json
python3 -S -m simulator check --preparation stage-survival --json > build/shared-phase/replay-trial.json
python3 -S -m quantum.energy_exchange.shared_phase.replay
~~~

The full simulator reports a nonzero exit status on its five open cases. Both preparations reproduce each previous case including all pointwise signed residuals and model differences. Eight of 13 cases pass their original criteria in each preparation. The five gaps are the two-photon yield, neutron Ramsey 2021, tungsten-source phase, drive-field energy, and drive-power traces. The additional energy-branch comparison has no inherited pass threshold and is recorded separately. [Original simulator criteria](../../../simulator/README.md) · [Fingerprints of 26 case records](results/simulator_replay.csv) · [Signed predictions](results/predictions.csv) · [Summary scores](results/scores.csv)
