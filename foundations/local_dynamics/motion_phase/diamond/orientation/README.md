# What a spin carries from one pulse to the next

A spin aligned with an axis can point in either direction along it. A description that keeps the axis and forgets its sign assigns both preparations the same alignment. A nitrogen-vacancy centre in diamond gives a way to test what was lost. Six microwave probes predict a signed spin reading of −1.006 for one preparation and +0.967 for the other. The reserved spin-axis readings are −0.975 and +0.990. The forecasts use the measured state after preparation and the known action of the probe. They need no list of preceding pulses. [Pan, Chang, Liu and Fan, Figs. 1–4, arXiv v2](https://arxiv.org/abs/1209.2901v2)

There is a second, more demanding question. If two preparations produce the same state, do all subsequent readings agree? We constructed four such comparisons from disjoint sets of measured preparations within each comparison. Their discrepancies reach 0.224 in projection probability. Even allowing unknown preparations and unknown probes, a single three-level quantum state with fixed linear readout leaves a calculable discrepancy in the displayed table. The experiment reports fitted probabilities and gives no uncertainty for the individual cells. It does not resolve whether the discrepancy came from preparation drift, probe drift, the fluorescence estimator, or another physical variable.

## A closed calculation for one spin

Use units in which the spin matrices have eigenvalues 0 and ±1. The orientation is the vector sᵢ = ⟨Sᵢ⟩. The alignment is the symmetric tensor Qᵢⱼ = ⟨(SᵢSⱼ + SⱼSᵢ)/2⟩ − 2δᵢⱼ/3. Its trace vanishes. In the Cartesian spin basis (Sᵢ)ⱼₖ = −i εᵢⱼₖ. Multiplying these matrices gives

    ρⱼₖ = δⱼₖ/3 − Qⱼₖ − (i/2) Σᵢ εᵢⱼₖ sᵢ .

This is a one-to-one representation of the positive unit-trace spin state. The eight coordinates have to satisfy positivity together. For a rank-one probe with moments t and T the probability is 1/3 + s·t/2 + Σᵢⱼ Qᵢⱼ Tᵢⱼ. For a closed spin subject to a specified local Hamiltonian, each finite pulse acts by ρ → UρU†. For example, write ρ = A+iB and H/ħ = K+iL with real symmetric A,K and antisymmetric B,L. The commutator gives dA/dt = [K,B]+[L,A] and dB/dt = [L,B]−[K,A]. This shows where orientation can turn into alignment. A known quantum channel also acts directly on this state. Correlations with an uncontrolled neighbour can require a larger present joint state to predict what the neighbour will do next. [Earlier diamond model with a resolved nitrogen spin](../README.md)

A finite example makes the distinction measurable in principle. Prepare either spin eigenstate |±x⟩, represented by (eᵧ ± i e𝓏)/√2. Both have the same Q, the same initial probability 1/2 for the bright state e𝓏, and identical energy populations during a wait with H/ħ = δ S𝓏². Let the signed wait phase be φ and then rotate about x by θ. The bright probabilities are (1 ∓ sin(2θ) sinφ)/2. At φ = π/2 and θ = π/4 they are exactly 0 and 1. This follows by adding the two final amplitudes, and the quarter cycle is executable using rational arithmetic. Reversing δ exchanges the predictions while preserving the spectral width, the operator norm and the initial energy variance. A budget specifying one of these magnitudes still needs a law relating the local control to the signed generator. The Pan experiment below used a different probe and had Zeeman-split levels. Its two basis preparations had different energies. [Exact finite calculation](present.py)

This closes state → specified pulse → probability for an isolated spin under the quantum interaction. Hajduch can use this rule for a structured computational state. An independent derivation of the interaction, its sign from the controls, or a more economical predictive law would be a further result.

## The measured spin-axis test

Pan and colleagues used a magnetic field of about 500 G and optically prepared the electron in m = 0. Figure 3c specifies Z1 as the no-microwave preparation, Z2 as a π pulse on MW1, and Z3 as a π pulse on MW2. Figure 1c identifies those frequencies as 1480.6 MHz (0 ↔ −1) and 4259.3 MHz (0 ↔ +1). We therefore use the coordinate order (0,−1,+1). Some coordinate and sign labels differ between the text and captions. The pulse table fixes the physical basis and Fig. 2c fixes the 13 rays. As a check the squared overlaps reproduce all 169 cells in the theory panel to the stated display precision.

Let Yᵢ⁺ and Yᵢ⁻ project onto the sum and difference of the two basis states other than Zᵢ. Their projectors sum to I−Zᵢ. The six measured Y probabilities thus predict ⟨S𝓏⟩ = P(Z3)−P(Z2) while reserving every Z probe. Both signs use exactly the same probe definitions.

| Preparation | Observed spin | From six probes | With physical population fit |
| --- | ---: | ---: | ---: |
| MW1, m = −1 | −0.9745 | −1.0059 | −0.9843 |
| MW2, m = +1 | +0.9902 | +0.9667 | +0.9627 |

The unrestricted linear forecast has RMS error 0.0277. Even a common prediction chosen after seeing both targets has RMS error at least 0.9824. One linear estimate falls outside the physical interval. The last column fits only the three calibration plane sums by least squares with nonnegative populations summing to one. The assignment of opposite signs survives. For this test one signed component suffices. Eight local coordinates describe a general mixed spin-1 state.

A second holdout uses all 13 preparations. Reserve every H probe (four equal-magnitude three-component superpositions from Fig. 2c). For H with component signs hⱼ, predict P(H) = 1/3 + Σ_{j<k} hⱼhₖ [P(Yᵢ⁺)−P(Yᵢ⁻)]/3, summing once over pairs j < k with i the remaining index. The reconstructed real coherences give RMS error **0.0747** over 52 readings. Discarding coherence predicts 1/3 and gives **0.2971**. The ideal preparation pulses already give **0.0702**. The six measured calibrations recover considerable phase information, but they do not improve on the nominal pulses in this holdout.

## Different routes to the same nominal state

An equal mixture of the two Y states in a plane has exactly the density matrix of an equal mixture of its two Z states. Independently of that identity, the four H projectors average to I/3, as do the three Z projectors. For each probe we subtract the two means of separately published preparation records. This implements the prediction for a classical random choice with fixed weights. The authors did not run a separate randomised mixture sequence. Different rows in the table below reuse measurements.

| First route minus second | RMS across 13 probes | Largest signed difference and probe | Outside display allowance | Four H probes, RMS if equal | Four H probes, RMS after estimating the state difference from Y |
| --- | ---: | --- | ---: | ---: | ---: |
| Y1 pair minus Z2,Z3 | 0.0952 | −0.1657 at Y2+ | 11 | 0.0456 | 0.0284 |
| Y2 pair minus Z1,Z3 | 0.0835 | −0.2235 at Y1+ | 9 | 0.0552 | 0.0791 |
| Y3 pair minus Z1,Z2 | 0.0545 | −0.1284 at Y2+ | 8 | 0.0595 | 0.0761 |
| Four H minus three Z | 0.0486 | −0.1322 at H1 | 8 | 0.0678 | 0.0800 |

![Measured and predicted spin signs beside the signed discrepancies of all four mixture comparisons](orientation.png)

Attributing the difference to an imperfectly prepared real state improves the held-out H forecasts for one of the four comparisons. A second check works even for arbitrary complex preparations. Ideal Z probe probabilities must sum to 1. Ideal H probe probabilities must sum to 4/3. Six and eleven of the thirteen respective sums miss those identities at display precision. Changing only the prepared density matrix cannot repair them with ideal probes.

### How much can unknown probes absorb?

Allow each preparation its own arbitrary density matrix and each probe its own arbitrary detection effect, held fixed across preparations. The 13 × 13 probability table then factorises as Mᵢⱼ = Tr(ρᵢ Eⱼ). The real vector space of real symmetric three-by-three matrices has dimension six, and the space of complex Hermitian matrices has real dimension nine. These bound the rank of M. Finite checks on the measured table give the following **lower bounds** on RMS error per cell for any such factorisation. Enforcing positivity can only strengthen the bounds.

| Preparation and readout model | Largest allowed rank | Minimum RMS discrepancy, at least |
| --- | ---: | ---: |
| Real three-level states and effects | 6 | 0.033616 |
| General complex three-level states and effects | 9 | 0.012512 |

The squared Frobenius distance to rank r is at least the sum of the squares of singular values beyond r. Dividing by 169 gives squared RMS. For each claimed singular-value floor b, symmetric elimination of MᵀM−b²I counts its positive eigenvalues in exact rational arithmetic. This certifies the bound directly for the supplied numbers. A uniform per-cell display allowance of 0.00785 falls below both floors. The certificate concerns the published estimators. Their measurement uncertainty could be larger. A preparation-dependent readout, for example through drift or biased nonlinear estimation, lies outside the factorisation. [Finite rank certificate](rank.py)

Even perfect agreement of the 13 real probes would leave three imaginary coherences undetermined in the Zeeman basis. For example I/3 ± (i/3)(|1⟩⟨2|−|2⟩⟨1|), with 1 and 2 denoting coordinate indices here, both have eigenvalues 0, 1/3, 2/3. Every real projector gives the same answer for both. One circular probe on these two coordinates distinguishes them by 2/3. To test equality of the complete present state, phase-sensitive probes on all three pairs and independently calibrated readout would resolve this ambiguity.

## A test that would close the preparation loop

Two routes can be close without being identical. How different could a later reading possibly be because of the remaining mismatch? This question gives us a pass criterion before seeing the target. For a three-level spin, take one population basis and two phase settings per pair of levels. The balanced projections onto (|j⟩ ± |k⟩)/√2 give the real coherence from half the difference of the two outcomes. Replacing |k⟩ by i|k⟩ gives the imaginary coherence up to the recorded phase convention. Seven basis settings thus cover the whole state. Interleave the routes, calibrate the three-outcome detector independently, propagate its uncertainty, and reserve an identical subsequent pulse and readout for both routes. A diamond spin-1 experiment has already demonstrated three-outcome readout with 87.80% average fidelity. Per-outcome calibration would be needed for this comparison. [Guo et al., Physical Review Letters (2024)](https://doi.org/10.1103/PhysRevLett.132.060601)

Let dᵢ bound each absolute population mismatch and rⱼₖ, uⱼₖ the absolute real and imaginary coherence mismatches, with simultaneous coverage. Under a common subsequent quantum channel, the difference of any one outcome probability is at most B, where

    B² = min(1, (2/3)[Σᵢ dᵢ² + 2 Σ_{j<k}(rⱼₖ²+uⱼₖ²)]).

To see this, the traceless difference of two three-level states has eigenvalues of one sign whose sum in magnitude equals the magnitude of the sum on the other side. One side has just one nonzero eigenvalue. Write its magnitude as D, the trace distance. The remaining two squares sum to at least D²/2. Hence D² ≤ (2/3)‖Δρ‖²_F. Every common channel followed by a detection effect defines an initial effect between zero and identity, whose probability difference is bounded by D. The coefficient is attained for a difference proportional to diag(1,1,−2). If all nine mismatch bounds were 0.01, any future probability difference would be at most 0.03163, conditional on the same subsequent apparatus. A separately reserved contrast whose uncertainty interval lies beyond this bound would falsify that spin-and-common-apparatus description at the stated joint coverage. The existing Pan table lacks the three phase settings needed to apply this test. [Exact bound](present.py)

A subsequent molecular experiment probes the missing phases with two different refocusing sequences. Positivity gives a sharp range for each withheld coherence. One preparation fails the stronger requirement that every echo from both sequences fit one state within repeat uncertainty. [Phase forecasts and the population-cycle test](../../molecular_qutrit/README.md)

## Measurement and reproduction

Figure 4a is the experimental table. Each reported probability comes from fits to two 24-point Rabi curves with a million repetitions per point, followed by the nonlinear combination P₁P₂/(P₁+P₂−P₁P₂). The authors updated their pulse-duration calibration every two hours. They provide no per-cell uncertainty or covariance in this record. The quoted number of repetitions cannot be used as a binomial sample size for the fitted table.

The extractor reads pixel centres from the original embedded rasters of Fig. 4, accounting for the inverted vertical placement. Black, blue and white correspond to probabilities zero, one half and one. The CSV retains RGB, exact decoded fractions, the theory panel, and the 26 duplicate bar heights from Fig. 4c. An allowance of 4/510 per heatmap cell covers palette quantisation and scale placement. The maximum difference from the colour scale centreline is checked in code. The maximum deviation from a known theoretical cell is 0.00589. The two differently drawn displays of the same readings agree to 0.01057, including bar outlines and axis thickness. For contrasts, each contributing interval is clipped to [0,1] and propagated with its signed weight. These are decoding allowances. Statistical significance and equivalence at experimental precision require the original fit errors or the raw fluorescence records. [Measured table](projections.csv) · [Source PDF](https://arxiv.org/pdf/1209.2901v2)

Run from the project root using the standard library. The routes fixture exits 1 on its documented discrepancy.

```sh
python3 -m foundations.local_dynamics.motion_phase.diamond.orientation.study
python3 -m foundations.local_dynamics.motion_phase.diamond.orientation.rank
python3 -m unittest simulator.test_spin_orientation
python3 -m simulator check --case diamond-spin-orientation --table
python3 -m simulator check --case diamond-spin-routes --table
```

To reconstruct the table, use PyMuPDF and Pillow in a study environment. The extraction verifies the source SHA-256 and all 169 theory-panel cells.

```sh
mkdir -p build/spin-orientation
curl -fL https://arxiv.org/pdf/1209.2901v2 -o build/spin-orientation/yu.pdf
python3 -m foundations.local_dynamics.motion_phase.diamond.orientation.extract build/spin-orientation/yu.pdf --out build/spin-orientation/projections.csv
cmp build/spin-orientation/projections.csv foundations/local_dynamics/motion_phase/diamond/orientation/projections.csv
```

The comparison figure can be regenerated with Matplotlib using the same interpreter as the other diamond figures.

```sh
python3 -m foundations.local_dynamics.motion_phase.diamond.orientation.figure
```
