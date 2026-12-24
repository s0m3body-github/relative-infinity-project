# Can one oscillator carry the whole reflected pulse?

A known coherent microwave pulse shape defines a single temporal mode for its preparation. Can that same oscillator also describe the light after it has driven a qubit? For the 400 ns pulses of Stevens et al., a single oscillator comes close to the traveling-field calculation for total energy. Its prediction for **when the energy arrives** fails the existing measurement criterion. At six of nine held-out rotations even a freely chosen common outgoing shape cannot account for both the all-run power and the difference between the two final qubit selections. The published power records constrain this claim without fitting a model of the qubit. [Experiment and supplement](https://arxiv.org/pdf/2109.09648) · [Original integrated test](../protocol.md) · [Original time-resolved test](../traces/protocol.md)

![At 2.6π the measured excited-minus-ground power difference changes sign within the pulse. At six drives the common-shape error bound exceeds the target.](results/pulse_modes.png)

At 2.6π the excited-selected records carry **0.04371 photons/ns more** power than the ground-selected records at 160 ns, then **0.00487 photons/ns less** at 310 ns. One oscillator with a shared outgoing shape predicts +0.01188 at both times for the specified incident envelope. The traveling field predicts +0.03218 and −0.00488. It recovers the reversal and underestimates the earlier peak. The original analysis already identified sensitivity to drive-angle rounding and to deformation of the pulse edges. [Measured points and signed residuals](results/traces.csv) · [Calibration sensitivities](../traces/README.md)

## What can be compressed

For a pulse that passes the qubit once, each incoming time interval has a known coherent preparation. The same local exchange rule can compute these measured means while storing only qubit-sized matrices. Let ρⱼ be the state before interval j, Tⱼ its qubit channel, and Kⱼₙ the operation for n photons leaving that interval, including the residual bath by composition. Write Mⱼ(ρ) for the qubit state weighted by n, summing over those possible records and all unobserved bath labels. Propagate the state forward by Tⱼ. To select a final readout E, propagate its effect backward by the adjoint channel. The expected count in interval j for that selection is

    Tr[Eⱼ₊₁ Mⱼ(ρⱼ)] / Tr[Eⱼ₊₁ Tⱼ(ρⱼ)].

Dividing by the interval duration gives the measured flux. For the integrated excess, one extra qubit matrix Z suffices. Start at zero and update Z′ = Tⱼ(Z) + Mⱼ(ρⱼ) − μⱼ Tⱼ(ρⱼ), where μⱼ is the unconditional incident mean in that bin. The final count is Tr(EZ)/Tr(Eρ). This reduction is exact for the chosen discrete channel and these means. The qubit retains phase coherence between interactions. The backward calculation selects a subset of completed records. It implies no physical influence from a later readout. Returning radiation, correlated incoming intervals or measurements of field correlations require their own memory calculation. [Finite-bin exchange and bath](../finite.py) · [Finite and standard trace implementations](../traces/models.py)

For Hajduch this gives a concrete interpretation of what a region must remember. The current and its timing survive eliminating the departing field from the local state. Pooling all the departing light into one oscillator erases information that a detector can recover. An observer who only integrates over the whole pulse would miss much of the difference. The local exchange and bath here come from circuit physics. Deriving their strengths from the five-dimensional budget remains open. [Foundation in the author's terms](../../../../foundations/five_dimensional_model/hajduch_in_plain_words.md)

## Two different calculations with the incident shape

When the field can return, the cavity comparison tests which part of the joint state must survive. It uses the Valadares circuit and Brune moving-atom readouts. [Returning energy study](../../cavity_memory/README.md)

Let Ω₁(t) be the published Gaussian-edged square pulse, normalized to unit rotation in radians on [0,T]. Its normalized real mode is u(t) = Ω₁(t)/√∫Ω₁²dt. For rotation θ, the incident real field amplitude is α(t) = βu(t), with β = θ√(∫Ω₁²dt)/(2√Γ). Thus N = β² photons enter in one mode. The other temporal modes start in vacuum. All calculations use the measured line rate Γ = 2π × 0.020 per µs, the 10 ns edge width, the parent's preparation, relaxation and pure dephasing, and its two documented final readout rules. Time at the port is measured from pulse onset. The count window ends at 400 ns. [Inputs and idealizations](../README.md#common-physical-inputs)

**One oscillator throughout.** Project the exchange onto u before evolving. The anti-Hermitian generator is √Γ u(t)(aσ₊ − a†σ₋). For a square pulse this gives the stationary oscillator used by Stevens et al. in supplement X to explain conditioning on the qubit. We use the published edges and residual thermal and dephasing channels. The observed line is already represented by this oscillator. The remaining bath has upward rate pₜₕ/T₁ and downward rate (1−pₜₕ)/T₁−Γ. Displace a = β + d so the numerical oscillator starts in vacuum. The final excess count for a readout is 2β Re⟨d⟩ + ⟨d†d⟩, using that selected state in both terms. A field confined to u has flux |u(t)|² times its final total photon count. The instantaneous exchange rate between qubit and oscillator measures a different quantity. [Oscillator implementation](model.py) · [Authors' stationary example](https://arxiv.org/pdf/2109.09648)

**Let the pulse propagate, then measure one mode.** Use the parent's resonant driven qubit generator ℒ, including the observed emission channel L = −√Γ σ₋. In the displaced output field, let S carry its accumulated amplitude in u, D the photon number in u and U the total photon number across modes. These are unnormalized qubit matrices initialized to zero. An emitted amplitude in a fresh interval contributes uLρ to S. Its interference with all earlier amplitudes enters D. Photons counted at individual times contribute LρL† to U. In this real phase convention the moment equations are

    ρ̇ = ℒρ
    Ṡ = ℒS + u Lρ
    Ḋ = ℒD + u(LS† + SL†)
    U̇ = ℒU + LρL†.

Write X_E = Tr(EX)/Tr(Eρ) at the end of the pulse. Restoring the coherent carrier gives the incident-mode excess 2β Re S_E + D_E and the full excess 2β Re S_E + U_E. The number outside the incident shape is **U_E − D_E**. This is a sum of ordinary nonnegative mode occupations even when the selected excess is negative. A conservative bound is 0 ≤ U_E − D_E ≤ ΓT/p_E, where p_E = Tr(Eρ). It follows from E ≤ I and Tr(U) = Γ∫pₑ(t)dt ≤ ΓT. Only the full outgoing power was measured here. The mode counts are conditional predictions of the traveling-field model. Propagating fields and selecting an outgoing temporal mode also have a general input–output treatment. [Computed counts for every setting and selection](results/mode_counts.csv) · [Kiilerich and Mølmer](https://doi.org/10.1103/PhysRevLett.123.123604)

## What the original criteria say

Fig. 3b contributes 32 angles and 96 integrated observations. Each number below is an RMS error in photons. The target is **1 photon on each branch**. The selected mean always has the unconditional incident count subtracted. No strength, width, angle, gain or waveform coefficient was fitted to the observations. The projection column treats the photons retained in u as the entire detected pulse to test that simplification.

| Readout rule and selection | One oscillator | Projection after propagation | Full traveling field |
| --- | ---: | ---: | ---: |
| All runs, both rules | 0.174 | 0.170 | 0.176 |
| Nominal ground | 0.567 | 0.646 | 0.644 |
| Nominal excited | 2.437 | 2.465 | 2.468 |
| Supplement acceptance, ground | 0.453 | 0.522 | 0.522 |
| Supplement acceptance, excited | 1.048 | 1.113 | 1.115 |

The excited-selected branch misses the target with either readout rule in every calculation. The largest absolute change between the literal oscillator and the existing standard integrated prediction is 0.327 photons over both rules. At 5.71614π the measured excited-selected excess is −13.345 photons. The nominal oscillator gives −6.214, and the full line gives −6.121. [All integrated residuals](results/integrated.csv) · [RMS and maximum errors](results/integrated_scores.csv)

For timing, the single delay of −0.75 ns comes from the all-run π trace. The entire π setting and duplicate panels are withheld from scoring. The nine remaining settings yield 321 all-run power values and 318 matched excited-minus-ground differences. The target is **0.0025 photons/ns at each angle for each observable**. Parentheses give angles meeting target out of nine. RMS errors below weight each angle equally.

| Observable and readout | One oscillator | Projection after propagation | Full traveling field |
| --- | ---: | ---: | ---: |
| All runs, both rules | 0.01581 (3) | 0.01582 (3) | 0.01520 (3) |
| Excited minus ground, nominal | 0.00979 (3) | 0.00983 (3) | 0.00488 (4) |
| Excited minus ground, supplement acceptance | 0.00930 (3) | 0.00933 (3) | 0.00237 (5) |

The supplement rule improves the traveling-field contrast. Four individual settings still miss its target. Both rules share the all-run discrepancy at high drive. Signed residuals for the original finite and standard laws are included alongside each new result. The supplementary individual-branch readouts use the same alignment and retain unmatched visible markers. The two figures share a campaign and the source gives no pointwise covariance for these scores. The thresholds have engineering units and carry no significance level. [Per-angle results](results/by_angle.csv) · [Onset, interior and end](results/by_window.csv) · [Separate ground and excited traces](results/branch_traces.csv) · [Equal-angle summary](results/trace_scores.csv)

## A bound directly from measured power

A single occupied output mode v shared by the final qubit selections requires F_all(t) = c_all |v(t)|² and F_e(t)−F_g(t) = c_diff |v(t)|². This follows by writing the output field as v(t)a plus orthogonal vacuum. It also holds after applying the same linear power averaging in time to each record. The sign of c_diff is fixed within a pulse. A different pulse mode for each final outcome or additional coherent backgrounds would supply extra physical information.

First fix v = u and allow each of the two observed curves its own unrestricted best amplitude. The residual after projecting its data vector onto |u|² is a lower bound on any such model. Both curves individually exceed the criterion at 1.2π, 1.4π, 1.6π, 1.8π, 2.0π and 2.6π. These optimistic fits diagnose the restriction and enter none of the prediction scores. [Fixed-shape residual floors](results/shape_floor.csv)

Now allow **any common shape**, separately at each angle. Form a matrix with the two measured traces as columns on times they share. Its best rank-one squared error is the square of its smaller singular value s₂. If both full traces could meet a target ε, their residual sum of squares on shared times would be at most (n_all + n_diff) ε², including the unmatched points in the denominator. Thus the larger of their two full-trace RMS errors must be at least s₂/√(n_all+n_diff). The same six settings exceed target. At 2.6π, the bound is **0.01161 photons/ns**, 4.6 times the target. This result needs neither the input shape nor a dynamical fit. A value below target gives no guarantee that a candidate model passes. [All nine bounds and sample counts](results/rank_floor.csv)

## Why so few extra photons matter

At 2.6π, with 355.10 incident photons on average, the traveling field puts **0.01299 photons** outside the incident mode in all runs, **0.01687** for the nominal ground selection and **0.01097** for the excited selection. Across the union of 41 measured integrated and held-out timing settings the all-run range is 0.00232–0.01378 photons. These counts cover the drive window only. The experiment published power in time bins, which supplies the shape constraint above. Inferring the count in a specified coherent superposition of bins requires correlations between times. [Mode census](results/mode_counts.csv)

Let Eₜ be the final effect propagated back to time t, with p_E = Tr(Eₜρₜ). The full flux in the pulse window is

    β²u² + 2βu Re Tr(Eₜ Lρₜ)/p_E + Tr(Eₜ Lρₜ L†)/p_E.

Replacing the actual field by its projection into u removes a carrier-interference term whose integral is exactly zero. Its instantaneous value is 2βu Re[Tr(Eₜ Lρₜ)/p_E − uS_E]. The remaining flux difference integrates to U_E−D_E. At 2.6π the missing interference in the nominal excited-minus-ground trace has RMS **0.01272 photons/ns** over measured times. The corresponding difference from the displaced photon flux has RMS **0.0000823 photons/ns**. The carrier amplifies a small scattered amplitude differently during the pulse, and much of this signal cancels in the total energy. The two contributions can be compared at each measured time. [Term-by-term flux](results/traces.csv) · [Independent integration check](results/flux_integrals.csv)

## Numerical checks and reproduction

The literal model retains fluctuation occupations 0 through K−1 with K = 10. There is a finite bound on the influence of discarded levels. For a unitary dilation of the residual qubit bath, the only coupling crossing the boundary into levels ≥q is √q g(t) times a qubit lowering operator of norm one, where g = √Γ u. Duhamel's formula in the upper subspace, applied successively from the initial vacuum, bounds its state norm by (∫|g|dt)ᵠ/√(q!). Cauchy–Schwarz gives (∫|g|dt)² ≤ ΓT < 51/1000. The same ordered-integral argument using the truncated trajectory at level K−1 bounds its norm difference from the full trajectory by √B_K, with B_q = (51/1000)ᵠ/q!. Mixed initial states can be purified.

For P projecting onto the retained levels, the norm of P(d†d + βd + βd†)P is at most M = K−1+2β√K. The exact omitted first moment is bounded by H = K B_K + B_(K+1)/(1−0.051/(K+2)) using consecutive tail ratios. The omitted annihilation amplitude is at most √H by Cauchy–Schwarz, including coherence across the cutoff. The probability error for any effect is ≤2√B_K. Together these bound the conditional mean error by (4M√B_K + H + 2β√H)/p_E. For θ ≤ 6π the pulse plateau and area normalization give β < 45. Each readout effect here has minimum eigenvalue above 1/4000. With these conservative inputs the cutoff error is **below 0.00106 photons**, using outward rational square-root bounds. This bound covers oscillator truncation. ODE and temporal discretization have separate numerical checks. [Bound and solver](model.py)

At 0.4π, π, 2.6π and 5.71614π we independently rotate successive fresh vacuum bins after displacing the drive, retaining the coherence across bins when counting the selected mode. At 1,024 bins the largest difference from the moment equations over both readout rules is 0.000000347 photons outside u and 0.0000429 photons in total excess. Increasing the oscillator cutoff from 10 to 12 while tightening the ODE tolerance changes mean counts by at most 0.000000113 photons on these settings. An initially excited, undriven qubit with only radiative loss gives total emission 1−exp(−ΓT) and occupation 4[1−exp(−ΓT/2)]²/(ΓT) in the flat temporal mode. The isolated oscillator instead emits sin²(√ΓT). A separate undisplaced Poisson sum checks the driven square-pulse oscillator and both signed, selected counts. The original finite and standard simulator replays have eight passing cases and five gaps under each preparation. [Independent calculations](validate.py) · [Bin convergence](results/bin_refinement.csv) · [Cutoff convergence](results/cutoff_refinement.csv)

Run from the project root in a Python environment with NumPy, SciPy and Matplotlib. The archived calculations used Python 3.12, NumPy 1.26.4, SciPy 1.16.3 and Matplotlib 3.11.2. The first three commands write to build/drive-pulse-mode. The last two return status 1 while any measured case has a gap.

~~~sh
python3 -m quantum.energy_exchange.drive_energy.pulse_mode.study
python3 -m quantum.energy_exchange.drive_energy.pulse_mode.validate
python3 -m quantum.energy_exchange.drive_energy.pulse_mode.figure
python3 -S -m unittest discover -s simulator -t .
python3 -S -m simulator check --preparation ideal --json
python3 -S -m simulator check --preparation stage-survival --json
~~~
