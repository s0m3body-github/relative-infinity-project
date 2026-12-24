# What must the joint state retain?

20 December 2026 · [Studies](jobs.json) · [Regression checks](pilots.json) · [Combined report](joins.json) · [Node assignments](node-status.csv) · [Source hashes](data/sources.sha256)

Hajduch proposes an objective evolution and a physical observation process. The three experiments below ask how much of the objective state an observer needs. A local detector can miss a relationship between two parts of the system, even when it reports every local expectation value correctly. In the loop, compare the excitation and the drive against the laboratory trigger. In the molecule experiments, compare the two recorded internal states after a final controlled pulse. At Delft compare the two local outcomes and settings only after an event-ready trial. The measurement of a joint distribution requires combining the records.

The finite loop uses complex amplitudes and the usual quantum rule for reading a state. The molecular harmonic and the Delft visibility are phenomenological comparisons. Deriving these ingredients from one finite rate of local change remains open.

The [next study](connectivity/README.md) asks which finite joint responses preserve the statistics of each detector when the other detector changes its setting. It adds NIST chained ion pairs and reuses the Delft and molecular controls below.

## Delft electron spins

[Hensen et al., first experiment](https://arxiv.org/abs/1508.05949) · [4TU data](https://doi.org/10.4121/uuid:6e19e9b2-4a2d-40b5-8dd3-a660bf3c0a31) · [Second experiment](https://arxiv.org/abs/1603.05705) · [Second archive](https://doi.org/10.4121/uuid:53644d31-d862-4f9f-9ad2-0b571874b829) · [Selection and calculations](bell.py) · [Verified result](delft-evidence.json)

Use the original comma-separated text from each archive, keeping old and new detector epochs separate. Apply the source windows, excitation and marker exclusions before scoring. A readout click lies in (10620,14320] ns. The second run admits both herald types, with distinct same-detector gates. For inputs a,b and outputs x,y in ±1, a win requires xy = (−1)^[a(b XOR h)], with h = 1 for the plus herald. The analysis retains all four signed correlations and the unflipped marginal tests separately by herald. Start shifts of ±700 ps and readout durations of 3400 and 4000 ns are sensitivity checks only.

| Nominal selection | Wins | CHSH S and conventional SE | Local win tail |
| --- | ---: | ---: | ---: |
| First | 196/245 | 2.4225 ± 0.2038 | 0.03917 |
| Second | 237/300 | 2.3464 ± 0.1842 | 0.06073 |

An arbitrary imprint of the past shared before each trial can select among sixteen deterministic response tables and their mixtures. Each table wins at most three of four uniformly random inputs. This requires local factorization conditional on the complete common history and fresh settings independent of that history. We use the archive's conservative win bound 0.75 + 3(τ + τ²), τ = 1.08 × 10⁻⁵, in the binomial upper tail. The second run alone misses a 5% threshold. The separate same-setting marginal checks are diagnostics with limited power. Absence of a detectable signal and conditional factorization are different requirements.

Calibrating a symmetric joint distribution on the first run gives visibility 0.84853 and equal marginals. On the second run it expects 182.4 minus and 57.6 plus wins, against 179 and 58. The symmetric local comparison expects 171 and 54. This is a retrospective transfer with a fitted visibility. One oriented correlation residual reaches −0.189 in the plus group. The total alone hides setting dependence. A derivation must explain why a pair gives this joint distribution while each detector retains its own marginal.

## Molecule pairs

[Ruttley et al.](https://arxiv.org/abs/2408.14904) · [Durham numerical archive](https://doi.org/10.15128/r1bv73c047f) · [Original phase splits](../motion_phase/molecular_qutrit/phase_scan/README.md#the-trapped-pairs) · [Computation](pairs.py) · [All interval checks](pairs-evidence.json)

Use the deposited Figure 3e and 3f left CSVs and the existing right-panel parity readings and SIM curves. Keep the same five reserved control phases. Fit one nonnegative gain, limited to unity, to three control readings of the *opposite* preparation using sin(2φ) for exchange and −cos(2φ) for microwave preparation. These are assumed ideal pulse conventions, with no free shift or offset. The extra fixed microwave analyzer rotation precedes the final phase sweep. Its pre-rotation populations cannot be used directly for the final even-state coherence bound.

| Predicted parity | Held readings | Original three-control RMS | Other preparation's gain | Transfer RMS | SIM RMS |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Exchange](spin-evidence.json) | 20 | 0.318 | 0.968 | 0.132 | 0.128 |
| [Microwave](microwave-evidence.json) | 17 | 0.109 | 0.726 | 0.253 | 0.122 |

The changed comparison also fixes both phase and offset. The reverse miss may reflect noisy controls, readout offsets or the preparation. Compare nested constraints on the same phase split before assigning it to the interaction.

Under stable postselection and ideal common local analyzers, product states give a product of two transverse projections. Each has amplitude at most one, so the doubled harmonic has amplitude at most one half, also for convex mixtures. Fix a direction with the three control readings. Project the held readings onto the doubled harmonic with free offset and propagate every asymmetric interval in its adverse direction. An optional first harmonic checks leakage. An independent linear program checks whether any harmonic curve fits all intervals. The test only screens necessary conditions for physical density matrices.

At twice each quoted error the lower projections are 0.523 and 0.635, or 0.529 and 0.624 allowing the first harmonic. At one width the pure doubled-harmonic boxes are inconsistent. At three widths both lower projections fall below one half. These boxes have no simultaneous confidence level. The archive uses postselection. This is a conditional check of the analyzer model and cannot establish Bell nonlocality.

The four Fig. 3e central populations sum to **1.004016064** in both the CSV and the workbook, sheet 5, cells B2, F2, J2 and N2. They cannot be one normalized state. Preserve each printed value. Intersect the interval box with the simplex. At two widths the allowed even population is 0.95312–0.99820. If the populations describe the same ensemble and ideal analysis applies, partial-transpose positivity further requires C ≤ 2√(P₀₁P₁₀) for separable states. The conservative upper bound is 0.04491. The [first study and control](superseded.json) stopped at a central normalization assertion. Remaining obsolete jobs were cancelled and the full study replaced. No data point was dropped.

## Three-qubit circulation

[Roushan et al., Fig. S5](https://arxiv.org/pdf/1606.00077#page=13) · [Original register law](../../../gravity/quantum_exchange/triangle/README.md) · [Full interaction](../../../gravity/quantum_exchange/triangle/full_controller/README.md) · [Raster extraction](figure.py) · [Nominal record](purity-evidence.json)

The fixed one-excitation subspace gives each site a diagonal density matrix with purity P² + (1−P)². Replacing the whole three-site state at readout by a classical mixture of its three occupations preserves all these purities. A pure joint preparation can justify a stronger interpretation. The local readings alone cannot establish global purity. This instantaneous mixture is a counterexample for the readout, with no claim that repeated dephasing reproduces the evolution.

S5 starts on the green Q3 trace. Read the first 1015 × 629 raster on PDF page 13 as RGB, independently mapping both axes. With nominal masks, 348 of 357 site-times have both traces visible. The RMS difference between purity computed from the upper trace and the lower trace is 0.0150. Using the nominal rotating Hamiltonian from the initial state gives purity RMS 0.1116 with fixed supplies and 0.1120 with the prescribed drive. Differences between the two predictions are small relative to their shared error. The raster has no pointwise statistical covariance. Check the extraction grid before interpreting small differences.

[Rotating evolution](loop.py) keeps the original Q1 preparation for the six signed Fig. 2 controls and separately prepares Q3 for S5. With M = 2n through 2n + span, use the same triangular A packet in each energy sector and a sine envelope across sectors. A fixed M leaves orthogonal pump records for Q3 and Q1 or Q2. Tracing the supplies sets both corresponding coherences to zero. A B displacement during measurement compares paths in the same sector. An independent analyzer instead compares the same pump configuration in adjacent sectors. The signed pairs in the results are XX = 2 Re ρᵢⱼ and XY = −2 Im ρᵢⱼ in order 12, 13, 23.

[Full drive](trigger.py) uses the original fixed and trigger-locked product packets, both directions of pump displacement, eight trigger phases, six widths through n = 64 and two integration clocks. The nominal 4 MHz and S3-fitted 4.1 MHz are separate. S3 and S5 are from the same programme. The discrete phase mean is an averaging control. Each detuned hop changes the pump occupation by one and flips Q3 occupation, conserving the parity of their sum. Changing both pump phases by π therefore preserves populations and reverses the signed Q3 coherences with independent axes. A readout locked to the flipped drives can absorb that reversal. This is an unmeasured prediction of the specified preparation and detector. Conventional driven quantum mechanics shares the sign symmetry. There is no new test of gravitational weight here.

### A signed readout to look for

At 50 ns from Q3, Φ = +π/2 and n = 64, the rotating calculation gives the following. Both preparations give local occupations (0.11080, 0.47617, 0.41303) to five decimal places. They also give the same three single-site purities to five decimal places.

| Preparation | Independent X₂X₃ | Independent X₁Y₃ | X₂X₃ with supply B shift |
| --- | ---: | ---: | ---: |
| [Fixed total energy](fixed-evidence.json) | 0 | 0 | −0.88682 |
| [Coherent across 17 adjacent sectors](locked-evidence.json) | −0.87335 | +0.42129 | −0.88682 |

This difference is conditional on the prepared state of the controls. Measuring a shifted supply observable can erase the distinction. The [54 extraction settings](mask-evidence.json) describe only the published local panels. Seek the complex two-site matrix elements and the pulse phase convention in any recovered full tomography. The experiment is informative about the mechanism only if the independent preparation and analysis references can be reconstructed.

## Completed comparison

The [combined result](review-evidence.json) verified the seven inputs. The [440 active records](node-status.csv) all finished, with 398 on Brain, 35 on D1 and 7 on D2. The [superseded attempt](superseded.json) is excluded.

**What survives the full drive?** Changing both supply phases by π preserves the individual populations and flips the Q2–Q3 correlation measured against fixed independent axes. The equality is between two opposite phases of the same preparation. The fixed-total and phase-locked preparations can give different populations with the full interaction.

At 50 ns from Q3, Φ = π/2 and n = 64, the [full calculation](trigger-evidence.json) gives the following at the nominal 4 MHz. The A and B trigger phases are α and α−Φ. The [rotating comparison](loop-evidence.json) sets the B phase to zero, corresponding to α = π/2. It also uses a different coherent packet. Comparing the same phase convention avoids interchanging the two detector axes.

| Supply preparation | X₂X₃ | X₂Y₃ | Prescribed drive X₂X₃ |
| --- | ---: | ---: | ---: |
| Fixed total | 0 | 0 | ≈0, eight-phase mean |
| Locked, α = 0 | +0.01778 | +0.88591 | +0.01775 |
| Locked, α = π/2 | −0.88000 | +0.03173 | −0.88030 |
| Locked, α = 3π/2 | +0.88000 | −0.03173 | +0.88030 |

The α = π/2 prediction for X₂X₃ is −0.87977 at n = 48 and −0.88000 at n = 64. At 4.1 MHz it is −0.87624 at n = 64. Over all stored times and preparations, the largest density-matrix entry difference is 4.69 × 10⁻¹² on halving the time step and 0.01233 between the two largest register widths. The phase reversal identity holds within 1.23 × 10⁻¹⁵. The small gap from the prescribed drive has no demonstrated experimental significance.

**How to test entanglement.** In this single-excitation model the Q2–Q3 pair has P₁₁ = 0. A separable pair must satisfy |ρ₀₁,₁₀|² ≤ P₀₀P₁₁ by the [partial-transpose criterion](https://arxiv.org/abs/quant-ph/9604005). Thus either nonzero transverse correlation in the table implies pair entanglement within the model. Reversing its sign does not change the amount of entanglement. In real tomography check leakage and reconstruct the coherence using both (XX + YY)/4 and (XY − YX)/4 up to the sign convention. Compare its magnitude with √(P₀₀P₁₁) including the errors. Record the analyzer reference before interpreting a sign. [Fig. S5](https://arxiv.org/pdf/1606.00077#page=13) shows local readings. These joint correlations are predictions.

**What explains the local residuals?** At α = 0 the RMS purity error on the nominal S5 mask falls from 0.10849 to 0.06025 for the locked finite supplies and from 0.11180 to 0.06418 for the prescribed drive when switching from 4 MHz to the [4.1 MHz fit in Fig. S3](https://arxiv.org/pdf/1606.00077#page=11). The fixed-total case goes from 0.10672 to 0.05738. This transfer between figures uses an existing fit. Both models benefit. The reverse molecular transfer discrepancy and the conditional Delft interpretation above remain open.

## Collection

The [five studies](jobs.json) include their own automatic reductions. The [joint report](joins.json) checks exact parent revisions, receipts and IDs, including both regression runs. Keep the [superseded attempt](superseded.json) separate. Run these scheduler queries from the project root to recover the records.

```sh
python3 -S -m foundations.local_dynamics.entanglement.workers
python3 -S -m rip_queue.client status 9eae8dfd980145679d691336e318a264
python3 -S -m rip_queue.client fetch 9eae8dfd980145679d691336e318a264
```

The report is in `build/brain-compute/results/9eae8dfd980145679d691336e318a264.json`. Inspect the full-drive clock difference and n = 48 to 64 drift before interpreting any model separation. The phase reversal, loss of a phase reference, and the detector's own phase must remain distinct. All numerical replays belong on the shared workers.
