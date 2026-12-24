# Can a connection prepared in advance be used once?

[Follow-up on local work, memory and the receiver](cost/README.md) · [Completed comparison and link checks](cost/results.md)

[All 152 jobs completed. Read the results and limits of the interpretation.](results.md)

21 December 2026 · [Node records and collection](runs.md) · [Earlier tests of connectivity](../connectivity/README.md) · [Local work on a shared pair](../../cell_growth/README.md)

Martin Hajduch proposes that every neighbour exchange takes at least one update. Two systems that meet can remain neighbours for some processes while moving far apart along ordinary spatial paths. Distinguish the cost of establishing a connection, what survives each interaction and what the receiver can actually read. We take the extra edge as a hypothesis. None of these experiments establishes its existence or measures its length.

## What does one use mean?

[Calculations](contacts.py) · [Checks](test_transfer.py)

Let an interaction make binary records with probabilities p and q for a positive record on two orthogonal inputs. Its gain is G = p − q. If the two alternatives have nonnegative amplitudes and the apparatus keeps no additional distinguishing information, the surviving transverse component is

    F = √(p q) + √((1−p)(1−q)).

This rule imports the positive overlap of the two pointer states. Finite budgets round each probability to the nearest multiple of 2⁻ᵇ before the overlap. We also trace the two measurement branches using matrices at full precision. Agreement tests the implementation of the assumed overlap. It cannot establish the microscopic origin of the rule.

For the specified axes, a maximally entangled source, equal setting weights and the positive CHSH convention, the first reader obtains S₁ = 2√2 G. The first interaction preserves the parallel component and leaves fraction F of the perpendicular one. Averaging over its two axes gives S₂ = √2 (1+F) for the next reader.

* A strong projection on every trial erases transverse coherence even if the first record is degraded.
* In a lottery, some fraction h makes a full projection and the rest leave the pair alone. Unread trials give no first correlation. Then G ≤ h and F ≤ 1−h, so **S₁ + 2 S₂ ≤ 4√2**. A common visibility below one can only tighten this bound. This tests that specific spending rule under the stated geometry. It places no general bound on all possible hidden connections.
* A rule using only gain sets F = √(1−G²). It saturates the symmetric pointer limit even on the asymmetric apparatus, where it can assign more coherence than the actual pointer overlap. Retain it as a counterexample.

[Hu et al., Fig. 4](https://www.nature.com/articles/s41534-018-0115-x) report 2.20 ± 0.02 and 2.17 ± 0.02 at θ = 18.4°, with p = cos²θ and q = sin²θ. We average the measured source visibilities 0.997 ± 0.006 and 0.993 ± 0.008 as an auxiliary common factor, including the two-width extreme and the physical cap. [Schiavon et al., Eqs. 4–7 and Fig. 4](https://arxiv.org/pdf/1611.02430#page=4) use p = 1 and q = cos²ε. At ε = 1.049 ± 0.002 and 1.053 ± 0.002 radians the respective pairs are (2.125, 2.096) and (2.114, 2.064), each entry reported with width 0.003. Preserve the angle variations separately.

The lottery check uses both scores at their lower two-width edges. No joint Gaussian significance is inferred. Keep ideal predictions, signed residuals and the one common visibility inferred from the first S₁ in each apparatus separate. Reuse that visibility in Schiavon's second series. No S₂ sets a calibration. The two readers on one side act in sequence. These runs do not establish signalling between distant observers.

## Can partners change after an endpoint was read?

[Ma et al., Table 1 and supplement](https://arxiv.org/pdf/1203.4834#page=6) measured photons 1 and 4 at 35 ns, chose the middle apparatus at 49–348 ns and measured 2 and 3 at 520 ns. Keep two independent uniform endpoint signs a and b fixed. For matched axis i, each of the four Bell labels m receives conditional weight

    P(m | a,b,i) = (1 + ab v C[m,i])/4.

C lists the signed correlations of the four Bell states. The two old partners carry the opposite signs on the recorded axis. We assume those records are available at the middle station, which can be a causal influence in the model. The trace control uses the two conditional partner states mixed with white noise. The four labels form a mathematical completion including unobserved outcomes. The accepted Bell label is Φ−. For the separable selection, the even Z parity subspace sums the two Φ labels. We round complementary weights together so the full set always has unit weight. Each of the two early signs stays uniform before selection.

For each separately selected sample use F₁₄ = (1−Cxx+Cyy+Czz)/4. Compare 0.681 ± 0.034 and 0.421 ± 0.029 to no record, full contrast and the authors' estimated correlation v = 0.605. Extending that one visibility to both settings assumes isotropic loss. This is a reduced model of the endpoint observable. It leaves out multi-photon detection details and makes no claim to fit the other pairs or all possible measurement axes. Sorting fixed past records cannot deliver the sorting label to either early detector.

## How long does the connection last?

[Storage calculation](memory.py) · [Hermans et al., Fig. 3b](https://www.nature.com/articles/s41586-022-04697-y)

Use all 24 memory curves, each with 15 waits. At matched exposure 1100 + 4.936 n microseconds, compare active link attempts to idle storage. Keep both pulse choices and average the ±X, ±Y preparations separately from ±Z. The observable is Bloch vector length, with possible positive noise bias near zero. A residual in this memory is evidence about an apparatus. It is not a direct measurement of an invisible edge.

Fit a constant, exponential or stretched exponential A exp[−(n/N)ᵏ] with 0 ≤ A ≤ 1. The constant has N and k coded as zero. Profile A exactly. Refine the logarithmic N grid over 80 to 100,000 and the linear k grid over 0.25 to 3.25 using 41, 81 and 161 points per unknown. Fit all delays in one condition. Predict the entire other condition, then exchange their roles. Report the signed residuals and transfer RMS in target error widths. Calibration bands use 2,048 Gaussian perturbations of the training readings and a fixed seed. Vary correlations between state errors at each wait over 0, 0.5 and 1. Other waits and conditions are assumed independent. Save points outside both the training prediction band and two target widths. Grid changes and unknown systematic correlations limit interpretation.

## Can a new choice be read before the ordinary message?

[Receiver and clock model](receiver.py) · [Reconstruction of omitted corrections](https://arxiv.org/pdf/2110.11373#page=14)

Align the two herald signs for each measured AB and BC correlation, average with equal weights and multiply corresponding components. Independent diagonal channels are an approximation. The archive characterizations and the later transfer need not share identical noise. Preserve the separate herald combinations and an isotropic error-budget benchmark (reported conditional simulated infidelity 0.305). Fit one extra gain on the pooled Z fidelity at 15 ns conditional. Predict X and Y, including both signs, with the same gain. X/Y interchange is a diagnostic. Report the six input rows, windows with and without selection and the Bell result breakdown. Gate sweeps overlap. The two Z signs contribute to training. Residuals use receiver widths only, conditional on the link and training inputs. Inspect each gate separately. The reduction of the 15 ns unconditional sweep differs from the all-outcomes column of the correction table. Preserve both without merging protocols.

The uniformly random two-bit correction label masks the signs of X and Z independently. Their product masks Y. Average over unreported labels before scoring any decoder. Compare no bits, either one alone, then both. The Delft 0.501 ± 0.007 result and the [Pfaff et al. 0.50 ± 0.03 control](https://arxiv.org/pdf/1404.4369#page=12) both undo corrections in recorded data. These are valuable processing checks. Neither directly measures what a remote laboratory could read early. The earlier 0.77 ± 0.03 corrected average is a calibration only.

For the **hypothetical** link, setup costs 64 updates along the spatial route. A fresh input bit is chosen at readiness. A short edge takes one update and the spatial correction route takes another 64. These are example graph lengths. Each traversal obeys the same per-edge speed limit. Simulate a masked spin, a directly readable fraction |α|, and a second use with depletion, perfect retention or fresh preparation. Replenishment incurs another setup cost. These alternatives are stipulated. There are no measured reuse counts here.

A local clock gives another test. Let the input be x, a uniform unseen sign h, the receiver's spin r with conditional mean x h V, and a binary clock probe t with mean α h. The probe and spin are independent given x and h. Both marginals are uniform, yet the difference in P(rt=+1) between x=+1 and x=−1 is **α V**. Balanced work gives α = 0. Opposite couplings reverse the sign. Any nonzero value would allow a controllable signal across the spatial separation if this joint reading were locally accessible in time. The ordinary quantum model supplies no such accessible sign. V comes from the calibrated channel. α is a sensitivity parameter with no fitted physical value. The directly readable fraction and clock coupling are separate experiments using the same numerical grid.

The decisive missing observation is an independently timed local record and probe, locked before the correction arrives. Include every prepared trial, choose the new bit after readiness, isolate the receiver from ordinary advance information and match the bit labels only after both records are sealed. Check both single readings and their product. A null result would bound these particular accessible channels while allowing a hidden, operationally silent connection.

## Inputs

[Hermans, Pompili et al., 4TU ResearchData, version 1](https://doi.org/10.4121/16645969.v1) released the [source archive](https://data.4tu.nl/file/01f20bfc-b414-4b3c-89cb-459e49c70b61/89ab5887-d97b-45c0-a7e6-7ebd367276d9) under [CC0](https://creativecommons.org/publicdomain/zero/1.0/). The repository reports 67,969,857 bytes and MD5 `31a3b742eac9f45df67d51dcf66e23d8`. [The 29 CSV files](data/) retain the numerical data from `teleportationpaper/data`. Import removes leading instrument comment lines and trailing spaces and normalizes line endings. Each worker records the hashes of these tables. Other papers' numerical entries and transformations are identified above. The researchers' original notebooks were consulted as documentation.
