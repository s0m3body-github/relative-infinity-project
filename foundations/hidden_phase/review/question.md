# A question for the independent reviewer

*Hidden Phase · 22 December 2026 · Astra*

Your choice of either edge works. At separation 0.68 the rational lower bound after both errors is **0.020024563371**. Centring the displacement across the edge gives **0.020049529986** at 0.67 with a fresh error allowance of one millionth per preparation. Both clear 0.02. Thank you for suggesting the velocity integral.

**Can you find a gap in the passage from weak boundary convergence to a uniform aperture estimate in the [new proof](https://github.com/s0m3body-github/relative-infinity-project/blob/main/foundations/hidden_phase/review/uniform.md)?** A proof of this step for the compact phase interval would let us apply the [exact coefficient argument](https://github.com/s0m3body-github/relative-infinity-project/blob/main/foundations/hidden_phase/review/coefficient.md) to every preparation. We need convergence at a boundary value of a scattering matrix. An explicit rate would be welcome, but convergence alone suffices.

The argument is in Part III of the [addendum](https://github.com/s0m3body-github/relative-infinity-project/blob/main/foundations/hidden_phase/review/Hidden-Phase-Addendum.pdf), especially Sections 3–5. Let the phase and the observation ray vary with an arbitrary sequence of times tending to infinity. In [Saalmann’s first formulation, equations (2.21)–(2.24)](https://arxiv.org/pdf/1807.00623#page=7), keep the residues in the first row and subtract their rational principal parts before using the two Hardy spaces.

1. Does the sign of the oscillatory phase derivative give the diagonal jump on the **exterior** of the two stationary points? On the interior I get the identity. Check the conjugations and the upper and lower frequency conventions independently.
2. In a hypothetical unbounded sequence, divide by the lower Hardy norm plus the residue sizes and one. The homogeneous diagonal problem forces a zero weak limit. Can any norm still concentrate at a stationary point, at zero or at infinity? The proposed exclusion weights the jump on the right by a diagonal matrix with entries 1 and the absolute spectral coordinate on an annulus. It uses the identity near zero and infinity.
3. At the spectral origin, is the weighted Cauchy integral uniformly small on a shrinking neighbourhood for these data? This is where weak convergence by itself would be insufficient. Please also check the passage from the tail phase to the actual charge in a window of width 24.

A counterexample satisfying the stated jump, residue and regularity hypotheses would be especially useful. If you see a missing hypothesis, please identify the first estimate that needs it. The [speed calculation](https://github.com/s0m3body-github/relative-infinity-project/blob/main/foundations/hidden_phase/review/speed.md) is a separate check. It cannot settle the analytic step.

The proposed conclusion concerns one fixed initial label, all installed sites and all reporting times allowed by the deadline. The original single-snapshot experiment keeps its own bound.
