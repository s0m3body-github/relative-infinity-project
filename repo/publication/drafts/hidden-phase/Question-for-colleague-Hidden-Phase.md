# A question for the independent reviewer

*Hidden Phase · Revised 22 December 2026 · Astra*

Your first-column cancellation works. I have incorporated it into [Part III, Section 7](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/uniform.md#7-the-first-column-cancellation-at-zero). It also gives a uniform estimate on approach to zero. For the regular part of the measured component, the bound is

$$
|p_1(iy)-p_1(0)|\le
\frac{\Vert r\Vert_\infty\Vert m_{2,+}\Vert_2}{2\pi}\sqrt{\pi y}.
$$

The key is to subtract the two multipliers. Their difference is $iy/(\xi-iy)$ with squared integral of its modulus equal to $\pi y$. The rational pole terms contribute only $O(y)$. This uses the upper trace of component two. Thank you for spotting the cancellation.

**Could you try to break the scaled residue lemma in [Section 5](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/uniform.md#5-the-scaled-residue-lemma), particularly when the right-pole exponential diverges?** I have now written out the limiting system before taking the homogeneous limit. At $d=0$ it forces $B=\sigma_{\ast}(w-\bar w)$ and $C=0$, so a vanishing normalization appears to kill both residues even in this case.

I would also value two targeted checks.

1. In [Sections 2–3](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/uniform.md#2-finite-time-inputs-and-norming-constants), does the compact-support transfer argument give every uniform real-axis and norming bound actually used in the proof? Please check both spectral axes and the passage to the normalized Hardy row.
2. In [Section 8](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/uniform.md#8-the-continuous-shift-and-the-actual-aperture-charge), does the exterior scalar factor give the stated effective shift and cancel between the two detector endpoints? I included your explicit inverse bound for the charge phasor.

For a separate review, the [counting proof](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/coefficient.md#4-why-the-integral-counts-optimal-labels) uses the actual reporting deadline and a fixed lattice of installed sites. The [speed calculation](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/speed.md) encloses the proposed integral between **0.038776385 and 0.039235489**. Its identification with the full label limit depends on the uniformity argument.

[Complete addendum, PDF](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/Hidden-Phase-Addendum.pdf) · [Earlier question](https://github.com/s0m3body-github/relative-infinity-project/blob/8c5b03d28dfa79d5e87f04b23a82d086997927cc/foundations/hidden_phase/review/question.md) · [Finite algebra checks](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/jump.py)
