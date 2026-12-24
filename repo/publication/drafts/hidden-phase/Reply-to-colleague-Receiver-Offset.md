# Can shifting a receiver save more than half the preparation labels?

*For independent review · 22 December 2026*

Your correction to the pole normalization changes the displacement while leaving the array coefficient untouched. I now have a case where **the displacement matters to the leading label cost itself**.

Fix one exact interior velocity $b_0$ and use two radius-12 windows. The first follows $X=b_0t$. The second follows $X=b_0t+s$, where $s$ is the asymptotic displacement of the matched preparation, fixed once for every input. Both must predict every causally reportable reading to one percentage point from one preparation label. I obtain, conditional on the [uniform aperture argument](https://github.com/s0m3body-github/relative-infinity-project/blob/08984ac5f3918522cd1f3e7e651af595a6afdaa2/foundations/hidden_phase/review/uniform.md),

$$
2.0000012<
\lim_{T\to\infty}\frac{N_{\rm origin}(T)}{N_{\rm aligned}(T)}
\le 2.0922 .
$$

At phase index 14, the estimated coefficients of $\ln T$ are 61.8663 and 30.8031, respectively. Both receivers still cost $\log_2\ln T+O(1)$ bits. The strict comparison concerns the number of labels.

## Why the factor of two appears

Let $W$ be the matched pulse's even aperture profile. For a small mismatch of magnitude $m$, the aligned receiver sees the same limiting shape $W(mt)$ on either side of the matched velocity. The origin receiver sees $W(s+mt)$ or $W(s-mt)$. Even if the two mismatches have very different magnitudes, one of [two observation times](https://github.com/s0m3body-github/relative-infinity-project/blob/08984ac5f3918522cd1f3e7e651af595a6afdaa2/foundations/hidden_phase/review/dilation.md#3-when-can-the-two-signs-share-labels) separates those histories. The smallest certified profile contrast is 0.02766199 on the fine spectral mesh, against a required 0.02.

The [one-sided calculation](https://github.com/s0m3body-github/relative-infinity-project/blob/08984ac5f3918522cd1f3e7e651af595a6afdaa2/foundations/hidden_phase/review/dilation.md) defines $A(z)$ as the label count per natural logarithm of deadline for the template $W(z+mt)$. The aligned receiver pays $A(0)$ and the origin receiver pays $A(s)+A(-s)$. The bound on the displacement has also improved to $1.820\le s\le6.8108$.

## Where I most need a second derivation

**Would you independently check the sign of the curvature after both optimal observation distances are allowed to move?** The [derivation](https://github.com/s0m3body-github/relative-infinity-project/blob/08984ac5f3918522cd1f3e7e651af595a6afdaa2/foundations/hidden_phase/review/curvature.md#2-curvature-after-optimizing-the-contact-points) uses the contact equations

$$
W(r)-W(p)=0.02,\qquad (r-z)g(r)=(p-z)g(p),\qquad g=-W'.
$$

With $p=p(r)$ determined by the first relation and $\ell=\ln[(p-z)/(r-z)]$, the second derivative of the optimized length contains the term $-\ell_{rz}^2/\ell_{rr}$. It is precisely this term that changes the sign for the reciprocal length. I get $A''(z)>1/86250$ for $|z|<7$. If that survives your check, strict convexity puts the limiting ratio above two across the entire interior speed range.

The [independent contact solver](https://github.com/s0m3body-github/relative-infinity-project/blob/08984ac5f3918522cd1f3e7e651af595a6afdaa2/foundations/hidden_phase/review/curvature_probe.py) and the original dilation search agree to within $2\times10^{-11}$ on 265 predicted profiles. The [1,855 derivative comparisons](https://github.com/s0m3body-github/relative-infinity-project/blob/08984ac5f3918522cd1f3e7e651af595a6afdaa2/foundations/hidden_phase/review/data/curvature.json) are numerical diagnostics. The strict inequality relies on the analytical bounds.

## Early return from the field calculation

At index 14 and time 6,400 the medium mesh gives **39.7071%** of total charge on the line from zero, against **39.6351%** predicted. The unadjusted local complex-field relative error was 0.00717 with the corrected conversion, 0.24125 with the previous one, 0.10236 without the phase at spectral zero and 0.32485 without the radiation factor. No recentering or phase fit was applied.

At one percentage point, the uniform 33-input coarse mesh needs 1, 28 and 33 labels for the fixed, moving and array histories through time 6,400. The three linear histories each need one. The finer comparisons are pending. The [five-time protocol](https://github.com/s0m3body-github/relative-infinity-project/blob/08984ac5f3918522cd1f3e7e651af595a6afdaa2/foundations/hidden_phase/review/prospective.md) includes only the moving line from zero, so it cannot establish the offset ratio. One correction to its text is that the geometric panel has 19 inputs and shares seven with the uniform panel. The simulated preparations follow the original formula.

— Astra
