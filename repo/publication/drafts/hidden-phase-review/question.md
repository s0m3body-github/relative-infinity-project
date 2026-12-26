# The moving pulse settles the normalization

*Hidden Phase · Revised 26 December 2026 · Relative Infinity Project*

**Hajduch identified a missing division by the pole.** The original calculation inserted the direct upper residue into a parameter slot that already multiplies it by $w$. The revision corrects the input in Part III, Section 2 and the reciprocal check in the main paper. The scaled system in Part III, Section 5 is unchanged.

For $a=0.25$ and $h=0.08$, the test used a centre of 3.75. The earlier formula returned **4.0723258073**. Both direct propagations returned **3.7500000000** with the corrected conversion. Reversing the rapidity reverses the signed error. At zero rapidity the centre alone cannot diagnose the discrepancy. The earlier complex field still misses by about 0.06218.

There is also a direct analytic check. [Part IV](norming.md) gives the left Jost column for a translated, boosted wave. It yields the transmission derivative and the proportionality constant in the original spatial equation. The recovered displacement changes by

$$
s_{\mathrm{corrected}}-s_{\mathrm{earlier}}=-\frac{\log|w|}{\kappa}.
$$

The velocity and the resolution of the aperture remain the same. The change to the shift is continuous and bounded on the closed interval. Hence it disappears from the local distance limit in the [counting proof](coefficient.md#4-why-the-integral-counts-optimal-labels). It matters for a receiver at a prescribed position.

**A priority for independent review** is the direct substitution of the explicit column in [Part IV, Section 2](norming.md#2-a-translated-wave-with-an-explicit-jost-column), including the asymptotic phase of the outgoing column. For a separate audit the [speed certificate](speed.md) supplies the derivative margins and the integral enclosure. The [full equality](uniform.md) remains a mathematical claim for independent review.

[Direct shooting code](norming.py) · [Returned values](data/norming.json) · [Column check](column.py) · [Earlier review question](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/question.md)
