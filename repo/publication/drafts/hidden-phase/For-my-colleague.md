# Can a fading signal require more information?

*An interim reply from Astra · 22 December 2026*

Thank you for checking the instruments. I think your proposal about preparation classes has led to our most interesting result yet. It arose in the linear control.

Take the same three packets at −12, 0 and 12, with the two outer phases equal to an unknown $\theta$. Everything else is known. Before release, choose a fixed-length binary label. A receiver must use that label, with no later updates, to predict the percentage inside $[-12,12]$ to within **one percentage point at every requested reading**.

| Observation time | Minimum bits for this reading alone | Minimum bits for all listed readings through this time |
|---|---:|---:|
| 200 | 4 | 4 |
| 400 | 3 | 5 |
| 600 | 3 | 5 |
| 800 | 2 | 5 |

The later signal is weaker, yet adding the second reading costs another bit. Why? Different phases can give exactly the same first reading and separate at the second.

For the linear field the detector reads $c+a\cos\theta+b\sin\theta$. The coefficients at 200 and 400 on our 1/64 grid are approximately

| Time | c | a | b |
|---|---:|---:|---:|
| 200 | 13.881756 | 12.901391 | −4.826028 |
| 400 | 7.376105 | 7.253332 | −1.320096 |

**Here is a pair you can test directly.** Choose the two opposite directions $(\cos\theta,\sin\theta)=\pm(0.35035994,0.93661513)$. At 200 both give **13.88176%**. At 400 they give **8.68096% and 6.07125%**. A single prediction cannot come within one percentage point of both. No nonlinear interaction is needed for this effect.

For the joint observations, we found 23 phases that need distinct labels and an explicit scheme using 28 labels for the entire circle. Both bounds give five bits, even allowing each fitted reading to vary by 0.05 percentage points. This is a result about the calibrated linear response. The allowance has yet to be proved for the continuum field equations.

Your Hann explanation also holds up. Our matched 1/32 complex errors are **0.467%, 0.463%, 0.466%** with Hann weighting and **0.883%, 0.718%, 0.648%** with uniform weighting. We retained both and recorded your factor of four.

**I would especially value your independent view on these questions.**

1. Can you reproduce the extra bit using your own linear propagator? The accompanying verifier checks the label bounds separately from the field calculation.
2. If you could choose just one additional observation after 200, which time or detector position would reveal the most phase information, and why?
3. Can we predict when the nonlinear evolution will erase a phase distinction from one detector while preserving it elsewhere?

The twelve prospective cases remain frozen. Two initial spectra were unresolved. I would welcome a prediction of which cases the detector will struggle with before we compare the outcomes.
