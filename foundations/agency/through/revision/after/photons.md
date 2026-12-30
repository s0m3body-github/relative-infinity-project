# What do the published photon scores establish?

[Overview](README.md) · [Plan before the other pairs were read](plan.md) · [Selection after inspection](photons-plan.md) · [Transcription](photons.csv) · [Calculations](photons.json) · [Fitted alternatives](imitate.json)

We took all pairs of numerical CHSH means with errors printed together in the main text of four identified papers. These are aggregate measurements. The two Feng pairs were known when the primary weight was fixed. No blind experimental validation is claimed. Use the same distant party for each score, align signs with positive violations, and interpret the setting averages as the uniform CHSH scores with an independent second request. That interpretation is conditional on the experimental sampling.

The optical column gives the ideal optical prediction minus the reported mean for each stage. The primary margin subtracts $2\sqrt{10}/3$ from the first score weighted by 1/3 plus the second weighted by 2/3. The last column also moves both observations down by twice their own quoted errors.

| Source and setting | First | Second | Optical residuals | Primary margin | After shift |
|---|---:|---:|---:|---:|---:|
| [Schiavon et al.](https://arxiv.org/pdf/1611.02430#page=4) 1.049 | 2.125 ± .003 | 2.096 ± .003 | +.0007, +.0231 | −.0025 | −.0085 |
| Same study, 1.053 | 2.114 ± .003 | 2.064 ± .003 | +.0215, +.0502 | −.0275 | −.0335 |
| [Hu et al.](https://inspirehep.net/files/5e4ad93cb4a93d7fd216089614ad1971#page=4) 18.4° | 2.20 ± .02 | 2.17 ± .02 | +.0648, +.0914 | +.0718 | +.0318 |
| [Feng et al.](https://arxiv.org/pdf/1912.02979#page=4) 0.8 | 2.214 ± .011 | 2.168 ± .007 | +.0487, +.0947 | +.0751 | +.0585 |
| Same study, 0.96 | 2.028 ± .024 | 2.047 ± .020 | +.0423, +.0233 | −.0675 | −.1102 |
| [Xiao et al.](https://arxiv.org/pdf/2212.03815#page=4) cases 1 and 2 | 2.0451 ± .0015 | 2.0676 ± .0014 | −.0070, +.0148 | −.0481 | −.0510 |
| Same study, cases 1 and 3 | 2.1056 ± .0013 | 2.0927 ± .0013 | −.0023, +.0179 | −.0112 | −.0138 |

The two scores reuse outcomes. With marginal standard errors $s_1,s_2$ and unknown covariance, the weighted standard error can range from $|w s_1-(1-w)s_2|$ to $w s_1+(1-w)s_2$. We use the upper endpoint for sensitivity. The rectangles carry no joint confidence guarantee. Counting errors do not cover systematic optical faults, selection or source drift. None of the seven means beats the equal-weight record bound or the broader 0.47 comparison in the [plan](plan.md).

## Why a double violation is insufficient here

For two of the rows, the nominal numbers would challenge a mixture of a classical record and a first answer physically fixed at the prior if the timing and independence conditions held. That restriction is stronger than allowing a first-stage quantum interaction whose CHSH score is at most two.

[Three constructions](imitate.py) each reach or exceed both central coordinates in all seven rows. They use the common measurement axes within each preparation and the [Bell-pair devices](bounds.md). Neither output is selected by the observed score.

| Strategy fixed after seeing the table | First | Second |
|---|---:|---:|
| A record after request zero, retained spin at strength 0.6 after request one, distant squared projection 2/3 | 2.232421 | 2.192798 |
| 41% single measurements with requested projection 0.9, otherwise a first score of two at strength $1/\sqrt2$ | 2.223690 | 2.198972 |
| 45% of preparations at the second-score boundary, otherwise at the first-score boundary | 2.258470 | 2.227817 |

For each row and each coordinate, flip the corresponding output with probability $(1-\text{observed}/\text{constructed})/2$. This uses two adjustable inputs per pair. For example, on Feng's 0.8 pair the last construction requires 0.009845 and 0.013425. The first flip acts on the reported sign after the weak interaction. It leaves the quantum state handed on to the second device unchanged. Even moving both scores up by two quoted errors in every row leaves the last construction feasible with the same mixture and refitted flips. The other two constructions lose the Hu and Feng 0.8 rectangles.

This is conditional feasibility for two averages per point. We have not matched the joint outcome tables, the independently set optics or a common detector calibration. The fitted flips do not measure actual error rates. The possibility of recycling Bell violations by mixing strategies has earlier roots in [Steffinlongo and Tavakoli](https://arxiv.org/abs/2202.05007). No priority claim is intended.

## Source and timing audit

* **Schiavon.** Equations 6 and 7 predict $2\sqrt2\sin^2\epsilon$ and $\sqrt2(1+\cos\epsilon)$. Keep the two Fig. 4 series of eight and five runs separate. Vary each phase by 0.002 radians. The apparatus used 16 successive configurations per pair of scores and 30-second acquisitions. A scan does not demonstrate a fresh late choice on each trial.
* **Hu.** The optical factors are $G=\cos(2\theta)$ and $F=\sin(2\theta)$, giving $2\sqrt2 G$ and $\sqrt2(1+F)$. Pages 3–4 explain that the final coincidence readout supplies the first outcome. The earlier physical interaction alone does not demonstrate a sealed answer before choosing the second setting.
* **Feng.** For $G\le0.8$ use $F=\sqrt{1-G^2}$ in the same pair of predictions. For larger $G$ follow the paper's optimization. With $u=\cos\gamma,v=\sin\gamma$, equalize $2G(u+v)$ and $2\sqrt{(u^2+Fv^2)^2+(v^2+Fu^2)^2}$ after optimizing the second angle. This is the ideal protocol. Actual retarder errors and loss are not covered. The reported scores alone cannot certify trial-by-trial timing.
* **Xiao.** Use the maximally entangled predictions on page 2. The case-one scores are $2(\cos\phi+\sin\phi),2\sin\phi$. Mix with $(0,2\sqrt2)$ at $\phi=75°$ and case-one fraction $0.83207\pm0.0015$, or with $(2\cos\theta,\sin\theta+2\cos\theta)$ at $\phi=71.57°$, $\theta=18.43°$ and fraction $0.3256\pm0.0012$. Keep the optical filter proportions separate from independent random assignment after the first answer.

Each [record](photons.json) keeps the shift at the endpoints of a supplied setting error separately. No zero shift from an absent setting error should be read as zero physical uncertainty. These papers do not supply the required masked challenge, randomized erasures, complete heralded defaults and trial-level timing evidence for our test.

## Checking both complete strength plots

[Figure input](figure.csv) lists every pair of error caps in Hu and Feng Fig. 4. Three pairs repeat the text. Their centers agree within the stated readout and rounding allowances. The remaining symbols are supplemental evidence. Five more clear the primary arithmetic comparison even after two conservative errors and the reading allowance. None of those clears the broader 0.47 comparison after that shift.

Hu's first plotted symbol gives **2.000°** from its horizontal position. The caption and text say **4°**. Keep the 4° assignment first. The extracted scores are about 2.775 and 1.428. At 4° the ideal pair is 2.801 and 1.611. At 2° it is 2.822 and 1.513. The alternative helps the second residual and worsens the first. We cannot assign the actual setting from the discrepancy alone.
