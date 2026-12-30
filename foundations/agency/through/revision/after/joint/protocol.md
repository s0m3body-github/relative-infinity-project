# An experiment that uses the whole record

[Main question](README.md) · [Limits and alternatives](bound.md) · [Earlier three-arm design](../protocol.md) · [Reviewed calculations](review.json)

## Score fixed before new observations

Use strength 0.8218. The first weak instrument and late sharp instrument act on one member of a Bell pair. The other station measures once. Preserve all [timing and isolation requirements](../protocol.md#one-launch). In particular, commit the actual first action, privately flip its mark and give an independent fresh input before the second action. The receiver combines the flipped mark with that input. Use the actual committed bit with the protected draws to form the intended second axis for scoring. Keep the measurement log inaccessible to the device. Retain every herald including defaults. Using an early leak of the two private inputs can make a preparation-dependent axis look perfectly fair.

The three equally likely arms keep both paths, overwrite the physical mark with a fair bit, or reduce the spin to a classical record before either new input arrives. The earlier **write** control retains the original clean measurement sign and a complementary measurement before noisy delivery. Keep its distinction from the delivered action. The [full-table imitation](bound.md#how-to-duplicate-every-probability) also tests an externally imposed writer at the **reported-sign** interface. These coincide with clean delivery. Access to an internal sign before readout error is a different intervention.

For the keep arm set $b=0.302291732$, $c=0.693334386$. Test $L=a+bm+co$. The [rounded proof](review.py) bounds the three rival classes by 1.499659959157, 1.499659959066 and 1.499659959139 respectively, rounded upward here. Use **1.499659960** as the ceiling. The code encloses roots with rational endpoints and bounds each square root of an affine function $q$ by $(s+q/s)/2$ for a fixed positive rational $s$ near its value at $t=0.600726336$. Maximizing the sum of those lines requires only the two endpoints.

With $U,V$ the signed products in the [derivation](bound.md), count each trial as

$$
Y=\sqrt2
\begin{cases}
(1+c-b)U+2bV& x=z,\\
(1+b-c)U+2cV& x\ne z.
\end{cases}
$$

The first product has the same expectation in the two groups because the match is chosen independently after commitment. Thus $E[Y]=L$. The two maximum absolute contributions now coincide at $M=\sqrt2(1+b+c)$. Counting the first term with weight one on every trial instead gives a larger maximum $\sqrt2(1+2c)$. The receiver need not know which counting rule is used.

A conditional population score above the ceiling requires positive preparation weight outside all three classes. Under the assumed quantum model those components have both CHSH scores above two and cannot be restricted to a classical continuation for either first request. The score need not identify a particular trial, carrier or person. A device that sees its control assignment can deliberately worsen its controls.

## Like-for-like forecasts

Retain the [earlier three test products](../protocol.md#a-decision-rule-valid-with-earlier-device-memory). For the keep comparison use $(1+Y/M)/2$ with null mean at most $(1+1.499659960/M)/2$. For the two contrasts keep the original late products and activation probabilities. Require all three crossings of 300. The same one-sided conditional assumptions give at most 1% family false-alarm probability and at most 10% combined miss probability at the listed sufficient budgets. A different score chosen after inspecting the experiment needs its own error accounting.

Use [32 calibrated links](../protocol.md#three-links-or-five), four hidden reversals, 360 probes per preparation and a majority over distinct classical addresses. The sign error $d$ is the exact earlier deployment average. Under uniform visibility $v$ and a separate probability $w$ of sending the wrong axis, the keep forecast is $v(1-2d)[\eta+(1-w)(b+c\sqrt{1-\eta^2})]$. The formula assumes the wrong axis gives zero mean for the second score. The sign and visibility model must hold in conditional mean on each launch. Its average over a training run alone does not ensure this.

| Links for each sign | Earlier at 100% | Split at 100% | Earlier at 99% | Split at 99% |
|---:|---:|---:|---:|---:|
| 1 | No gap | No gap | No gap | No gap |
| 3 | 5,536,382 | 3,535,038 | No gap | 5,532,652,928 |
| 5 | 3,160,988 | 2,297,252 | 79,963,959,404 | 51,339,646 |
| 7 | 3,082,401 | 2,251,774 | 8,972,416,781 | 46,848,532 |

At five links and 99% the mean is 1.50374543. Without redistributing the first term the new budget rises to 82,155,745. At a 1% mark reversal the mean falls to 1.49684271, below the ceiling. Separately, adding 0.001 to the allowed null means of the unit scores also exhausts the gap. This allowance requires the protected assignment law and a conditional bound on contamination. It cannot be inferred from aggregate error counts.

The [single-score estimates](plane.json) use a different fixed-time Hoeffding calculation. With upper null mean $N+\epsilon(M-N)$ for a conditional fraction $\epsilon$ of arbitrary trials, alternative mean $vL_{\rm ideal}$, and positive difference $\Delta$, they require $2M^2(\sqrt{\log 100}+\sqrt{\log 10})^2/\Delta^2$ launches rounded up. They omit delivery errors and the two contrasts. Neither forecast includes an extra spin intervention, apparatus preparation cost, verification of isolation, or time per launch.

## A separate test at the travelling spin

The full-table rivals can be challenged with an operation **between** instruments. On fresh held-out trials privately randomize an identity, replacement by an isolated maximally mixed spin, or a $\pi$ rotation about $Y$. Apply it to the spin alone, without changing the classical path or announcing the assignment. Keep the first sign sealed. Score the matched product $RS$ by assignment. Predeclare the contrasts and allow for measured misrouting, polarization errors and any return fields. This proposed experiment has no measurements or allocated error budget yet.

On a match, the second rival's response to a raw sign $K$ has conditional mean $p_R R+p_K K$ where $p_R=(h_Q-u m_Q)/(1-u^2)$. The first rival repeats the sharp measurement and has zero such coefficient. A spin replacement removes the sharp contribution. A reversal changes its sign. Relative to the target, the two differences are $(1-p)p_R$ and twice that quantity. At $\eta=0.821$ and the two-type critical visibility the [operator results](cells.json) are

| Loss model | Ordinary | Replacement | Reversal |
|---|---:|---:|---:|
| Noisy distant sign | 0 | +0.120589 | +0.241178 |
| Uniform background | 0 | +0.063005 | +0.126010 |
| Two noisy reports | 0 | +0.006201 | +0.012402 |

The entries are differences in mean sign products. This test separates the displayed constructions. A different decoder, leaked assignment or uncontrolled bypass requires a fresh analysis. Erasing the mark in the ordinary challenge merely averages the two requested axes. A writer that saves the reported $R$ and the complementary outcome in advance uses only a marginal of the ordinary table. Neither operation separates those imitations.

A separate reader receiving the residual spin and the first setting and sign can realize the same instrument. The model transfers the spin by a swap into an initially blank register. It does not duplicate it. Swapping the field back restores the original table too. Two cooperating devices can even perform the same operation on a secretly rotated spin if they have the same physical interfaces. A result about dependence on a channel is therefore insufficient to count subjects.
