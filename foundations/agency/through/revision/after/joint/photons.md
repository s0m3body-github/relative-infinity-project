# Can changing the photon pair alone explain the 25 readings?

[Main question](README.md) · [Data](foletto.csv) · [Signed comparisons](optics.json) · [Source constraints](source.json) · [Continuous check](box.json)

## What was measured

Foletto and colleagues measured a sequence of polarization filters on one side of an entangled pair. [Table IV, page 7](https://arxiv.org/pdf/1906.07412v2#page=7) lists 21 histories including the start. It gives nine CHSH scores $S$ and sixteen entanglement witnesses $W$. Four histories have both. Here $W$ is a witness, distinct from the distant sign in the [two-action proposal](bound.md). The [transcription](foletto.csv) uses the measurement basis followed by the outcome. A blank is an unreported observation.

The [apparatus and results, pages 4–5](https://arxiv.org/pdf/1906.07412v2#page=4) describe one selected path at a time, 20 s exposures, a ±1 ns coincidence window, efficiencies of roughly 1% and 8%, and initial $ZZ,XX$ visibilities of 99% and 98%. Plate settings depend on prior outcomes and the selected stopping step. This experiment supplies conditional observations. It cannot provide the proposed test's common distant sign with every launch retained. The quoted errors propagate photon counting statistics. Alignment, extinction, setting-dependent losses, drift and other systematic effects need separate controls. The paper discusses several such effects.

## Reconstructing the history

The initial ideal state is $(|00\rangle+|11\rangle)/\sqrt2$. In the selected basis the filter has amplitudes $\cos\mu,\sin\mu$ for the selected and other eigenstates. The three sharpness angles are 0.34, 0.19 and 0 radians. Undo Alice's rotation after each step and **accumulate** Bob's rotations according to [Appendix A, Eq. A7](https://arxiv.org/pdf/1906.07412v2#page=6). In those bases let $Z_2,X_2$ denote the two conditional correlations. Then

$$
S=2\cos(2\mu)(\sin\theta\, Z_2+\cos\theta\, X_2),
\qquad W=1-Z_2-X_2 .
$$

[The reconstruction](optics.py) propagates the matrices, independently computes the pure-state Schmidt recursion and keeps a wrong absolute-angle reading as an adverse control. It also tries a source with independent Pauli flips consistent with the two reported visibilities. Those visibilities do not identify a unique noise channel. Each residual in the [record](optics.json) is prediction minus observation. The printed theory, unrounded pure-state recursion and rounded plate model each fall within twice the printed counting errors for only 1 of 25 readings. The illustrative calibrated source reaches 4 of 25. For the latter, 10 intervals formed from sampled extremes intersect the corresponding two-error bands. These separate intersections need not share settings.

The first score is $2.15\pm0.01$ against 2.16632 from the calibrated example. After the first Z measurement the same model gives 2.16584 following either sign. The measured scores are $2.13\pm0.01$ and $2.07\pm0.01$. The positive-minus-negative difference of 0.06 leaves 0.01 even after moving both values by twice their quoted errors and by 0.005 each for central-value rounding. Two witness contrasts also remain, −0.06 on Z then X− and −0.10 on X then Z−. These are descriptive discrepancies without a multiple-testing claim.

For the four paired observations at $\theta=0.87$, fixing $W$ implies

$$
2(\cos\theta-W\sin\theta)\le S\le 2(\sin\theta-W\cos\theta).
$$

This follows by allowing each correlation to range up to one. The two X-first central pairs miss by 0.01201 below and 0.05438 above. All four rectangles at one quoted error intersect the allowed band. This local consistency test leaves open whether **one source** can produce all histories.

## Eliminating every common input under the stated filters

Use an arbitrary two-qubit density operator. The real filters and rotations pull each observable back to products of $I,Z,X$ on the two sites. The nine expectations in that order have first entry one and all remaining entries in $[-1,1]$. Components containing $Y$ drop out. For each history compute its probability operator $P$ and its unnormalized observable $F$. A reading $y$ with printed error $\sigma$ gives two necessary inequalities. With $e=2\sigma+0.005$, they are

$$
\langle F-(y+e)P\rangle\le0,\qquad
\langle (y-e)P-F\rangle\le0 .
$$

We also impose nonnegative joint probabilities for the four pairs of local axes. The calibrated variant adds $ZZ,XX$ within 0.005 of 0.99 and 0.98, treating visibility as a signed correlation near the intended maximum. The free variant discards both constraints. No covariance or likelihood model is needed for this rectangular compatibility question.

[The search](source.py) chooses nonnegative multipliers summing to one. Independently of the search's optimizer, directly add the weighted left sides. If the combined coefficients are $d_0,\dots,d_8$, a positive $d_0-\sum_{i>0}|d_i|$ contradicts the inequalities for **any** input state. A nonpositive result is inconclusive. The [weights and sums](source.json) give these lower bounds at the printed settings.

| Included readings | With two calibrations | Free input |
|---|---:|---:|
| First only | −0.005000 | −0.023226 |
| Through second stop | +0.007050 | −0.002717 |
| All three stops | +0.007050 | +0.002827 |

The calibrated certificate uses just the two second-stop Z scores, the two calibration lower bounds and positivity of one Z pair probability. At the final stop even the free-source exclusion survives deleting any single reading at nominal settings. Widening every band to three errors plus 0.005 removes the free-source certificate. The residuals and these weighted margins are different quantities. None is a significance in standard deviations.

## Checking all intermediate settings

In [the continuous test](box.py) vary both weak angles, the magnitudes 0.63 and 0.32 of the last X rotations, and Bob's 1.01 and 0.87 CHSH angles, each by ±0.005 radian independently. Opposite signed angles remain opposite. Exact multiples of $\pi/4$ and the final sharp filter stay fixed. Other final angles affect only unobserved CHSH values. This models rounding with shared settings. It does not cover independent offsets on every path. The earlier [corner sensitivity](optics.py) instead moves the signed rotations by a common additive offset and includes source changes.

In each box hold the free-input multipliers fixed at the center. For each variable use half the difference of the two axial endpoint coefficient vectors as its linear term on $[-1,1]$. The minimum over the resulting affine approximation and all bounded moments occurs at a box vertex. Subtract the following conservative remainder.

* A signed reading constraint is the expectation of $K^\dagger (M-sI)K$ up to sign. The preceding rotations and filters are contractions. For total step $z$ in the angles entering $K$, the directional first and second derivative norms of $K$ are at most $z,z^2$ by the product rule.
* $\|M-sI\|\le6$. For a total step $a$ in the current measurement angles, the derivative norms of $M$ are bounded by $6a,12a^2$ using the trigonometric formula above. The witness is constant. The directional second derivative of the full product is bounded by $24(z+a)^2$.
* For each constraint with relevant half-widths $h_i$, Taylor expansion costs at most $12(\sum h_i)^2$. Using the axial differences in place of exact derivatives adds at most $12\sum h_i^2$. Weight these two terms by the same nonnegative multipliers. Bound constant constraints with zero remainder.

The [328 terminal boxes](box.json) leave no unresolved region. The smallest lower bound after subtraction is $1.71\times10^{-6}$, with a numerical acceptance floor of $10^{-8}$. This is a floating-point check with an analytic interpolation bound. The [replay](review.py) also checks the pulled-back operators by direct propagation on nine spanning product inputs.

**Consequence.** Under these conditions, changing only a stationary pair source cannot repair the ideal apparatus description. Distinguish path-dependent transmission, interferometer alignment and acquisition drift with time-stamped calibration counts and settings in both sign orders. The result gives no evidence that quantum mechanics fails or that a human observer changes the law. This is a retrospective apparatus check. The project has no independent Hajduch prediction for these 25 readings.
