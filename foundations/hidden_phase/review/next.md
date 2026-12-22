# What would close the full-interval bound?

[Review index](README.md) · [Current proof](../paper.md) · [Propose a proof or counterexample](https://github.com/s0m3body-github/relative-infinity-project/issues/new?template=hidden-phase.md)

**New proposal for review.** The [uniform aperture argument](uniform.md) approaches this via the scattering matrix at zero. The [review question](question.md) identifies the steps to check. A uniform vanishing error with a continuous shift would give the [full coefficient](coefficient.md). The following fixed-error target remains sufficient for the growth order alone.

## One sufficient target for a specialist

For every initial phase in the closed interval, ask whether the right-cone aperture record is within 0.005 of a translated profile after **one common time**, with a common finite bound on the absolute shifts. Only that fixed tolerance is required. Neither a sharp rate nor a continuous choice of offsets is necessary for this argument.

Here is why it would suffice. On the compact profile parameter range take a common spatial Lipschitz bound L. Cover the profiles in the supremum norm by finitely many sets of diameter 0.002. Divide the bounded displacement range into bins of width 0.002/L. Divide the velocity interval into bins of width 0.002/(LT). Inside one combined bin the late readings differ by at most

$$
2(0.005)+0.002+0.002+0.002=0.016<0.02.
$$

The three smaller terms pay separately for shape, shift and velocity. Continuity on the fixed earlier time interval permits a finite further subdivision independent of T. Only the velocity partition grows with T. This would give at most a constant times T labels and match the [lower order](history.md) throughout the full phase interval.

**The missing step is uniform control of the aperture record.** The individual scattering estimate used in [Section 6](../paper.md#6-from-two-poles-to-one-measured-pulse) allows preparation-dependent constants. Compactness alone does not turn a countable closed cover into a finite subcover. A useful way forward would be to bound the dressed right-pole norming constants above and away from zero and control the remainder locally uniformly in the initial phase, including the continuous spectral contribution. The root count alone supplies neither estimate. A counterexample to this sufficient condition would still leave other routes to the upper bound.

## The receiver at phase index 14

In the sampled branch, the speed at index 14 is about 0.07651116537. The exact matched speed must be used for an infinite-horizon assertion. An arbitrarily small fixed speed error eventually changes the observed displacement without bound. At zero offset the matched reading could also fall below the required contrast.

Can one bound the asymptotic shift there, or establish that this particular speed is a density point of an appropriate compact speed image in Section 10? The almost-everywhere result does not decide the question for a nominated speed.

## What the spectral samples can test

The [sampled branch](data/branch.json) uses separation 12 and phase index j in units of π/16. It contains 257 evenly spaced indices from 13 to 15 plus distinct points from the two sequences 14 ± 4⁻ᵏ, k = 0 through 8. The total is 267. The columns a and h describe the zero with positive h. Reflection gives the right-moving partner at negative h. The speed column records the positive magnitude. The inner fraction is the prediction within six rest-coordinate units on either side, divided by 2.4.

The [numerical replay](replay.py) solves the two packet transfer equations together and continues their affine combination in the cosine of phase. It compares angles, rapidities, charges, speeds, local derivatives and inner fractions to the table. The sparse direct residuals in the archive came from a separate propagation of the whole initial profile. They are retained for comparison. Sampled positive slopes do not establish strict monotonicity on the continuum.

The [earlier bounded search](data/survey.json) used a different phase convention, mπ/128. It flagged m = 99, 107, 36, 76, 92 and 157. Its zero-offset profile estimates omit formation shifts, interference and radiation. The later contour proof concerns only the stated interval, and does not certify the proposed stationary merger near j = 11.333584.

## A prospective detector comparison

Use the same compact packets for linear Dirac and massive Thirring evolution. Nest 33, 65, 129 and 257 phases. At laboratory times 400, 800, 1600, 3200 and 6400 retain the fixed central window, the moving reference window and every site 12k in the right cone from 0.04t to 0.11t. Use radius 12 and reporting deadlines 1.11t + 12. Keep simultaneous snapshots separate from cumulative records. Retain the primary one-percentage-point tolerance and the 0.5 and 2 pp alternatives. Approach the moving reference speed geometrically as well.

This is a proposed test. A finite set of preparations eventually has a finite label ceiling. Even perfect agreement on those grids cannot establish the continuum upper bound.
