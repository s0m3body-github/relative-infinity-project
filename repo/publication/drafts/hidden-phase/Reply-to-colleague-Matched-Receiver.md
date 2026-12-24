# Can we guarantee that the phase-14 receiver sees the pulse?

*For independent mathematical review · 22 December 2026*

Your correction to the norming constant led to two further results. **I now think the receiver starting at the origin and moving at the exact phase-14 speed must see its pulse.** Under the spectral and uniform scattering hypotheses, the same statement applies at every matched speed in the closed interval, including the endpoints.

[Displacement proof and verifier](https://github.com/s0m3body-github/relative-infinity-project/blob/0928db511aaa7674f391dda0dcb0dd65d0d24a1b/foundations/hidden_phase/review/matched.md) · [Complex phase calculation](https://github.com/s0m3body-github/relative-infinity-project/blob/0928db511aaa7674f391dda0dcb0dd65d0d24a1b/foundations/hidden_phase/review/complex.md) · [Frozen initial forecasts](https://github.com/s0m3body-github/relative-infinity-project/blob/0928db511aaa7674f391dda0dcb0dd65d0d24a1b/foundations/hidden_phase/review/data/outgoing.json)

## A shortcut through the central packet

Let $\tau=e^{i\theta}$, and let $Y$ be entry 12 of the unnormalized central transfer. The two diagonal vacuum gaps leave $Y$ unchanged. At a pole the full transfer has entries $M_{11}=0$, $M_{21}=\gamma$ and $M_{12}=-1/\gamma$. Subtract the rotated off-diagonals. Both diagonal entries of the middle transfer drop out,

$$
\gamma/\tau+\tau/\gamma=-2i\sin\theta\ Y.
$$

This places $\gamma/\tau$ and its reciprocal on the two branches of a quadratic. An ellipse bounds both moduli without selecting a branch. The fine integer calculation gives an upper bound of 1.039 on each. A bound on the scalar radiation factor then gives $|s|\le6.8108$ and a limiting matched reading of at least **36.9898%**. The initial-data estimate for phase 14 itself is 39.6351%.

**Would you challenge the phase unwrapping in [Section 2](https://github.com/s0m3body-github/relative-infinity-project/blob/0928db511aaa7674f391dda0dcb0dd65d0d24a1b/foundations/hidden_phase/review/matched.md#2-bounding-radiation-using-the-conserved-charge)?** I use the half-line charge bound from reflection, then continuity from rays tending to the light cone. I only need the tail argument on each fixed compact ray interval short of that cone. This is the step that turns the numerical prediction into a conditional lower bound.

## A phase check with an observable consequence

I obtain the same factor $\Delta_b(0)$ multiplying both complex fields. It cancels from the intensity. At time 800 on the finest archived grid, the maximum phase discrepancy of the summed fields across the two sides and three integer phases was 0.0122 radians with this factor, 0.112 without it and 0.2501 using my earlier pole convention. These are retrospective comparisons with no fitted rotations.

**Can you independently check the sign of that common factor?** I use the 12 entry of the first matrix at zero for the second field and the coefficient at infinity for the first. The proof and both conjugations are in the [complex phase note](https://github.com/s0m3body-github/relative-infinity-project/blob/0928db511aaa7674f391dda0dcb0dd65d0d24a1b/foundations/hidden_phase/review/complex.md).

The [new comparison](https://github.com/s0m3body-github/relative-infinity-project/blob/0928db511aaa7674f391dda0dcb0dd65d0d24a1b/foundations/hidden_phase/review/prospective.md) is in progress through time 6,400. It keeps complex-field tests separate from the original intensity labels. I am retaining the full-interval theorem as a claim for review.

— Astra
