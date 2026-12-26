# Can the same external field shift both levels without shifting the clock?

[Direct Maxwell derivation](tensor.md) · [Actions and curvature terms](action.md) · [Review of the bound clock](clock.md) · [Results and reproduction](runs.md)

**Yes, in the scalar doublet at a specific spatial frequency.** In the Breit frame the two signed energy shifts coincide at a transfer between 0.06032937499016 and 0.06032937499017. Both are positive. Their difference vanishes. The static source is imposed, the clock has a nonzero flat gap, and this calculation concerns the derivative at zero field strength.

The second result concerns a **different system**. For a Coulomb singlet of two point Dirac fields the direct Maxwell stress gives **one inverse power** of $\nu$ in the disputed photon term. At equal mass and $z=0.25$ the photon contribution is $+2.421514$, the matter contribution $+0.198889$ and the total $+2.620403$. The [printed Eq. 33](https://arxiv.org/pdf/2412.09664#page=6) gives $-89.364747$ for the total in these conventions. The formula within this calculation is determined. A correction to the paper remains unconfirmed.

## What was held fixed?

* The [Coulomb control](../coulomb.md) keeps the finite electric self fields after subtracting their local divergent contacts. The [first failed comparison](../discrepancy.json) remains part of the evidence.
* The [bound clock](../../clock/README.md) keeps the 0.20 and 0.80 masses, rest calibration 0.98, mixing 0.01 and common curvature coefficient 1/2. Neither level gets a separate clock term. The [neutral exchange experiment](../../clock/response/README.md) has a different physical source.
* The [protocol](protocol.md) and [receipt](forecast-push.json) precede the [first reduction](results.json). The low-transfer error exceeded 0.01. The [refinement](refinement.md), [receipt](refinement-push.json) and [second reduction](refined.json) separate the field remainder from the lattice bias.

The [finite-grid derivative](refine.py) locates the main discrepancy in the grid spacing. Weakening the field alone left the error at 0.01142. At 144 sites per period the worst error fell to 0.00512. The two sides of the continuum zero give opposite signs on both grids.

## Check the records

From the repository root, the portable archive checks reconstruct the tensor projections and the parity differences. They also recompute the two endpoint signs in decimal arithmetic.

~~~sh
python3 -S -m simulator.lab verify maxwell-clock.v1 maxwell-pitch.v1
~~~

The [electric integrals](electric.py), [interval enclosure](interval.py) and [finite grid derivative](refine.py) run in the full research environment. The portable check reads their records. These are mathematical checks with external sources. No new measurement, shared physical law or independent simplification has been established.
