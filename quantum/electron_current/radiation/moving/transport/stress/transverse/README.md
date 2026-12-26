# Can a pressure moment diagnose an unstable mode?

[Scalar derivation](scalar.md) · [Coulomb calculation](coulomb.md) · [Trials and discrepancies](runs.md) · [Signed results](evidence.json) · [Contract](../../../../../../../simulator/lab/specs/transverse-stress.v1.json)

**The sign fails as a general stability test.** A change in the scalar coupling to external curvature reverses the pressure moment without moving the poles. A separate kinetic subtraction introduces an unstable mode while allowing either sign. The [original lattice correction](../../README.md) has no independent D-term in one spatial dimension. These examples separate spectral instability, stress balance and the choice of metric coupling. [Czarnecki, Liu and Reza](https://arxiv.org/abs/2309.10994) already show why stability alone cannot fix the sign.

## Two spatial dimensions

In the rest frame of the average momentum, a probe transferring momentum along the first axis leaves an independent stress across the second axis. The D-term measures its leading quadratic response. Equivalently, for the pressure convention used here, $D(0)$ is twice the bound mass times the integral of pressure weighted by squared radius. Unlike the total pressure integral, this weighted integral can resolve a redistribution.

| Planar contact bubble | Additional pole in squared energy | Minimal $D(0)$ | Improved $D(0)$ |
| --- | ---: | ---: | ---: |
| Original planar kernel | None below threshold | −5.411204 | +1.205602 |
| Kinetic subtraction of 1% of the pole slope | −15.911870 | −5.455761 | +1.227881 |

The second row is a formal test of the surviving massive branch in an unstable model. All four resolved total pressures integrate to zero within the declared tolerance. Omitting the binding stress leaves an integral near −0.10. The full tensor, the contact subtraction and the independent reduced calculation are in [the derivation](scalar.md). This comparison changes the dimension and specifies a new covariant subtraction. It cannot supply a missing transverse component to the earlier lattice calculation.

## Three spatial dimensions

The [Coulomb control](coulomb.md) uses two distinguishable point fermions with opposite charges. At leading nonrelativistic order their stable ground state gives $D(0)=3$ for equal masses and $5.25$ for a four-to-one ratio. These are known predictions of [Freese’s hydrogen analysis, Eq. 41](https://arxiv.org/pdf/2412.09664#page=7). The field and matter stresses must both be retained. Allowing a higher-dimension coupling to curvature can reverse the sign again. The operator restriction matters as much as the particle type.

**A finite-transfer discrepancy remains open.** Our implementation of the printed Eq. 33 disagrees with the stress integral even though the forward value agrees with Eq. 41. We retained the [failed comparison](discrepancy.json) and registered a [separate check](challenge.md). A proposed change of one power in that expression agrees with a spatial eigenstate calculation and two integral evaluations on the additional inputs. This is a reproducible question for independent review. There is no confirmation from the paper’s author here.

These are continuum model calculations and tests against published theory. They add no measured case, fundamental interaction derived from Relative Infinity, or experimental parity credit.
