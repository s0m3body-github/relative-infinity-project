# Can moving matter and its light share one spatial law?

[Directional test and signed gravity follow-up](observations.md)

**Relative Infinity™ · 25 December 2026** · [Equations](derivation.md) · [Bound over beam directions](directions.md) · [Six protocols, evidence and reproduction](runs.md)

**A moving ground-state ion revealed a problem invisible in the original rest tests.** A continuum ion can lose energy to a short-wavelength lattice photon even when its internal state never changes. We found such a solution at a measured bismuth speed. The model permits this transfer kinematically. We have no measured rate for that channel.

Using the same spatial difference for the ion and the light removes that channel for two candidate laws. The proof covers every momentum on the periodic lattice. But the new law also limits how fast a heavy ion can move. A coarse grid cannot even prepare the observed beam. A finer grid changes the relation between speed, energy and the frequency of a transition. We used one laser product and two lifetimes to constrain that change.

## What the three measurements say

The table gives the improved shared law at $h=2^{-20}$ reduced electron Compton lengths, on a grid axis at the central test masses. The stationary scale is supplied separately. The SR column uses those same inputs. Signed differences are prediction minus measured central value, divided by the combined error.

| Laboratory observable | Measured | SR | Shared law | Signed errors |
|---|---:|---:|---:|---:|
| Lithium-7 ion, laser product shift in ppb | $1.4745\pm2.3003$ | 0 | −0.00113 | −0.641 |
| Hydrogen-like bismuth, µs | $566.7\pm2.2\pm1.3$ | 566.015 | 566.723 | +0.009 |
| Lithium-like bismuth, ms | $118.1\pm1.4\pm1.3$ | 116.320 | 116.465 | −0.593 |

The [lithium experiment](https://arxiv.org/pdf/1409.7951#page=4) provides four optical frequencies. Their ratio selects the velocity class, their normalized geometric mean tests the clock. We keep the original zero-covariance reduction. In [Hannen et al., Eqs. 7–9 and Table 2](https://arxiv.org/pdf/1812.05983#page=10) the two errors on the laboratory lifetime are statistical and systematic. We used the electron cooler for speed and independent **theoretical** rest lifetimes of $399.01\pm0.19$ µs and $82.0\pm1.4$ ms. The screen uses twice the quadrature sum including the propagated rest and cooler errors. The [input record](bismuth.json) distinguishes those scales from the transformed measured values. The ion speed conversion already assumes SR. We approximate constant-speed ring motion by a local inertial beam and assume isotropic unpolarized radiation.

The grid spacings below were sampled before the [continuous bound](directions.md). The bound gives sufficient conditions for every beam direction on the branch reached from rest, at the central speeds, across the stated mass ranges. It covers the soft lithium product and both specified bismuth couplings, including a finite-gap allowance for bismuth.

| Common spatial difference | Sufficient pitch | Failure at twice that pitch on the axis |
|---|---:|---|
| Original nearest difference | $h\le 2^{-24}$ | Lithium predicts −4.866 ppb, missing by −2.76 errors |
| Improved difference | $h\le 2^{-20}$ | Hydrogen-like bismuth predicts 577.895 µs, missing by +4.36 errors |

The improved rule admits a **16 times coarser certified pitch** on this dyadic grid. These are sufficient ranges, with failures at adjacent tested values. They are conditional on the ion model and the historical data used to choose the ranges. Neither establishes a physical spacing of the universe. Both SR and the fine models pass. Small residuals here provide no evidence that one outperforms SR.

## Why the radiation rule matters

**A test that separates two couplings.** Both interactions give the same four stationary H and He⁺ decisions. Both retain 14 of 15 hydrogen scans at the independent beat speed and 15 of 15 at nominal energy. The control using the laboratory frequency in the interaction nevertheless predicts only 240.89 µs and 49.51 ms for bismuth. Coupling to the frequency seen by the moving atom gives 566.01 µs and 116.32 ms with continuum matter. The high beam speed separates alternatives that slow atoms barely distinguish. This is a retrospective check of a supplied dipole model.

**A failed extrapolation.** On the original lattice, photons near a zone face have phase speed as low as $2/\pi$. The bismuth ions move at about 0.70926. At unit pitch a ground ion can conserve both energy and translation momentum while emitting a photon. At one bismuth speed the axial solution has $hk=2.77177$. The improved photon lattice raises the speed floor to $7/(3\pi)$ but fails the same test at 0.8. Raising the floor to one by a further change instead produces peak group speed 1.289. A group velocity is not a measurement of a signal front. [Hard channels](emitter-ring.json) · [Propagation controls](emitter-limit.json)

**A stronger remedy under explicit assumptions.** For the two concave symbols let $\omega$ be the photon frequency and give the whole ion the energy $E_M(p)=\sqrt{M^2+\omega(p)^2}$. The triangle inequality on the periodic zone and the strictly subunit slope of the massive energy as a function of $\omega$ imply

$$
E_M(p)-E_M(p-k)<\omega(k)
$$

for every nonzero photon. Conservation rules out this particular loss mechanism. The proof needs the same spatial law for both participants. A third, convex choice fails the test. The next question is whether a **composite** ion made of interacting constituents has the assumed centre-of-mass law.

## What carries over to QED and gravity?

One derivative change suppresses a directional lifetime error and the leading logarithmic spacing error in a regulated one-loop magnetic moment integral. The [calculation](derivation.md) imports the light-front two-particle state and charge from established physics. The electron and photon terms in the forward spin-flip stress insertion cancel under the chosen rule. Their separate signs and their finite-transfer limits were checked. This leaves the origin of the quantum interaction and a conserved stress tensor for the full system open.

The remote clock calculation uses the simulator's [stationary exterior](../../../../simulator/world.py). It tests frequency and lifetime consistency with a supplied gravitational field. Neither the source of that field nor orbital radiation follows from these calculations. The [individual relativity register](../../../../synthesis/relativity/individual/README.md), [QED targets](../../../electromagnetism/hajduch_qed.md) and [microwave discrepancies](../../../../synthesis/consolidation/world/relational/reflector/microwave.md) keep their previous assessments.

## Does a composite ion follow this rule?

The [first bound-pair test](bound.md) rules out a simple on-site attraction as a derivation of the assumed collective motion. Its inertial mass is too large. Allowing the pair to hop together fixes the rest curvature and forces a corresponding two-body electric current, but the internal rates still disagree in motion.

The [lattice comparison](transport/README.md) measures errors against a covariant scalar continuum with relativistic motion built in. It tests the two mass derivatives and an independent change in binding strength. The [charge test in two frames](transport/transfer.md) separates the effect of shifting a pole from that of changing its electromagnetic vertex. The [metric calculation](transport/stress/README.md) measures a signed splitting under two specified couplings. The [planar and Coulomb controls](transport/stress/transverse/README.md) test pressure balance separately from pole stability.

The next test is to transport binding energy in a dynamical field. Require its stress to account for recoil, both constituent clock shifts, current conservation and the response to a weak external field. Retain the failed pitches and both contact laws as controls. A different dispersion for each atom would add independent assumptions to the [simulator inventory](../../../../synthesis/consolidation/world/relational/inventory.json).
