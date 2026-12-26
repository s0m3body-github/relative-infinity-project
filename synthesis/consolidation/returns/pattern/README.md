# Can a travelling pattern carry its own clock?

[Observer proposal](../../../../foundations/Relative-Infinity-Observer-Proposal.md) · [Frozen growth forecast](growth-protocol.md). The forecast preserves the original relative path in its hashed text. Use the proposal link here for the current location.

**[From hidden phase to outgoing speed](compact/handoff.md)** · [Contour certificate](compact/certificate.md) · [Prediction cost](compact/aperture.md) · [Review package](../../../../repo/publication/drafts/hidden-phase/Compact-Contour-Audit.zip). The integer contour count isolates two simple roots for the proposed interval. The compact-packet argument gives a lower bound for the full array and matching rates on smaller families, subject to independent review.

**[When one detector loses the distinction](../../../../repo/publication/drafts/hidden-phase/Reply-on-temporary-indistinguishability.md)** · [Two observers and the frozen comparison](visibility.md). At one instant, two preparations give essentially the same central amount and differ by 28.91 percentage points in a displaced window. The central reading distinguishes them both earlier and later.

**[How many bits does a detector need?](../../../../repo/publication/drafts/hidden-phase/Reply-on-retained-information.md)** · [Working record](information.md). For continuously variable phase in the calibrated linear control, one-percentage-point accuracy requires two bits for the final central reading or five bits for all four readings. The nonlinear phase sweeps are pending.

**[Twelve predictions fixed before evolution](frozen.md)** · [Tests and collection](receivers.md) · [Reply on the two frequencies](../../../../repo/publication/drafts/hidden-phase/Reply-on-the-two-frequencies.md). The temporal results are retrospective. Two of the new spectra have unresolved cells. Retain all twelve preparations.

**[Where did the waves go?](packets.md)** With three separated packets, a change in relative phase redistributes the intensity. The first moving receivers distinguish narrow nonlinear peaks from the broadening linear wave. The first scalar run suggests two opposite frequencies may explain most of the energy discrepancy.

**[What frequency does it measure?](frequency.md)** · The completed [second review](second.json) found a stationary candidate in both windows for twelve of eighty settings. Independent Fourier results reported by a colleague agree closely for the two original widths. Those preparations had different starting energies. The [next study](runs.md#equal-energy-comparison) holds three integrated quantities fixed.

22 December 2026 · [Equations and assumptions](derivation.md) · [Five-study comparison](review.json) · [Experiments and reproduction](runs.md) · [Earlier algebraic clock](../README.md)

**What keeps the pattern together?** Imagine two waves that can pass through each other and continuously turn into each other. In the standing pattern more of the right-moving wave becomes left-moving on the right side. The opposite happens on the left. There is no wall. The two waves themselves supply the phase profile required to maintain the return flow. Local reversal and the way density changes phase are independent assumptions.

Here is a precise way to check that picture. The right-moving intensity $R$ obeys

$$
\partial_t R + \partial_x R=2m\,\mathrm{Im}(u^*v).
$$

On the exact rest profile the right side equals $-2m A^2\sin(2\phi)$. This is negative on the right and positive on the left. The left-moving intensity has the opposite source. The rest envelope therefore stays fixed even as the common phase advances. In the dilute exterior, $m=1$ gives the dispersion $\omega^2=1+k^2$. The interior rotates at $\omega=\cos a$ inside the gap, so its exterior tail decays as $\exp(-|x|\sin a)$. The nonlinear phase lets that tail join a finite core. Removing the nonlinearity makes the width of the same $a=0.60$ rest preparation grow by a factor of 8.43 in 44 units.

**What is moving?** The variables are two complex field amplitudes. We can follow their conserved norm, energy, momentum and phase separately. A common phase is invisible in a density snapshot. We need an actual comparison process to turn it into a clock. These equations already presume a time parameter and finite propagation speed. They give no independent physical scale for either one. Capacity might ultimately summarize a limit on local exchange, but this model has continuous amplitudes and no derived bound on the amount of work per region.

## Three interactions with identical rest shapes

Vary $d$, the share of the phase change due to the component moving in the same direction. At rest both intensities agree and this change is invisible. The travelling preparation fixes $Q=4a$ with $a=0.60$, $s=0.4$ and continuum speed $s/\sqrt{1+s^2}$. The evolution receives no speed command after launch. The phase column subtracts the usual moving-clock factor computed using the observed norm drift.

| Same-direction share | Relative clock difference | Inertial mass / rest energy | Energy flux integral minus momentum |
|---|---:|---:|---:|
| 0 | −0.000000335 | 1 | 0 |
| 1/3 | −0.042527 | 1.16398 | −0.16261 |
| 1 | −0.138275 | 1.49193 | −0.57095 |

[Motion score](motion.json) · [Transport and detector](motion.py) · [Independent reductions](motion_score.py)

The zero-share result agrees with zero within discretization error. Three requirements point to one choice in this restricted family. Local equality of energy flux and momentum for arbitrary preparations selects opposite-direction interaction alone. Then the inertial mass is the rest energy and the moving clock has the standard slowing factor. Requiring all pattern sizes to fall alike further selects a load acting on the reversal rate alone to first order. [Derivation](derivation.md). These are conditional restrictions on familiar nonlinear wave equations. An emergent theory would have to explain why the local interactions have this form.

## Three ways to disturb the pattern

* **Push and return.** Suddenly adding the desired momentum at rest adds zero work. The intact moving pulse would require 0.173984 energy units. The resulting norm and energy travel at 0.34518 and 0.39999. During a separate out-and-back test the final normalized absolute overlap with the original field is 0.854209 for instantaneous changes and 0.999780 with the same impulses spread uniformly over 48 units each. The corresponding last mesh changes are 0.000030 and 0.0000005. Absolute overlap ignores common phase. The outgoing clock residual with the longer drive is still +0.000277, with mesh change +0.000024. The negative-energy wake in the sudden case is a real limitation of the model. The driver is external. [Work, shape, clock and spectral controls](release.json)
* **Meet another pattern.** Send $a=0.60$ and $0.85$ pulses towards each other with opposite $s=\pm0.4$. For $d=0$ the right receiver sees an advance of +2.0192 at relative phase zero and +2.0198 at a quarter turn. Their difference is smaller than the mesh uncertainty. For $d=1/3$ the advance changes from +3.0998 to −3.1014 with last mesh changes below 0.002. Both pass the shape checks. The other two phases at $d=1/3$ and all four at $d=1$ fail the clean outgoing-pulse criterion for this receiver. Receiver sides label regions, with no identity assigned to either outgoing object. [Scattering comparison](collision.json)
* **Let a signal pass through.** The leading rule gives the same phase $Q/2$ whether the pattern approaches or recedes. For $a=0.60$, $q=0.40$ the three readings are 1.200019, 1.200007 and 1.199980 radians. The pattern acquires about +0.2000 radians relative to a matched undisturbed carrier. Propagation speed was fixed. This detector measures the amount crossed and cannot establish the tick rate. [Receiver evidence](probe.json) · [Exact cancellation](derivation.md#what-an-independent-passing-signal-reads)

## What transfers to measurements?

The [load test](fall.py) uses a prescribed field. At the example scale, reversal alone gives normalized acceleration 0.999949 against a weak-load limit of 1. Changing both coefficients gives 0.876983. These are numerical checks. The comparison with experiments below uses continuum limits, with no claim of parts-per-billion simulation accuracy.

We assumed the normalized carrier phase tracks an ion's optical transition and that a rubidium atom belongs to the same family. At each of three assumed rubidium-87 sizes, its mass sets the unit. The other two sizes follow from their masses using the same inertial law. The optical reference frequencies, beam preparation and standard optical transport remain inputs. The lithium tests use the published frequency products and the [earlier calibration and error assumptions](../../../../gravity/material_universality/exchange_clock/capacity/beam.md). The rubidium test uses the [isotope data](../../../../gravity/material_universality/data/earth_fall.csv).

| Measured combination | Observation | Opposite directions and reversal load | Reference | Signed residual in standard errors |
|---|---:|---:|---:|---:|
| [Heidelberg](https://www.nature.com/articles/nphys778), ppb | −0.15371 ± 0.26687 | 0 | 0 | +0.576 |
| [Darmstadt](https://arxiv.org/abs/1409.7951), ppb | +1.47448 ± 2.30031 | 0 | 0 | −0.641 |
| [Rb-85 minus Rb-87](https://arxiv.org/abs/2005.11624), units of $10^{-12}$ | +1.6 ± 1.8 statistical ± 3.4 systematic | 0 | 0 | −0.416 |

Only the above combination of six clears both two-error lithium cuts and the 1.96-error rubidium cut with quadrature uncertainty at all three tested scales. [All alternatives and controls](fall.json). This leaves continuous alternatives and untested scales. It does not derive atoms or improve the parity count.

## Do we have to prescribe the pattern?

We gave both directions the same real Gaussian, with no initial phase gradient. [Twelve matched runs](gaussian.json) retain the full readings and station assignments. The observed amount in the central interval determines the phase rate predicted for a stationary pulse. The observed phase comes from a separate fit. Both use the same evolving field. Here are the finest meshes at fixed total norm 2.4.

| Initial width | Central fraction at 112 | At 192 | At 192 without nonlinearity | Late shape overlap | Predicted angular rate | Observed angular rate |
|---|---:|---:|---:|---:|---:|---:|
| 1.4 | 89.57% | 89.20% | 9.84% | 0.99668 | 0.86018 | 0.86203 |
| 2.8 | 96.11% | 95.98% | 19.52% | 0.99927 | 0.83872 | 0.83884 |

The narrower example gives final fractions 0.892097, 0.891988 and 0.891960 with increasing resolution. The integrated right-moving conversion is +0.26808 on the left and −0.26808 on the right. The core still oscillates. At fixed total norm the initial width affects how much remains and therefore the frequency. This is evidence against automatic selection of one universal clock in this example. The Gaussian may already contain a solitary component. [Alternative preparations](formation.json) now include separated waves. Long-time stability remains open.

## Can outside observers read the clock?

The [emission comparison](emission.json) uses two freely propagating outputs coupled reciprocally to a separately prepared travelling wave. For opposite-direction interaction, initial size 0.60, launch parameter +0.4 and coupling 0.001 the two stationary detectors measure angular rates 1.219011 and 0.558801. Using those two slopes alone gives speed 0.371361 and phase rate 0.766318. Tracking the source gives 0.371357 and 0.766325. These are dimensionless model units. Replacing the interaction by the one-third alternative gives a reconstructed rate of 0.731241 against 0.731247 directly. Two detectors can measure alternative dynamics accurately, including a departure from the usual clock law.

At coupling 0.016 the leading example fails the undisturbed coasting comparison. At coupling 0.001 the sudden push produces phase curvature of 0.0981 radians against a 0.02 bound. Readout depends on preparation and can itself disturb the object. The next test is to apply the two receivers to a freely formed core, using no exact profile for launch or detector calibration.

## Where the explanation stops

The rest energy $4\sin(Q/4)$ varies continuously. Its derivative is the rest clock frequency in these units. There is no selection of discrete particle masses. The conserved norm has no demonstrated relation to electric charge. Two travelling directions provide no derivation of physical spin. The source of gravity, three-dimensional stability, entanglement and measurement probabilities remain open. The [next two studies](runs.md) separate forming a localized state from reading its phase at a distance. Even success in both would still require an independent bridge to actual matter.
