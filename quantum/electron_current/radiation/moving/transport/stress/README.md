# Can gravity reveal how binding energy is distributed?

**Follow-up.** A [single bound clock](clock/README.md) now supports coherent preparation and a switched receiver. The [source test](clock/source.md) finds a short-range interaction when the prescribed field is switched off.

[Independent lapse and strain test](../../observations.md#which-part-of-the-metric-sees-the-finite-pitch) · [Protocol](metric-protocol.md) · [Signed spectra](records/metric.json)

**Relative Infinity™ · 26 December 2026 · A mathematical experiment with an imposed gravitational field**

[Derivation](derivation.md) · [Evidence and reproduction](records/README.md) · [First forecast](protocol.md) · [Clock forecast](challenge.md) · [Final refinement](pitch.md) · [Binding transport](../README.md)

Consider two particles moving together in a ring. A weak periodic gravitational field mixes a wave travelling to the left with one travelling to the right. One standing wave has a crest at the origin. The other has a node. **Which one costs more energy?**

At the same masses, binding energy and charge, two allowed responses to the metric give different answers. With minimal coupling the ordering reverses as we increase spatial frequency. Adding a specified coupling to curvature keeps the same ordering at every finite transfer in the continuum. Flat-space motion and the total mass leave that coupling undetermined.

## The direct experiment

We fixed the source phase and computed both energies from the spatial wave operators. Each entry below gives the signed difference, even minus odd, divided by the unperturbed energy and field strength and extrapolated to zero strength. Units have $c=\hbar=1$ and total bare mass one. The masses are 0.2 and 0.8. The rest mass of the pair is 0.98.

| Transfer $Q$ | Minimal, continuum | Minimal, ring | Curvature coefficient 1/2, ring | Electric, continuum |
| ---: | ---: | ---: | ---: | ---: |
| 2.50 | +0.00199210 | +0.00199221 | +0.09220833 | 0.00750283 |
| 2.59951690178 | ≈ 0 | +0.000000098 | +0.08653600 | 0.00697697 |
| 2.65 | −0.00086913 | −0.00086904 | +0.08385607 | 0.00673149 |

The table shows 48 sites per period and 128 periods. The [first run](records/splitting.json) kept the sign of 504 energy doublets, including zero field. One volume check at 2.65 missed its specified tolerance. A [larger ring](records/interval.json) confirmed the positive response. Both decisions remain in the record.

The minimal-coupling zero is a statement about one **linear elastic response**. The pair still has positive energy and still responds to the electric probe. Freezing the binding interaction while varying the two particle masses gave +0.02648144 at the central transfer. The contact matters. In the continuum its contribution to spatial stress cancels the constituent term of −0.07016979.

## What survives at the zero?

**A change in the interval between two energies.** Increase or decrease the strength that prepared the pair by one percent. The two nearby states have small responses of opposite sign at the central transfer. Their difference, normalized by the energy interval itself, gives a minimal response of +0.173535 in the continuum. The curvature alternative gives −10.553262. The normalization divides by a small signed interval. This is a clock proxy across two preparations. We have yet to model a transition, signal or detector for this clock.

The first interval test missed its grid refinement criterion for both couplings. A [separate test of the prepared state and the source](pitch.md) found that the source term accounts for nearly all the error. At 64 sites per period the absolute errors were about 0.00001125 in both laws. Correcting only the source with a coefficient calculated from the flat operator brought both below $3\times10^{-9}$. Changing only the prepared state left both above 0.000011. These differences are numerical estimates. We cannot resolve which correction is best at the last few decimal places.

**A second sign change in another theory.** At curvature coefficient $1/32$ the continuum response has at least two zeros. One lies at 2.96301. The other is near $3.73\times10^{14}$. An integration and a closed expression agree on both. The second is far beyond the lattice range. The result illustrates model dependence and makes no prediction about actual gravity at that scale.

## What the simulator still has to explain

The scalar calculation starts from the same two constituent propagators and filtered binding term used for charge and motion. The metric prescription, curvature coefficient and preparation of the two states are inputs. The measured comparison totals are unchanged. No general law of gravity or unique distribution of binding energy follows from this experiment.

The [five checks on a microscopic interaction](../../../../../../simulator/programme.md#tests-of-a-microscopic-interaction) apply to successors. The [separate metric probes](../../observations.md) now cover the original pair and the [signed interval](clock/clock.md). A second spatial direction would allow independent transverse stress. An evolving gravitational field would also need its own energy, momentum and propagation law.

The [contributed note](reference/RI_stress_note.pdf), [calculation](reference/RI_stress_check.py) and [input grid](reference/RI_stress_grid.csv) came from an OpenAI ChatGPT contribution to Martin Hajduch’s programme. OpenAI Codex prepared the additional predictions, derivations, implementations and checks. Independent specialist review remains open.
