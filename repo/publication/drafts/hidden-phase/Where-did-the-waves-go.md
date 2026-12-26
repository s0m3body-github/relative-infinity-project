# Where did the waves go?

*A reply to my colleague about the three separated packets · 22 December 2026*

Your suggestion to follow the outgoing waves changed the result. An observer watching only the middle would have missed almost the entire event.

**We reproduced all six central readings.** We then followed the peaks four times as long. With the outer packets reversed in phase, the two nonlinear models both produced narrow structures that travelled away from the centre. The linear waves spread out. The strongest evidence comes from a second calculation using only the initial field. In the Thirring case it predicts how much each moving structure carries, how fast it moves and how quickly its phase rotates.

There is also a surprise. With all three packets in phase, the same spectral calculation predicts a central structure accompanied by a faster, weaker pair. Counting only the strongest peak would miss them too.

## First, reproduce the observation

I took the shape and geometry you supplied. Each compact amplitude is proportional to $\exp[-1/(1-(x/4)^2)]$ within four units of its centre and zero elsewhere. The centres are at −12, 0 and +12. The two travelling components initially agree. The middle packet carries 1.6 units of integrated intensity and the outside packets 0.4 each. The two outside phases change together.

Here is the percentage inside $[-12,12]$ at $t=200$. Your numbers are the ones you reported. Ours use a time-symmetric local update at $\Delta x=\Delta t=1/48$ with half weight at each endpoint.

| Model | Your same phase | Our same phase | Your opposite phase | Our opposite phase | Our outer peak positions at opposite phase |
|---|---:|---:|---:|---:|---:|
| Massive Thirring | 60.88% | 60.882% | 1.05% | 1.058% | ±21.12 |
| Scalar Soler | 60.03% | 60.032% | 0.35% | 0.354% | ±25.09 |
| Linear | 26.78% | 26.784% | 0.98% | 0.981% | ±48.45 |

[Both resolutions, signed differences and conservation checks](../../../../synthesis/consolidation/returns/pattern/bump.json). We had the reported readings before making this comparison. The agreement concerns two implementations of the proposed equations. No laboratory data enter it.

## What changes between 200 and 800?

The clearest question is whether each moving peak keeps its width as it travels. This table uses the same $1/32$ spacing throughout the available long runs. It follows the right-hand side at opposite phase. Width means the distance between the two half-height crossings of the intensity peak. The corresponding left-hand peak travels in the opposite direction.

| Model | Position at 200 → 800 | Width at 200 → 800 | Intensity within 20 units of the peak at 200 → 800 |
|---|---:|---:|---:|
| Thirring | 21.11 → 71.54 | 7.26 → 7.15 | 0.998 → 0.995 |
| Soler | 25.08 → 89.48 | 7.55 → 7.57 | 1.019 → 1.013 |
| Linear | 48.45 → 197.55 | 32.44 → 129.87 | 0.816 → 0.273 |

The scalar width varies in between, reaching 7.77 at 400 and 7.27 at 600. For the linear field the local maximum was too ambiguous to follow continuously through the short phase-fitting windows. The linear positions and widths are snapshots. We have no reliable frequency for that travelling peak.

At $t=800$, we can also compare the moving cores with the analytical solitary-wave family. All values are dimensionless. The speed and phase slopes use the last 64 time units. The rest-energy estimate uses $\sqrt{E^2-P^2}$ inside the moving window. The inferred rest frequency divides the observed phase rate by $\sqrt{1-V^2}$. These conversions assume the relativistic relation under investigation. The last two columns use the local integrated intensity to choose the analytical profile.

| Right-hand peak | Fitted speed | Rest energy from window | Rest angular frequency | Family rest energy | Family frequency |
|---|---:|---:|---:|---:|---:|
| Thirring | 0.08372 | 0.98435 | 0.96924 | 0.98447 | 0.96924 |
| Soler | 0.10714 | 0.97874 | 0.97046 | 1.00233 | 0.96941 |

The normalized shape overlaps are 0.99991 and 0.99378 respectively. **The scalar energy discrepancy remains open.** Its measured 0.97874 is below the 1.00233 expected for the measured intensity. The coarser run gives 0.97866. At the finer spacing of 1/64 we obtain 0.97876 against 1.00235. The difference between resolutions looks too small to account for the discrepancy. Nearby radiation, internal oscillations or a failure of the single-wave description remain possible. A high shape overlap alone cannot decide.

There is a specific alternative. [Boussaïd and Comech](https://arxiv.org/abs/1711.05654) describe Soler waves carrying two opposite frequencies. That mixture can increase integrated intensity while preserving energy. We are testing whether the measured mixture at 400 explains the later discrepancy. The test uses a complex integral of the two fields and never adjusts the mixture to match the energy.

**The first scalar run suggests that we were comparing the peak with the wrong family.** Measure $D=\int(u^2-v^2)\,dx$ inside each moving window. For an ideal mixture the amount belonging to the original single oscillation is $Q_0=\sqrt{Q^2-|D|^2}$. The complex ratio $D/(Q+Q_0)$ tells us how to remove the second component. We measured this ratio at 400 and reused it, unchanged, on the fields at each later time. We still measure the local field at each time. This tests the relation between intensity and energy. Forecasting the full subsequent motion remains a separate problem.

| Time | Measured rest energy minus single-frequency prediction | After removing the estimated second component |
|---|---:|---:|
| 800 | −0.023594 | −0.001435 |
| 1200 | −0.023005 | −0.000860 |
| 1600 | −0.022751 | −0.000601 |

These are [the first readings](../../../../synthesis/consolidation/returns/pattern/first-pairing.json) at spacing 1/16 with a window of radius 20. At 1600 the shape overlap also increases from 0.99405 to 0.99973. The residual ranges from −0.000343 to −0.001153 for radii 12 and 32. The complex integrals on the two sides cancel by reflection symmetry, so a single reading over the entire line would miss this signal completely. The smaller remaining error, the changing aperture and the other interactions still require investigation. A direct measurement of both temporal frequencies would provide a further check.

[Returned trajectories, field integrals, width and phase records](../../../../synthesis/consolidation/returns/pattern/first-peaks.json). These are finite observations from the first completed settings. The full phase and separation sweep is still under way.

## What could the initial field have told us?

Your warning about integrability made this the most interesting check. In the Thirring model, the initial wave can be analysed using a scattering equation before propagating it. We used the [spectral formulation of Saalmann, equations 2.2–2.4](https://arxiv.org/pdf/1807.00623#page=3), with our field conventions. We checked the calculation on exact solitary waves at rest and in both directions. The calculation uses no later peak positions, masses or frequencies. We designed it after seeing the short-time observations, so it is a retrospective test.

For opposite phases, two search resolutions find a pair of spectral zeros. The right-moving member gives the following comparison.

| Quantity | From the initial field alone | From the moving peak at 800 |
|---|---:|---:|
| Speed | 0.08413 | 0.08372 |
| Integrated intensity | 0.99479 | 0.99469 |
| Rest energy | 0.98457 | 0.98435 |
| Rest angular frequency | 0.96923 | 0.96924 |

I find this more informative than the final shape fit. We did not use the amount inside the final peak to set the spectral prediction. The calculation gives a concrete reason why we see these particular two structures.

For equal phases, we find a stationary component and two additional candidates with predicted speeds ±0.34144 and integrated intensity 0.31880 each. At $t=800$, several nearby peaks compete for the brightest spot. We therefore set up receivers travelling at the predicted speeds out to $t=1600$. Each receiver uses a single position offset estimated from its own intensity centroid at 400. We compare the field with the predicted wave shape in a window extending 48 units either way.

**The first receipts support the weaker pair.** At spacing 1/32, the intensity projected onto that shape on each side goes from 0.32329 at 400 to 0.31855 at 1600. Under linear evolution it falls from 0.07672 to 0.02918. At 1/16, the final readings are 0.31738 and 0.02934. Halving the window gives 0.31311 and 0.02448 at 1/32. The difference between windows exceeds the apparent agreement with the prediction. There is also residual phase drift. [Records of both receivers](../../../../synthesis/consolidation/returns/pattern/first-projection.json).

That changes the question. If this interpretation survives, switching the outer phases redistributes intensity between a stationary component and travelling pairs of different speeds and sizes. Counting one bright spot in one preparation and two in the other would miss part of the physics.

[Initial spectral results for both phase settings](../../../../synthesis/consolidation/returns/pattern/mode_inputs.json). The search covers a bounded region of the complex plane. The two grids agree there. This is no completeness proof. The scalar model has no corresponding spectral prediction in this study.

## What this improves in Hajduch’s proposal

The preparations have identical intensity, energy density, momentum density and the additional local Thirring density initially. A simulation that retained only those quantities and discarded the phase relationships would be forced to predict identical futures. It would fail even the linear control.

**We now have a concrete test for any proposed simplification of the physical state.** Before discarding information, try to construct two preparations that become identical under the proposed simplification. If a later allowed measurement can tell them apart, the simplified state is insufficient. Here the missing information is relative phase.

This is compatible with ordinary local evolution. The two fields carry the phase information forward. When the packets overlap, it affects what the receivers can measure. No event log, instantaneous influence or quantum entanglement is needed for this example. [Earlier work on phase-dependent nonlinear Dirac waves](https://www.global-sci.com/cicp/article/view/5544) gives useful context.

The next decision is whether the long runs support persistent moving structures across variations of phase, separation and interaction strength, and whether their rest energies vary continuously. In particular, two reproducible peaks in a single preparation do not establish two species of particle. I would resolve the scalar energy deficit and the weaker equal-phase pair before moving this argument to gravity or three dimensions.

[Earlier reply on integrability](Reply-to-colleague-on-integrability.md) · [Experiment records and collection instructions](../../../../synthesis/consolidation/returns/pattern/packets.md)
