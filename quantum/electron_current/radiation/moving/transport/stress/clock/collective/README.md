# Can changes in relative energy scales mediate a common attraction?

[Binding and the common mode](scales.md) · [Light, motion and six directions](motion.md) · [Results and reproduction](runs.md)

A source can change several properties of a body. Which of those changes can propagate far? In this example neighboring regions exchange disturbances in the local masses and binding strengths. An energy cost for *relative* changes leaves one common change free. The same derivatives of the bound levels determine how a body excites it and how another body responds.

**The common motion gives the right long-range response of stationary clocks under these assumptions.** The finite-distance result depends strongly on whether the two levels share a neutral mass. The underlying [neutral interaction](../dressing/README.md) alone still fails. We have introduced new physical variables, their energy and a three-dimensional exterior. The calculation does not generate those laws from the original pair.

| Question | Finding and evidence |
|---|---|
| Can internal momentum fix the earlier force? | [No in the instantaneous calculation](internal.json). The two forward ratios remain −16.35 and −37.99 against +1. |
| Can relative changes cost energy while the common change propagates? | [Yes at linear order](medium.json). An absolute restoring force removes the infinite range. The [first run](first.json) includes a wrong prediction for a split graph. |
| What if both levels share their neutral mass and their bare strength scale? | [The stationary discrepancy falls](doublets.json). With three charged species, internal transfer, radius 8 and separation 30 the maximum clock-ratio error drops from 0.03547 to about 0.000000226. At separation 3 for point sources it is still 0.351. |
| Does this explain moving matter and light? | [No single scalar choice passed](directions.json). A signed sum using energy, current and stress along six axes recovers the weak tensor interaction numerator. It needs additional dynamics. |

[Original protocol](protocol.md) · [Shell protocol](sizes.md) · [Doublet protocol](doublet.md) · [Dependency inventory](../../../../../../../../simulator/lab/specs/assumptions.v8.json)

The stationary clock uses the small difference between two pole energies. No simulated observer is given access to those energies. The [physical receiver tests](../dressing/receiver.md) cover other specified perturbations. The [switched-source study](signals/README.md) follows the disturbance to a point clock, reads a local binary record and measures the cost of operating the field. A separate [planar calculation](signals/radiation.md) propagates a conserved stress pulse. A common moving material source, the support mechanism and stability of the interacting vacuum remain open.

A standard-library check reads the archived observations and spectra from the public tree.

~~~sh
python3 -S -m simulator.lab verify internal-transfer.v1 scale-medium.v1 scale-doublet.v1 scale-direction.v1
~~~
