# Must particles learn to bind?

**No training is needed in this model. Yet whether the particles bind can depend on physical information that no initial measurement of a pair reveals.** The same interaction can turn that information into a later count at a single site.

[Preparation and results](collisions.md) · [Proof](scattering.md) · [Apparent learning](selection.md) · [Measured walks](walks.md) · [Checks and reproduction](runs.md) · [Assumptions](inventory.json)

[Can a collision teach the next one?](memory/README.md) A follow-up keeps every outcome and asks whether an internal state changes later collisions. A reversible stream tests whether the resulting adaptation needs fresh random choices.

[Where does the record go when the bodies move?](memory/transfer/README.md) With repeated encounters the particles needed to recover a spin can change over time. One can damage recovery by disturbing a body whose own reading reveals nothing.

## Start with the atom question

Martin Hajduch asks whether a composite has to learn how to remain itself. Three questions are separable. How does it form? What keeps it together? How can repeated tests change the chance of success?

In ordinary hydrogen a free electron can join a proton by emitting a photon. The field takes away energy and momentum. Once in its lowest internal state an isolated atom has no lower internal energy to radiate into. Ionization of ground-state hydrogen requires an energy input of about 13.6 eV. Quantum uncertainty does not authorize an arbitrary choice to leave an allowed energy sector. A collision, radiation or a different environment changes the question. [Free-bound emission](https://sites.astro.caltech.edu/ay1/Ay1_Lecture4.pdf#page=11) · [NIST hydrogen data](https://physics.nist.gov/PhysRefData/Handbook/Tables/hydrogentable1.htm)

Here we can test the three questions with fewer ingredients. Give each lattice site a particle count, let particles hop to neighbours and assign energy $U$ per on-site pair. Supply no object boundary, partner labels, recognition signal, reward, adaptation or reaction table. Evolve a quantum wave of identical bosons. This is the established one-dimensional Bose–Hubbard model. The real particles in the [laboratory comparison](walks.md) are already atoms. The calculation does not derive hydrogen or a universal law.

## What changes when a third particle arrives?

Two isolated particles under a fixed Hamiltonian preserve their true bound component. Approaching packets can meet on one site and still fly apart. With a third identical particle the same on-site pair interaction allows a pair to emerge as the third carries energy away. The original simultaneous encounter gives 2.7513% separated pair weight, falling to 0.01474% for an offset arrival. Reversing the motion restores the input. [Timing, sign and threshold controls](collisions.md)

Now prepare two distinct three-particle waves with the same complete one- and two-particle states. They differ in the relative sign of two mirror-related arrivals. Remove the initial bound component and double occupancy in each branch. The sign is absent from every initial pair measurement, including measurements of coherence. Both waves subsequently reach substantial double occupancy. Only one leaves a measurable separated pair in the plain model.

| Local law | Even launch | Odd launch |
|---|---:|---:|
| Original hopping and pair energy | 1.55204% | Consistent with zero |
| Add 2 at triple occupation | 0.04973% | Consistent with zero |
| Add 2 for a double beside a single | 0.15026% | 0.01614% |
| Subtract 2 for a double beside a single | 3.12907% | 0.34637% |

These are separated bound-channel weights at twice the incoming flight time, for the [specified launch](node-plan.md) with $U=-2$, $P=0$, $\theta=0.55$, $T=96$ and 1,024 sites. [Full records](nodes.json) The incoming projected weights are below $1.3\times10^{-33}$. The finite-time separation cut makes this a diagnostic. An independent observable is the mean number of on-site pairs summed over the lattice. For the plain law it ends at 0.011297 for even and $1.06\times10^{-8}$ for odd. A local occupation counter can read the contrast across repeated preparations.

The [scattering argument](scattering.md) explains the zero. A wave built out of ordinary two-body collisions fails the lattice equation at just one relative configuration, where all three meet. An odd wave cancels that defect. Changing only the triple energy has no effect on it. The two adjacent-site tests preserve the same reflection symmetry and the same zero at triple occupation. They restore pair formation. **The node by itself is insufficient to explain the suppression.** The spatial range of the interaction matters.

There are two distinct limitations for a simulator. All four laws agree on every experiment with only two particles. A three-particle experiment can distinguish them. Even when the law is known exactly, storing every two-particle state can still be insufficient to predict later two-particle readings.

## Can increasing a hopping rate prevent binding?

The next test keeps even parity. At $U=-2$ and total momentum zero, the equation for the remaining defect predicts cancellation near incident energy −2. Adding 2 to the triple energy produces a simple zero. Multiplying only the hopping **amplitudes** into and out of a triple by $\sqrt2$ produces a double zero, with the original on-site energy. No evolving site tests the incident energy. Neither change affects any isolated pair. These are designed local alternatives, with no evidence yet for either in the apparatus.

At the narrowest incoming bandwidth ($w=0.035$), after a flight of 176 time units to the collision and the same duration out, the plain separated weight is 0.02271, the energy shift gives $4.21\times10^{-6}$ and the hopping change gives $9.99\times10^{-10}$. Moving the central energy away from the zero increases the residual signal. This cancellation is highly selective. [Quantitative prediction](bandwidth.md) · [Bandwidth and ring checks](scales.md)

## Why repeated success can look like learning

Turn off the binding energy for a fixed time, restore it, check the band and keep only those pairs that pass. The chance of passing again rises from 86.57% to 93.01% after 16 successes. Only 16.32% of the original ensemble remains. Freshly prepared pairs with those same momentum weights do equally well. Changing the disturbance reduces the survivors' success from the unselected 69.78% to 36.63%. At fixed momentum there is no improvement at all. The [selection proof](selection.md) explains both the apparent gain and the cost. The selection, external switches and test are supplied by the experimenter.

## What would distinguish a learned response?

A candidate mechanism needs a physical record whose update changes the later action. Prepare the same distribution of protected momenta without the history, keep the same external input, and intervene on the candidate record independently. Check whether changing it changes the choice of a subsequent interaction. The identical-state control includes returning fields and apparatus memory. A difference between partial records first identifies missing state. Here the three-body phase is supplied at launch. No process has yet learned to regulate it. [Agency and self-recognition](../../../foundations/agency/recognition/README.md) · [Controlling uncertainty](../../../foundations/agency/regulation/README.md) · [What hidden preparation can imitate](../../../foundations/agency/uncertainty/README.md)

A practical first test of the phase prediction would alternate the two phases, leave the collision law fixed and count doubles after separation. Dephase the branches as a control and turn off the interaction as a second control. With a phase-independent detector, random phase error $\epsilon$ reduces the cosine contrast by $\langle\cos\epsilon\rangle$ for an aligned mean phase. It fills in a suppressed signal even if the Hamiltonian is exact. A viable implementation needs independent bounds on the preparation, extra bands, three-body loss, trap, readout and timing. The observed two-atom maps have unresolved discrepancies and cannot supply those bounds. No result here establishes agency, subjective experience or the physical origin of quantum outcomes.
