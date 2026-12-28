# Can six matching readings determine the next response?

[Design](follow.md) · [First implementation](identity.cpp) · [Four preparations](identity.json) · [Equal-work design](isolate-plan.md) · [Separated sources](isolate.cpp) · [Measurements](isolate.json)

**In this model even matching every site of the clock and its immediate surroundings on both input layers can leave a future reading undetermined.** Two preparations can differ in the phase of a wave outside that region. A common incoming probe supplies a reference against which the returning wave can interfere. The difference becomes readable only through a later encounter.

## What counts as a match

Prepare the resting [solitary field](../interaction.md) with the balanced positive quarter turn, length 56, total energy 0.2, coupling 3, $u=1$ and $a=0.4$. The domain has half-width 512. Compare fixed reflecting endpoints at $\pm112$ for radiation with open flights where the computational boundary remains out of reach. The walls can take momentum. Keep both members of a comparison in the same apparatus.

At time 200, use position at the endpoint, velocity, phase rate and width from the high contour's four radar tracks over 168–200. The width is the fitted midpoint width. Add the instantaneous matter charge and energy within radius 12 of the endpoint estimate. Count the interaction in the local energy. These last two quantities need field inspection. Tag acquisition and physical receipt are separated by propagation time. The intervention has a predetermined schedule. It does not use a future radar return to act on the clock.

This is a test of sufficiency for predicting the next two sets of echoes. It includes a history and two current integrals. Matching those six numbers places no requirement on the sign of a component of the underlying field.

## Two independently hidden signs

1. **Exterior phase.** Reverse both incident waves together, $A\mapsto -A$. The field update for $A$ is odd in $A$, and the matter step depends only on $|A|^2$. The full matter histories coincide by induction until the probe. Even a reflection preserves this symmetry. An added common wave $B$ makes the two intensities differ by $4\operatorname{Re}(A^*B)$. Reversing both $A$ and $B$ restores the symmetry.
2. **Internal velocity.** Immediately after the radar window add $\pm b(x)\psi$ to the matter velocity, with $b$ real. Use the same present field and change the preceding layer by $\mp hb\psi$. The two-layer step makes exactly this change in the central time derivative. For $y=(x-x_c)/4$, take $b=(1-y^2)^4(c_0+c_1 y+c_2 y^2)$ inside $|y|<1$, zero outside. Choose $c$ perpendicular to the two coefficient rows that pair the added velocity with $\psi_t$ and $\psi_x$ under the real inner product. Normalize $\int b^2|\psi|^2 dx=0.0002$ on the grid. Then the energy cross term and momentum shift vanish. Charge is unchanged pointwise. Either sign adds 0.0001 in kinetic energy.

The second intervention is a prepared velocity distinction using simulator access. The six summaries are deliberately insufficient to specify it. The unperturbed comparison also tests the exterior sign without any velocity operation.

## A first test and its confound

The first probe had energy 0.002 in isolation, length 56 and centre −72. Read velocity, phase rate and width over 312–344 and 360–392. A pair is resolved when any of those six future readings differs by more than $10^{-5}$ in its own model units. Repeat after subtracting the corresponding no-probe readings. Keep the two pulse phases, reversal of both fields and no pulse. The comparison code checks the grouping at this tolerance for transitivity.

For the reference pulse, all three pitches gave the same classifications. With open paths, the four preparations separated into **two** classes according to the internal velocity. With returning waves, all **four** classes were distinguishable. Subtracting the no-probe response retained those counts. The initial four records, charge, energy and momentum agreed to within $8\times10^{-16}$ in each matched group. At pitch 1/64 with open paths the largest difference from the velocity sign was 0.000633, while the exterior phase sign gave less than $3.1\times10^{-11}$. The latter remains a finite tolerance result. With no probe the symmetry of the matter fields is exact.

A complication appeared in the energy account. With reflection the inserted packet overlapped the old radiation. At pitch 1/64 in the positive velocity preparation, the initial total energy was 1.17345791. The same field increment gave 1.16251877 in one state and 1.18839827 in the other. The source could receive energy or supply it. Equal applied fields did not ensure equal work.

## Remove the overlap and match the local fields

In a second experiment leave the material velocity untouched. On both layers export the radiation in $[4,32]$ and insert a left-going pulse of length 24 centred at +18. Its support has a guard wider than the update stencil. Repeat with no pulse. Also export the old radiation within radius 16 of the radar endpoint estimate in one family. Nothing exported is returned in this comparison. Preparation uses global access and costs a field replacement. Both members undergo the same operation. The old exterior phase is the only remaining distinction.

For the cleared family, both matter layers coincide everywhere by symmetry. Both radiation layers coincide within radius 16 by construction. The two global energies, charges and momenta before and after the probe and the work and impulse agree at stored precision. At pitch 1/64 in the reflecting apparatus, energy supplied is +0.002000509 and impulse is −0.001999869. The source acts in exactly the same way on both preparations.

| Pitch | Largest change, waves escape | Largest change, waves return | Waves return, probe turned by π/2 |
|---|---:|---:|---:|
| 1/16 | $2.80\times10^{-7}$ | 0.014673 | 0.006193 |
| 1/32 | $2.74\times10^{-7}$ | 0.015191 | 0.004524 |
| 1/64 | $2.71\times10^{-7}$ | 0.015310 | 0.004111 |

Each entry is the maximum absolute difference across the three readings in both windows. The following signed records show the physical size of the contrast without combining different observables. They are the second window at pitch 1/64 for the unrotated probe with returning waves.

| Old wave | Radar velocity | Phase rate | Width |
|---|---:|---:|---:|
| Original | −0.36054142 | 0.85924942 | 4.38368828 |
| Reversed | −0.35429650 | 0.86149857 | 4.39899784 |

Both no-probe readings agreed exactly. Reversing the original beam pair and probe together also left the readings unchanged. The open case contains small differences below the declared screen. It does not certify removal of the exterior.

## What has to be retained?

For the four prepared alternatives in the first test, a predictor given only the six summaries has the same input four times. At the specified resolution it needs at least four distinguishable states to reproduce the four distinct response classes with reflection. The two signs suffice **within this finite family** given the common fields, probe, apparatus and full update. The open comparison resolves only the internal sign at this threshold. The equal-work study independently isolates the cost of dropping the exterior phase.

This lower bound concerns a predictor's representation. It gives no general memory size for a clock. A description can place the returning wave in the environment and retain its future incoming data explicitly. Equal complete states with equal future physical inputs give equal future states by the deterministic update. Here some incoming data differ. A local state becomes sufficient only after specifying what can still arrive.
