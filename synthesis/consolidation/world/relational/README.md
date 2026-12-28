# Two clocks and one exchange history

**Relative Infinity™ · 25 December 2026 · Mathematical study and retrospective comparisons**

[Simulator programme](../../../../simulator/programme.md) · [Frozen control](protocol.md) · [Count calculation](count-protocol.md) · [Assumptions](inventory.json) · [Binding transport assumptions](../../../../quantum/electron_current/radiation/moving/transport/derivation.md#dependency-inventory) · [Runs and reproduction](runs.md)

**A returning light pulse can label a sequence of events even as its period changes.** In this model, given the launch and calibrations, counting the exchanges suffices to reconstruct what both bodies' oscillators read at the contacts. Removing the continuous time variable from that calculation leaves the physical assumptions in place.

## What changes physically

The [self-monitoring inventory](../../../../foundations/agency/deliberation/inventory.json) extends the observer comparison to local reports, uncertain inputs and interventions. Its clock ticks and delivery assumptions are supplied separately from the exchange model here.

Two initially separated bodies carry oscillators. A packet leaves the left body, strikes the right body, then returns. The returning packet pushes both bodies apart over successive trips. There is no fresh launch or reset. A pulse arrival is one tick of a light clock. An oscillator counts cycles between those ticks. At the strongest equal-mass setting the first two intervals were **2 and 2.1216** in calibrated left oscillator units. The eighth was **10.02608**. The first interval alone would give a poor calibration of the later ones.

In units with c = 1, use the [existing dispersion](../../../../simulator/world.py) in its flat limit. The material energy is E = √(m² + p²). The velocity is p/E. Give each body an internal action J with m = m₀ + νJ. Hamilton's equation gives νm/E cycles per coordinate unit. This supplies a clock mechanism conditional on the mass dependence of the action. It assumes an ideal linear oscillator.

A ray of energy k and direction n = ±1 adds (k, nk) to the body at impact. Its squared rest mass increases by 2k(E − np). The launched packet comes out of a source with the opposite change of four-momentum. Re-emission in direction −n, leaving the original mass, fixes the outgoing energy to

    k′ = k(E − np)/(E + np + 2k).

The [simulation](../../../../simulator/relational.py) computes absorption and the return to the original mass. It propagates the new momenta to the next coincidence. The direction, immediate return and absence of loss are assumed. The local excitation and recoil are dynamical. Reading a record, storing a persistent count and preparing a real reflector are still idealizations.

## What changes with the choice of clock

The first calculation advances the same initial conditions with four labels. They are a coordinate time t, a parameter s with t = s + s², and either body's unwrapped oscillator. Between impacts each oscillator advances at a constant rate. Solving for a contact in cycles is exact on that segment. The two oscillator choices use the same physical mechanism. A different mechanism enters through the return count below.

| Registered check | Largest discrepancy |
|---|---:|
| Complete records under changes of parameter | 5.33 × 10⁻¹⁵ or less |
| Matched local records in five inertial charts | 1.66 × 10⁻¹⁴ or less |
| Energy, momentum and mass-shell defects in model units | 8.89 × 10⁻¹⁵ or less |
| Second-to-first interval ratio against the frozen formula | 2.23 × 10⁻¹⁶ or less |

[Signed records and controls](exchange-results.json) cover eight physical preparations. The boosts and changes of parameter are repeated descriptions. The comparison scales errors by max(1, absolute reference) except for the absolute balance checks. At an impact the local oscillator and event can be compared across frames. The remote oscillator reading on the same coordinate slice depends on simultaneity. The transformed initial right-hand phase is essential.

### A clock that only counts returns

After seeing the trajectories we derived a [two-variable recurrence](count-protocol.md). The calculation uses the initial separation as its length unit. Put a = k/m and b = k/M for the left and right launch energy ratios. Both sequences X and Y obey

    z(i+2) = [2 + 2(a+b)] z(i+1) − z(i)
    X(1) = Y(1) = 1
    X(2) = 1 + 2(a+b)       Y(2) = 1 + 2b.

At left return i the interval is 2X(i)Y(i). Between right contacts i and i+1 the interval is 2X(i)Y(i+1). The first right contact occurs after one local unit. The initial conditions and counts determine both outputs. No measured readings enter the recurrence. The trace exceeds two for every positive launch energy. Both sequences start positive and increasing. Subtracting successive terms shows that each increment increases, so the left return intervals grow strictly. For the zero-energy limit both sequences remain one.

[Exact rational arithmetic](count.py) reproduced the [128 local phase readings](count-results.json) to within 2.85 × 10⁻¹⁶ on the comparison scale. This is an internal check on known histories. The recurrence predicts contacts only. It does not specify arbitrary intermediate events or show that every physical variable can be eliminated.

### When could the apparatus detect drift?

A full cycle counter and a phase read to 1/256 cycle give an error bound of 1/256 cycle on one interval. Compare the resulting bands with a period of two at known initial separation. Allow either the calibrated gain or a gain anywhere within 0.0001 of unity. Require disjoint bands. Over both mass choices the first qualifying interval was the same for either calibration treatment.

| Launch energy relative to left mass | First interval distinguishing recoil from a fixed period |
|---:|---|
| 0.000001 | Unresolved through eight returns |
| 0.0001 | Third |
| 0.001 | Second |
| 0.01 | Second |

This is a worst-case single-interval criterion. A joint decoder might learn sooner. If the cycle count is lost, the fractional hand leaves multiple durations possible. The recorded examples exhibit that ambiguity. The test does not price the physical memory needed to store those counts.

## Where the other observations enter

**Static gravity and orbital motion.** In a separate prescribed spherical exterior we used the same energy function, a supported emitter and a circular receiver. At fixed angular momentum the radial energy derivative vanishes on the selected orbit. Isotropic radial flight integrates the reciprocal ray speed. At 512 panels all three flight times agreed with the analytical areal-radius expression to within 2.12 × 10⁻¹¹ relatively. The [full comparison](exchange-results.json) retains both coarser grids and the phase, mechanical and angular checks. This calculation assumes a test body, a static source and negligible signal recoil. It does not evolve the source, orbit and finite reflector together.

**Lithium.** Equal squared-mass gaps at rest and in flight give a required incident energy m k₀/(E − np). The [Botermann et al. frequencies, Table I](https://arxiv.org/pdf/1409.7951#page=4), give a product residual of −1.4745 ± 2.3003 parts per billion under the [earlier uncertainty convention](../../../relativity/parity/clocks.py). The measured quantity uses the square root of the normalized product. Calibrating velocity on the parallel laser alone gives 384225533.84693 MHz for the other laser, a residual of −1.13307 MHz. The two calculations reuse one experiment. The supplied rest lines already include their laboratory calibration. The mass-shell formulation is equivalent to the relativistic kinematics here. The velocity from both beams is a nuisance estimate. This test sits outside the 261 cases.

**Two strontium sites.** At rest the conserved line energy equals the local line times the lapse. Its logarithmic gradient cancels the rest line. The independently supplied drop acceleration then fixes the signed gradient through a/c². With the [original inputs and one-error criterion](../../../../foundations/five_dimensional_model/clock_and_fall/clocks.py), both reductions at each site pass. The zero-gradient control fails at both.

| Site | Prediction in 10⁻¹⁹/cm | Signed residuals in total errors |
|---|---:|---:|
| [Madison, Zheng et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10423269/) | −10.9073 | +0.575, +0.382 |
| [Boulder, Bothwell et al.](https://doi.org/10.1038/s41586-021-04349-7) | −10.8995 | −0.478, +0.704 |

The [Madison data](https://doi.org/10.5281/zenodo.8184043) give 14 run summaries and four height differences from the same experiment. We retain the shared systematic uncertainty. The two laboratories test the shared stationary law. That law also follows from the reference theory. It is insensitive to the proposed reflection dynamics.

## What the simulator earns

All 986 simulator tests passed. The [complete comparison](register-results.json) retains every decision in both preparations. Each has 132 joint passes, 33 reference-only passes, 13 candidate-only passes and 83 shared discrepancies. The 52 unresolved parity targets include narrower components and calibration questions. They use a different denominator.

The [new assessment](count-results.json) credits level 3 only to the common stationary gradient at the two sites. It shows 163 other reference reproductions at level 1 and leaves 96 cases ungraded. The other 259 cases await an inventory review for this assessment. The [older shared implementations](../status.md), replacements and conditional examples remain linked at their original scope. The supplementary lithium calculation provides a level 2 reformulation. No level 4, 5 or 6 claim follows here.

The first simplification is **computational**. Two recurrences replace trajectory storage for the contact readings. The [inventory](inventory.json) records no retired physical law. The [next study](reflector/README.md) checks the exact incident energy–clock invariant, then replaces immediate reversal in a separate calculation with two radiating oscillators. It preserves the histories here as the reference. The material response, energy in flight and local counter give distinct tests of the replacement.
