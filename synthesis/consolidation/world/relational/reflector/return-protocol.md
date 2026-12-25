# Can two radiating oscillators keep the earlier clock running?

**25 December 2026 · Numerical forecast following the [single encounter](mirror-field.json)**

One resonant pulse at strong coupling returned almost the elastic energy. Once radiation circulates, each reflection changes the next incident spectrum. Test the same free oscillator law at both ends, with no direction tag, contact reset, fresh pulse, imposed reflection or reinstatement of lost energy. Treat field preparation, the initial clock offsets and ideal recording of flux as supplied. This is a mathematical forecast.

## Proposed limiting mechanism

Use the [local equations](protocol.md) with one incoming side at each body. In the body's outward direction define h = exp(η) for the right body, exp(−η) for the left. With incident lab derivative f, the rest drive is f/h. In the formal large-g limit for fixed smooth pulses, the damped velocity gives C ≈ −f/h and the oscillator energy U tends to zero. This argument assumes bounded bandwidth and a controlled transient. It gives

    dh/ds = 2 |f|² / M,    dτ/ds = h,    dr/ds = h²

where s and r label incoming and returned rays. Starting at h₀, after accumulated incident energy K one has h = h₀ + 2K/M. Integrating dK/h² gives returned energy K/[h₀(h₀+2K/M)]. From rest this is the original k/(1+2k/M). A pulse of finite duration can still spread. This calculation gives a proposed limit and supplies no boundary condition to the finite solver.

## Paired free bodies

Start with two unit masses at rest, separation L = 128 or 512, natural frequency 1 and zero internal displacement and velocity. Supply one right-moving pulse of energy k = 0.0001 or 0.01 with the same sin², two-quadrature profile as before, carrier 1, duration 16π and centre at the midpoint. Both clocks start at L/2 in proper units to reference a virtual launch of the centre from x = 0. Divide clock readings by L to compare with the unit-separation histories. This launch convention omits an apparatus that generates the pulse. Use g = 0, 0.25, 1, 4 and 16 on both bodies.

At each body n = +1 on the right, −1 on the left. Use s = t − n(x−x₀) and send the generated inward radiation C/h to the other body at its incident label r = t + n(x−x₀) + L. Radiation f+hC escapes. Integrate the [finite local law](protocol.md) including oscillator inertia, with both bodies receiving only the retarded field. Keep all tails. Check causal access to emitted values. Sum body and internal energy, escaped energy and energy still in flight, with signed momentum, on spacelike cuts at equal s. Check the transmitted and returned portions of the first encounter against the earlier calculation. Resolve the incident wave on two meshes with Δs = 1/32 and 1/64.

## Decisions fixed before running the pair

* Use the original eight hits on **each** side as comparison centres. Define disjoint windows on that side's clock, separated at midpoints. End the last window half the last spacing beyond the last centre. Begin at initialization. Windows only score outputs. No trajectory depends on the hits. Record incident rest energy and its proper-time centroid in each window. If energy falls below 10⁻⁸ k, declare the clock reading absent. Report the energy-weighted clock intervals against the original and the product of each incident energy with the opposite clock interval wherever both endpoints exist. The last reverse interval needs a ninth hit and is outside this score.
* Require maximum energy and momentum defects below 10⁻⁵ relative to k. Require agreement of the two meshes to 10⁻⁵ in incident energy divided by k and 10⁻⁴ in normalized clock centroids with resolved signals. Report individual violations. Compare the first internally returned energy with the isolated right encounter through the first quiet interval to 10⁻⁴ of k for g ≥ 1 and L = 512. A decaying tail can outlast a window.
* Predict that g = 0 gives no left return. For g = 16 and L = 512 expect eight returns, the maximum relative left interval error below 2%, and the maximum relative product error below 10%. Expect a smaller eighth left interval error than at L = 128 with the same g. At k = 0.01 expect greater absolute eighth-return energy error at g = 1 than at g = 16 (relative to the elastic calculation). Retain weak coupling, leakage and missed predictions. No claim of a uniform perfect-reflection limit, independently measured clock, empirical parity or retired law follows from passing.
