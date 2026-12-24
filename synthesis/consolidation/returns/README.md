# Can a clock be made entirely of transfers?

**[From directional weights to a travelling wave](pattern/README.md)** · The next experiment evolves two interacting waves, tracks the physical cost of a return and asks what a separate detector can learn. A passing signal measures the amount crossed. Two emitted signals can carry different information.

22 December 2026 · [The construction](exchange.py) · [Counterexamples](test_exchange.py) · [Scheduled results](result.json) · [Shear and gravity](../shear/README.md)

**A transfer can move something. A return can mark a tick.** Suppose a particle is a recurring pattern of transfers. Its motion is the drift of the pattern. What a clock records is the recurrence that remains possible while the pattern drifts. Can one operation produce both?

There is a surprisingly simple partial answer. The calculation below generates the familiar slowing of a clock from a local exchange between different directions. It has a serious limitation. We give it the distribution of directions in advance. It still needs to generate the motion of the object carrying that clock.

## The smallest example

Imagine a large number of available connections in a moving pattern. A fraction $p$ point forward and $1-p$ backward. Each transfer moves at the same local speed $c$. Assume the mean transport speed of the pattern is $v=c(2p-1)$. Two opposed groups can exchange an internal oscillation. If every forward connection couples equally to every backward one, the normalized collective coupling is proportional to the square root of the number of such pairs. This follows by summing the coupling between the two normalized uniform modes, each of which has amplitude one over the square root of its group size. Divide by the balanced value at the same total capacity to obtain

$$
\frac{\omega}{\omega_0}=2\sqrt{p(1-p)}=\sqrt{1-v^2/c^2}.
$$

Nobody measures the absolute pace of the common event parameter. The reference clock is the balanced pattern in the same quiet region. Two beams that merely cross, with no reciprocal coupling, fail to make this clock even at zero mean drift. The physical rule must specify **which transfers belong together**. Choosing pairs after looking at the detector result would invalidate this explanation.

This builds on the project's [equal-contact clock](../../../gravity/material_universality/exchange_clock/derivation.md). That model already propagates a wave packet in one dimension. The new question concerns many directions, interchangeable connections and the cost of changing their arrangement.

## An extension with no preferred axis

Let connection $i$ carry a fixed fraction $p_i$ of available transport, with $\sum p_i=1$. Give it a two-component complex label $u_i=(a_i,b_i)$ of unit norm, and two real internal coordinates written together as $z_i$. Interpret the label through the unit direction

$$
n_i=(2\operatorname{Re}(a_i^*b_i),\,2\operatorname{Im}(a_i^*b_i),\,|a_i|^2-|b_i|^2).
$$

This encoding uses the standard [spinor construction](https://users.physics.ox.ac.uk/~Steane/teaching/rel/rel_summaryC.pdf). The three components arise from one imbalance and the two components of a relative phase product. A physical map between this space of directions and observed spatial displacements is still required. [Müller and Masanes](https://arxiv.org/abs/1206.0630) study related assumptions about direction and information. Our calculation neither derives the choice of two complex components nor establishes a three-dimensional network of neighbours.

Try a single antisymmetric exchange inside one region. Parallel labels have zero coupling. Reversing the ordered pair reverses the sign. Use the same rule for every pair in the connected group,

$$
F_{ij}=\sqrt{p_i p_j}(a_i b_j-b_i a_j),\qquad
\frac{dz}{dt}=2\omega_0 F\bar z.
$$

This is a real linear oscillator. Its internal norm is conserved because $\bar z^T F\bar z=0$. No quantum probability law is assumed. The operator is an outer-product difference of rank at most two, so all input connections can communicate through two local sums. At fixed labels a second derivative gives $-4\omega_0^2 FF^\dagger z$. On the participating subspace both nonzero singular values of $F$ equal $\sqrt{D}$, where

$$
D=\sum_{i<j}|F_{ij}|^2=\det\left(\sum_i p_i u_i u_i^\dagger\right).
$$

To see this, project the two columns with entries $\sqrt{p_i}a_i$ and $\sqrt{p_i}b_i$ onto an orthonormal basis for their span. In that basis the only nonzero block of $F$ under unitary congruence is a two-by-two antisymmetric matrix. Its entry has squared magnitude equal to the Gram determinant of the columns. The remaining modes have zero rate. A detector must be calibrated to read the participating component. The squared pair factor is $(1-n_i\cdot n_j)/2$, hence

$$
\frac{\omega^2}{\omega_0^2}=4D=1-\left|\sum_i p_i n_i\right|^2.
$$

If the last vector is the actual velocity in units of $c$, the participating clock reads the SR rate. The update never computes a velocity. It still assumes a particular geometry, normalization, phase convention and coupling. Scaling all unnormalized weights by the same factor scales the rate by that factor. Deriving that common scale from the surrounding material would be needed to address gravitational redshift.

## The counterexample that matters

Take three physical ports, two pointing forward and one back. The clock starts on the backward port. Let it exchange for two quarter periods, then read the signed returning amplitude there against a phase reference.

| Fixed initial fractions | Second interval | Return | Norm left in the forward ports |
|---|---|---:|---:|
| 0.32, 0.18, 0.50 | unchanged | −1 | 0 |
| Same | 0.18, 0.32, 0.50 | −0.96 | 0.0784 |
| Same | change fractions and rotate the stored state to follow the new coupling | −1 | 0 |

All three preparations have zero mean drift and the same instantaneous oscillation frequency throughout the two intervals. The first quarter leaves the forward pattern $(4,3)/5$. The changed coupling accepts $(3,4)/5$. Their overlap is $24/25$. No total signal disappears. The unmatched component stays in the forward ports. The extra rotation is an imposed physical operation with unmodelled switching work. Simply renaming ports would change the state and couplings together and leave all readings unchanged. This test changes the physical coupling. It is a counterexample to predicting the return from a scalar rate alone. It does not show a violation of time dilation or a frequency shift.

A second difficulty is even more basic. If the weights are identified directly with instantaneous oscillator populations, a state wholly on one port cannot start exchanging at all. The other weights vanish. In this example the weights describe available connections and the amplitude describes the process using them. Eliminating that distinction will require a physical dynamics of the medium.

## A possible connection to gravity

The [earlier shear calculation](../shear/derivation.md) involves an indefinite signed sum of areas. For a symmetric rate of change of rulers $K$, suppose the quadratic contribution is rotationally invariant and vanishes for a single directional change $K=q\,nn^T$. The only quadratic possibilities are $(\operatorname{tr}K)^2$ and $\operatorname{tr}(K^2)$. The one-direction condition fixes their relative sign. It leaves the absolute strength and sign open. This provides a simpler route to one part of the older result, with a different physical assumption.

To expose the difference between the two uses of direction, write $K=\sum_i q_i n_i n_i^T$ with signed rates $q_i$. Then

$$
\frac{(\operatorname{tr}K)^2-\operatorname{tr}(K^2)}{2}
=\sum_{i<j}q_i q_j\,4d_{ij}(1-d_{ij}),\qquad
d_{ij}=|a_i b_j-b_i a_j|^2.
$$

The same pair data can represent both calculations. Opposite directions give maximal clock exchange, yet they span only one spatial axis and contribute no two-axis shear term. A single scalar count of interactions loses this distinction. Neither calculation derives a law for the signed rates $q_i$ or the depletion of physical capacity. The signed shear expression is a term in the constrained action, not a local positive energy density.

## What to try to break next

Make the object move on the network using its own exchanges. Initialise the same quiet pattern twice with different internal routing. Include the connections that restore the pattern, their delay, switching work and momentum. Record the centre of transported energy independently of the clock. Test two directions, a tilted path, a turn and a reunion. Measure phase and return contrast separately. A readout can lose contrast without changing its oscillation rate. Hold one rest calibration fixed. If the object's measured velocity differs from the weighted drift, or the clock law requires a different coupling for each preparation, the proposed identification fails. Preserve the [stored ion controls](../../../gravity/material_universality/exchange_clock/capacity/beam.md) when a prediction for those detectors exists.

## Reproduction and limits

Brain ran the mathematical check through the shared scheduler, job f64b0f82303941279a5a42ca7d02c466 at 20d586b9de96e8f58a9d00269a2cb8c1a9d0114c. Five regressions passed. The 120 synthetic examples use 2, 3, 4, 8 or 16 connections. The largest absolute discrepancy in the squared rate identity was below 1.2 × 10⁻¹⁵. The signed area, half-turn, norm and orientation-preserving subdivision checks also passed. The checks exercise algebra under the stated assumptions. They contribute no new experimental passes. The simulator and the measured parity register are unchanged.

~~~sh
python3 -S -m rip_queue.client fetch f64b0f82303941279a5a42ca7d02c466
python3 -S -m rip_queue.client submit returns-check --revision 20d586b9de96e8f58a9d00269a2cb8c1a9d0114c
~~~
