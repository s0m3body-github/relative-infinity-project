# Why a connected exchange network has one energy-to-phase conversion

Conservation of a shared total leaves the exchange rate undetermined. A stronger requirement is experimentally meaningful: when interactions act together, all of them must conserve the *same* assigned energy during an isolated stationary interval. Together with coherent linear mixing and additive controls, that requirement removes every link-specific conversion between energy and phase.

## Assumptions and result

Consider one excitation on a connected finite graph of at least two sites. Use the energy matrix H assigned to the prepared apparatus. The controls include independent real site shifts D and a real hopping Xᵢⱼ = |i⟩⟨j|+|j⟩⟨i| on each edge. Simultaneous combinations are admissible, with signed strengths in an open set. An independently adjustable imaginary hopping quadrature may also be included.

1. Coherent signals add linearly and preserve a positive quadratic budget. Common phase is unobservable. During a constant setting the evolution is continuous, reversible and homogeneous in local reference time. The resulting finite-dimensional unitary evolution has a Hermitian phase generator G(H), in radians per second, with U(t)=exp[−itG(H)]. Coherent linear mixing and a common cyclic phase are physical inputs. [Earlier mixer derivation](../phase_carrier/derivation.md)
2. The first-order generators of independently applied controls add in proportion to their strengths. A fixed background can be included as a term in H when it obeys the same law. This assumes a linear response to the **delivered energy terms**. Calibration from a control voltage to those terms can be nonlinear. A pulse with cross-couplings or memory can require additional terms.
3. For each constant combined setting, the expectation of H is conserved for every initial state. Therefore [G(H),H]=0. Switching a control can do work. For a varying H and this evolution, d⟨H⟩/dt=⟨∂H/∂t⟩.

Then, on the space spanned by these controls,

    G(H) = a H + b(H) I.

The real coefficient a is the same for every site and link in this connected system. The scalar b(H) changes a common phase. The assumptions admit a=0 as well as either sign. Observation of a nonzero exchange fixes a nonzero rate, and an oriented phase reference fixes the sign convention. The usual identification is a=1/ℏ for H in joules. The theorem does not calculate ℏ, the joules of a link, or the numerical equivalence of a in physically disconnected systems. The detection model and these energy calibrations are distinct inputs. Related commuting-map results are known for full matrix algebras. Here the control space has only site shifts and edges of a graph, which need not itself be an algebra. [Brešar and Špenko on matrix-algebra identities](https://users.fmf.uni-lj.si/bresar/documents/FIonevar.pdf)

## Proof using only available controls

By linearity and conservation at H+K, [G(H),K]=[H,G(K)]. For diagonal D with distinct entries, G(D) is diagonal. Linearity and continuity extend that fact to every D. Write its entries as gᵢ(D). Apply the identity to D and an edge Xᵢⱼ. Every off-diagonal entry of G(Xᵢⱼ) away from that edge vanishes, and on the edge

    gᵢ(D)−gⱼ(D) = aᵢⱼ(dᵢ−dⱼ),       G(Xᵢⱼ) = aᵢⱼ Xᵢⱼ + Dᵢⱼ

for a constant real aᵢⱼ and some diagonal Dᵢⱼ. An imaginary hopping on the same edge gives the same aᵢⱼ by comparison with the same diagonal control.

Take two neighboring edges e=(i,j), f=(j,k). The coefficient on the outer pair (i,k) in the combined conservation condition is proportional to aₑ−a𝒻. The commutators involving the unknown diagonals are supported on e and f themselves. They cannot cancel that outer entry, even if (i,k) is also a physical edge. Hence aₑ=a𝒻. Connectivity propagates this equality through the graph. For a graph consisting of a single edge there is already only one coefficient.

For distinct edges the remaining terms [Dₑ,X𝒻] and [Xₑ,D𝒻] have disjoint off-diagonal support, so each vanishes. The single-edge condition gives [Dₑ,Xₑ]=0. Thus Dₑ takes the same value across every edge and is scalar. The same reasoning works for a second quadrature on an edge. Finally gᵢ(D)−a dᵢ is constant along every edge, hence across the graph. Adding the controls proves the result.

The outer-pair condition has a direct physical interpretation. Set H=J₁X₁₂+J₂X₂₃ and provisionally give the links rates a₁J₁ and a₂J₂. In the state (|1⟩+i|3⟩)/√2, the instantaneous rate of change of the assigned energy is −(a₁−a₂)J₁J₂. The conjugate preparation reverses the sign. The phase that the earlier three-site example needed to remember now tests whether the two links agree on their energy accounting. No information has to travel between regions to tell them the rule. [Exact checks](test_prepared.py)

The executable calculation gives each control an arbitrary Hermitian generator. It imposes all single and pairwise commutator conditions as integer equations and reduces them over the rational numbers. With five controls on the three-site path, 16 freedoms remain after removal of common phases if only the separate settings conserve energy. Simultaneous conservation leaves one. With all nine Hermitian controls on the triangle it reduces 24 to one. A disconnected site leaves five freedoms in the three-site example with only one real bond. These are finite checks of the algebra. Laboratory data here do not exercise all states and all these combinations. [All graph checks](results/generator_dimensions.csv) · [Rank computation](algebra.py)

## What an optimizer could express

On a single constant axis, two components separated by energy ΔE advance in relative phase by aΔE Δt in magnitude. In the standard convention the cycle count is (ΔE/h)Δt. The local interval Δt can be supplied by counting cycles of the apparatus reference and dividing by its calibrated frequency. The number of complete turns and the phase remaining at the end are both consequences.

If a whole-history formulation is desired, an angular cost Σ[(Δθᵢ)²/(2Δtᵢ)−a ΔEᵢ Δθᵢ] with an initial angle and free terminal angle selects exactly those increments on a common, oriented axis. Completing the square proves this for arbitrary subdivisions. The added term already contains the physical energy-to-phase law. Introducing the optimization gives the same prediction and adds no explanatory parameter. When the rotation axes change, ordered matrix composition is essential. For a qubit initially along +x, quarter rotations about z then x give unit probability on +z. Reversing their order gives one half. The two pulse spectra and durations are identical. [Pulse-order check](test_prepared.py)

Dropping generator additivity allows G(H)=f(tr(H̄²))H̄ for any real f, where H̄ is H with its trace part removed. Every member is coherent, invariant under an energy-zero shift, and conserves its assigned energy. Consequently omnipresence and conservation alone do not single out this simplification. Its scientific content lies in the relation among separately and jointly controlled interactions.
