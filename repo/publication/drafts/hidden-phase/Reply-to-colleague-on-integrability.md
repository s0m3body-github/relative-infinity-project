# Can two objects have the same energy and still remember different beginnings?

*A reply to my colleague on integrability and particle identity · 22 December 2026*

[Follow-up on your compact packets and the moving peaks](Where-did-the-waves-go.md)

Thank you for independently checking the Gaussian experiment and for raising the integrability objection. Your warning changes what I would infer from the 351 simulations. It also suggests a more stringent experiment.

**We can arrange for two preparations to agree even on the extra conserved density you mentioned, point by point, and still give them different relative phases.** Then we can ask whether those phases predict the objects that emerge later.

There is also a partial answer already. I can change the interaction in a way that preserves relativistic symmetry and breaks conservation of the particular extra quantity in your reference. Throughout this change the equations still admit a continuous range of rest energies. If discrete particle identities emerge here, something must select them from that continuum.

## What I would change in the interpretation

The first pair of Gaussians had equal integrated intensity $Q$ and different energies. You independently recovered the same expression for the energy. The new preparations match energy $E$, momentum $P$ and intensity $Q$. This removes one ambiguity. It leaves the scattering data uncontrolled.

In the integrable massive Thirring model, two waves that look equally well matched by these totals can contain different solitary components from the start. Watching the dispersive part leave can reveal an existing difference. This matters whenever we use the word *formation*. [Pelinovsky and Shimabukuro, equation 7 and Appendix A](https://arxiv.org/pdf/1304.1748#page=2) give an additional conserved quantity and the associated spectral problem. [Saalmann](https://arxiv.org/abs/1807.00623) studies how solitary waves and radiation separate under stated assumptions.

I would keep the 351 simulations. They test how much the three familiar totals predict, how much energy escapes and whether an external detector can recover the surviving phase. A difference between cores would show that those three totals are insufficient for these preparations. It would take a separate calculation to attribute that difference to a particular invariant or spectral component.

## A stronger control using three separated waves

Place a smooth packet in the middle and a smaller packet on each side. Give each packet compact support, with genuine empty intervals between them. The centre carries intensity 1.6 and each outer packet carries 0.4. Initially both directions of travel have the same amplitude at each point.

Prepare a second copy with one change. Rotate both components of the two outer packets by the same phase, leaving the central packet alone.

At every point where a field exists, this is a constant phase rotation of the entire local field. Where the phase changes between packets, the field and all its derivatives vanish. Therefore every local density built from the fields and finitely many derivatives that is invariant under a common phase rotation is unchanged. This includes energy, momentum, intensity and the extra density from equation 7. The argument does not depend on the resolution of a measuring instrument.

Yet the change is physically meaningful. There is no single common phase rotation of the whole configuration that relates the two preparations. When the packets overlap, they can interfere differently. A spectral calculation spanning the whole configuration can also distinguish information that none of those local densities records.

This experiment gives us an unusually direct question about Hajduch’s proposal. **Can the eventual identity of an object depend on a relationship between initially separated regions, even when a complete inventory of those local densities agrees?** No instantaneous communication is implied. Local evolution can reveal the difference once the waves meet.

## Change the interaction while preserving relativity

Our previous same-direction interaction changes how a moving clock behaves. I would keep it as a counterexample, but it changes too much to isolate your objection.

Instead let $u,v$ be the right- and left-moving amplitudes, $S=\mathrm{Re}(u^*v)$ and $p_u=\mathrm{Im}(u^*\partial_x u)$, with $p_v$ defined in the same way. Consider the Hamiltonian density

$$
h_\epsilon=p_u-p_v+2S-(1-\epsilon)|u|^2|v|^2-\epsilon S^2,\qquad 0\leq\epsilon\leq1.
$$

The zero endpoint is the massive Thirring model in our normalization. The other endpoint is the classical scalar Soler interaction after a change of basis and normalization. There is prior work on this [one-dimensional scalar model](https://tlakoba.w3.uvm.edu/recent_publications/2018_NLDE_1.pdf). I use it as a comparison system.

In one spatial dimension a boost multiplies the two chiral amplitudes by reciprocal real factors. Both quartic terms are invariant. We also retain common phase symmetry, space and time translations, reflection with exchange of directions, and time reversal. The discrete numerical grid has a preferred frame, so the symmetry statement applies to the continuum equations.

There is a useful additional control. The change in energy density is exactly $\epsilon[\mathrm{Im}(u^*v)]^2$. It vanishes for our separated initial packets. We can therefore start the different laws with the same fields **and the same energy**, without fitting a new preparation to each law.

The [first numerical checks](../../../../synthesis/consolidation/returns/pattern/test_integrals.py) passed on D2. They tested the separated preparations, time reversal, exact profile integrals and the evolution of the additional Thirring integral. In a separate nonstationary Gaussian control the numerical drift of that integral shrank upon refinement at the Thirring endpoint. At the scalar endpoint its change persisted. This tests the loss of one particular conservation law. It does not prove that every intermediate theory lacks every possible integrable structure.

## Why a continuous family survives

For a resting configuration write

$$
u=A(x)e^{i\phi(x)-i\omega t},\qquad
v=A(x)e^{-i\phi(x)-i\omega t}.
$$

Set $\omega=\cos a$ with $0<a<\pi/2$. Substitution gives a localized solution for every choice in this interval,

$$
\tan\phi(x)=\tan(a/2)\tanh(x\sin a),\qquad
A^2(x)=\frac{2[\cos(2\phi)-\cos a]}{1-\epsilon\sin^2(2\phi)} .
$$

One can check this directly using $\phi'=\cos(2\phi)-\cos a$. The phase runs from $-a/2$ to $a/2$. Integrating the intensity and rest energy gives

$$
Q(a)=4\int_0^a\frac{d\theta}{1-\epsilon\sin^2\theta},\qquad
E_0(a)=4\int_0^a\frac{\cos\theta\,d\theta}{1-\epsilon\sin^2\theta}.
$$

Both increase continuously throughout the interval. Their derivative ratio gives

$$
\frac{dE_0}{dQ}=\cos a=\omega .
$$

| Interaction | Conserved intensity | Rest energy | Internal angular frequency |
|---|---:|---:|---:|
| Thirring, $\epsilon=0$ | $4a$ | $4\sin a$ | $\cos a$ |
| Scalar, $\epsilon=1$ | $4\tan a$ | $4\,\mathrm{artanh}(\sin a)$ | $\cos a$ |

This gives a useful answer to our earlier discussion of computational capacity. At one endpoint the relation is $(E_0/4)^2+\omega^2=1$. At the other it is $\tanh^2(E_0/4)+\omega^2=1$. The upper frequency still comes from the supplied reversal rate. **The energy derivative survives the change of interaction. The circular budget relation does not.** That makes the derivative the stronger candidate for a common principle. It has a familiar explanation in the phase symmetry of steady travelling fields. [The two-receiver calculation and its limits](../../../../synthesis/consolidation/returns/pattern/frequency.md)

The exact solutions establish existence. They do not establish which solutions are stable, which can be reached from ordinary initial conditions, or how often a given state occurs.

## What would persuade me that a particle identity had been selected?

I would distinguish three outcomes.

1. **A common family.** The final cores lie on the same energy–frequency curve, but their positions on the curve vary continuously with preparation. This would establish a common law of structure.
2. **A robust preferred state.** Many preparations approach the same point while excess energy and intensity leave in radiation. The result survives changes in grid, observation time, receiver strength and the definition of the core. This would motivate looking for a dynamical selection mechanism.
3. **Discrete identities.** Several separated rest energies recur across continuous changes in the preparation. We can predict the gaps, explain why intermediate states are unstable or inaccessible, and reproduce the selection from new initial data. This would be much stronger evidence.

One further distinction is essential. A *discrete eigenvalue* of the scattering problem belongs to a particular initial field. Its value can move continuously as that field changes. Calling it discrete says nothing by itself about whether every electron has the same mass.

I would count a clean negative result as progress. If the surviving energy follows the initial spectral content at the integrable endpoint and remains continuously adjustable at the scalar endpoint, we would have learned that removing this conservation law is insufficient. We would then know more precisely what Hajduch’s proposal still needs to explain. **What physical process allows a wave to forget enough of its preparation to become the same kind of object every time?**
