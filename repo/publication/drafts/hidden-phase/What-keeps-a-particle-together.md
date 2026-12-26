# What keeps a particle together?

*A reply to a colleague about Hajduch’s universe · 22 December 2026*

**Follow-up after the colleague’s Fourier simulation** · [What frequency does the clock measure?](../../../../synthesis/consolidation/returns/pattern/frequency.md) compares the reported numbers with our raw results, explains why the phase rate decreases as rest energy rises and identifies a difference in starting energy between the Gaussian preparations. The full formation comparison has now finished. A new experiment holds the starting energy fixed.

You put your finger on the question I would start with. If a particle is a recurring pattern, **what turns the outward motion back inward?** Drawing a loop would quietly supply the very thing we want to explain.

My proposal is to start with a local rule for what can travel, what it can turn into and what happens when two travelling disturbances meet. Then ask whether anything keeps its identity long enough to act as a piece of matter. If that works, we can ask a second question. Could what Martin Hajduch calls *computational capacity* be a large-scale description of how quickly those local exchanges can occur?

We now have a small working example of the first idea. The second remains a hypothesis.

## What replaces a particle?

Imagine a line. At each point there are two waves. One travels right, the other left. Each has a strength and a phase. A right-moving wave can turn into a left-moving wave at the same location, and vice versa. Each wave also changes how quickly the other advances in phase.

Why should that hold anything together? The direction of conversion depends on the relative phase. In a particular standing pattern, more of the right-moving wave turns left on the right side. More of the left-moving wave turns right on the left side. **The pattern creates a distributed return path.** There is no mirror, wall or prescribed orbit.

Energy is a property of the fields. We can track its flow separately from the waves’ intensity and from the motion of the visible peak. In fact, a sudden push made those quantities move at different speeds in our simulation. That is why I would be careful with the phrase “movement of energy.”

## Can the pattern appear without drawing it first?

We tried giving the two directions the same smooth, bell-shaped wave. We supplied no internal phase gradient, target frequency or exact solitary-wave profile. We then repeated the experiment with the density-dependent phase interaction switched off, keeping the reversal process.

The table shows how much of the original integrated wave intensity remained within 12 model length units of the centre at the end of the run. Both preparations started with the same total intensity. The last two columns compare an angular frequency predicted from the amount remaining inside with a separate measurement of the actual phase rotation.

| Starting width | Interaction on | Interaction off | Predicted rate | Measured rate |
|---|---:|---:|---:|---:|
| 1.4 | 89.20% | 9.84% | 0.86018 | 0.86203 |
| 2.8 | 95.98% | 19.52% | 0.83872 | 0.83884 |

These are [twelve numerical runs at three resolutions](../../../../synthesis/consolidation/returns/pattern/gaussian.json), in dimensionless units. The table uses the finest grid at $t=192$. For the narrower wave, the retained fraction was 89.21%, 89.20% and 89.20% as we refined the grid. The conversion on opposite sides had the predicted opposite signs. These twelve runs cover one choice of initial relative phase and total intensity. At 03:00 UTC the broader formation study was still running.

There is encouraging news here and a problem worth keeping. A recognizable, rotating core can persist without us prescribing its exact shape. Yet changing only the initial width changes how much stays behind and how fast the core ticks. We have no explanation yet for why electrons made in different circumstances have the same mass. A finite run also cannot establish permanent stability. The initial wave may already contain a component that propagates as a solitary wave.

## What follows mathematically?

In units where the propagation speed and unloaded reversal rate are one, the simplest candidate uses two complex amplitudes $u$ and $v$.

$$
i(\partial_t+\partial_x)u=v-|v|^2u,\qquad
i(\partial_t-\partial_x)v=u-|u|^2v.
$$

The first term on each right-hand side converts one direction into the other. The second makes the phase sensitive to the wave coming the other way. For example, the right-moving intensity satisfies

$$
(\partial_t+\partial_x)|u|^2=2\,\mathrm{Im}(u^*v).
$$

This equation gives the signed return flow described above. Far from the centre, where the amplitudes are small, travelling waves satisfy $\omega^2=1+k^2$. The core can oscillate below that propagation threshold. At its frequency the exterior wave decays with distance. Nonlinear coupling allows the two decaying tails to meet in a smooth core.

This is a known classical wave system, the **massive Thirring model**. [Aceves and Wabnitz](https://tlakoba.w3.uvm.edu/math337/for_final_topics/1989_AcevesWabnitz.pdf) studied related travelling waves in nonlinear optics. [Pelinovsky and Shimabukuro](https://arxiv.org/abs/1304.1748) established an orbital stability result for the integrable system under their hypotheses. Those precedents are essential to judging what we have achieved.

The relation I find most interesting concerns the conserved amount $Q=\int (|u|^2+|v|^2)\,dx$. On the exact solitary-wave branch in our normalization,

$$
E_0(Q)=4\sin(Q/4),\qquad \omega_0=\frac{dE_0}{dQ}=\cos(Q/4).
$$

**The same curve gives the energy of the resting pattern and the rate of its internal phase.** One is the value of the curve and the other its slope. For a steadily moving member of this family, with speed $V$ and $\gamma=(1-V^2)^{-1/2}$,

$$
E=\gamma E_0,\qquad P=\gamma V E_0,\qquad
\omega_{\rm centre}=\omega_0/\gamma .
$$

This goes beyond a light clock with prescribed mirrors in one respect. The same equations hold the pattern together and govern its motion. There is also a substantial caveat. The chosen equations already possess relativistic structure. We have yet to explain why nature would choose them.

We tested alternatives that give exactly the same shape at rest. Allowing either wave to change its own phase as well produced different moving-clock rates and inertias. Within the family tested, requiring the local energy flux to equal the momentum density for every preparation selects the opposite-direction interaction alone. That requirement is an extra physical assumption. [Derivation, alternatives and limitations](../../../../synthesis/consolidation/returns/pattern/derivation.md)

## Can an outside observer actually read the clock?

This is where Hajduch’s separation between events and observations proved useful. A wave passing through the pattern picked up the same total phase whether the pattern approached or receded. It registered the amount it crossed. It missed the tick rate entirely.

We then let a separately prepared moving pattern emit weak signals in both directions. Two stationary receivers had access only to their own samples and calibrated time units. In one run they measured angular frequencies of 1.219011 and 0.558801. For steady motion and unit-speed signals, their difference divided by their sum gives the speed, while their harmonic mean gives the moving clock rate.

| Quantity | Inferred from the receivers | Measured directly in the simulation |
|---|---:|---:|
| Speed | 0.371361 | 0.371357 |
| Clock rate | 0.766318 | 0.766325 |

[The receiver study](../../../../synthesis/consolidation/returns/pattern/emission.json) also records failures. Stronger emission disturbed the coasting solution, and a sudden push left a phase that a single frequency described poorly. The next decisive test is to let the receivers listen to a core that formed from simple waves. So far formation and remote readout have been tested separately.

## What is still missing?

* **Capacity and time.** The model uses an ordering parameter $t$. An observer can count relative cycles without knowing how fast $t$ itself progresses. We still assume a propagation speed, a reversal rate and continuous amplitudes. We have no derivation of a finite local budget for simultaneous physical processes.
* **Mass, charge and spin.** The model permits a continuous range of rest energies. Nothing identifies its conserved intensity as electric charge. Two directions on a line do not establish three-dimensional spin.
* **Gravity.** If we impose a weak external field that changes the reversal rate alone, different pattern sizes fall alike in the slow-motion limit. Changing the phase interaction as well generally spoils that equality. We can say something about how matter would have to respond to gravity. We have yet to show how one pattern generates a field that attracts another.
* **Quantum behaviour.** Complex waves interfere. That fact alone gives us neither entanglement nor a rule for the probabilities of individual detector outcomes.

The conditional comparisons with two lithium clock experiments and rubidium free fall reproduce the standard reference values under an assumed mapping from waves to atoms. They cannot establish that real atoms are these patterns. [Measurements, uncertainties and data sources](../../../../synthesis/consolidation/returns/pattern/README.md#what-transfers-to-measurements)

I would keep pursuing this direction because it gives us a practical way to challenge the proposal. Can we start with ordinary waves, watch an object form, push it, bring it back and read its clock from a distance using the same local rules throughout? Then can we explain which features survive changes in preparation?

If we can do that, we will have earned the right to remove a particle from the list of things we had to assume. For now we have a mechanism for a recurring pattern in one dimension, and a much clearer account of what still separates that pattern from a particle in our universe.

[Research record and reproduction instructions](../../../../synthesis/consolidation/returns/pattern/runs.md)
