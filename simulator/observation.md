# An observer belongs to the world

**Relative Infinity™ · Working foundations of the [universal simulator](programme.md)**

Martin Hajduch proposes a distinction between the **observer model** and the **observation model**. The first specifies what an instrument is made of, how it is prepared and how it can change. The second specifies what physical record becomes available through a particular interaction. A third question is what one can infer from that record.

## Four working propositions

1. **Objective reality exists.** Specify the state and its evolution independently of anyone inspecting the calculation. Installing an instrument can change the physical history. Discarding a diagnostic log cannot.
2. **Observers are physical constituents of reality.** A detector, its clock, its supply of work and its storage obey the model's laws.
3. **Observation is a physical interaction.** It can correlate subsystems, disturb them and produce a record. Whether that record survives is a dynamical question.
4. **Knowledge is constrained by physical access.** Different histories can leave the same accessible record, even when the complete physical states differ.

These are commitments for constructing and testing models. Whether all objective reality is calculable remains a separate hypothesis. A program that computes a chosen model cannot settle that question.

## One evolution, three questions

For separately prepared systems we can write $E=\operatorname{Obj}(P_E)$ and $O=\operatorname{Obj}(P_O)$. The shorthand $R=\operatorname{Obs}(E,O)$ leaves out the channel. To predict an actual encounter, include the intervening fields and environment $F$, the initial correlations and the boundary conditions. Evolve the joint state once.

$$
(E',O',F')=\operatorname{Obj}_{a\to b}(E,O,F),\qquad
R_O=\operatorname{Read}_O(O'),\qquad
\widehat E=\operatorname{Infer}_{\mathcal C}(R_O).
$$

Here $a,b$ delimit the evolution. A duration reported by a physical observer needs a specified clock. $\mathcal C$ declares the preparation family, calibration, uncertainty and any prior information. For a fixed observer and protocol,

$$
\boxed{\operatorname{Obs}_O=\operatorname{Read}_O\circ\pi_O\circ\operatorname{Obj}_{a\to b}}.
$$

| Layer | What it receives | What it produces |
|---|---|---|
| Objective dynamics, Obj | The joint preparation and physical laws | One evolved world, including the apparatus and every exchange |
| Observation, Obs | The designated observer's post-interaction state for the read step | A specified accessible record, possibly empty or ambiguous |
| Inference, Infer | The record and declared calibration | A set of compatible histories, an estimate or a prediction, possibly wrong |

The projection $\pi_O$ selects the observer. It need not expose the observer's entire state to a decoder. A record belongs to a physical subsystem. Attaching an intrinsic “observed” value to the incident event would lose the dependence on the instrument.

For several receivers in one world, select each from the **same** evolved state. Physically changing a receiver for a comparison defines a new preparation. For instance, a sensitive reader can retain phase while a mechanical target responds only to one component. Switching off a coupling is a physical intervention. Hiding that component in a report leaves all trajectories intact.

A verification program may inspect a snapshot offline. If reading, inferring, remembering, comparing clocks or acting requires a physical operation, include the recipient, interaction and resources in Obj. Its output can become another observer's input only through a modelled channel. This is how an observation law is to be derived from the dynamics.

## Information access is an invariant

> No simulated observer may access objective information except through a physically modelled interaction capable of transferring that information.

Specify the observer boundary, its complete dynamical state, the incoming physical influences and the fixed laws. Include internal phases, fields, clocks, noise correlations and any variables that can carry earlier history. Exclude preparation labels, ground truth, future arrival lists, remote data and diagnostic logs. A calibrated constant must be part of the apparatus or disclosed as an external inference assumption.

* If two worlds agree on that complete state and the entire subsequent input history, deterministic observer behaviour must agree. For stochastic dynamics require the same conditional law, including future noise and shared correlations. Equal seeds alone prove neither distributional agreement nor physical independence.
* For interacting surroundings, match the actual incoming influences throughout the interval, or establish that the differing degrees of freedom cannot reach the observer. A distant field can return. Matching only the first instant is insufficient.
* Equality of **records** is weaker. With hidden internal differences, the next physical probe can distinguish previously indistinguishable histories. A failure at equal full state and matched inputs points to an undeclared channel, incomplete state, inconsistent solver or broken comparison.
* A useful inference test asks whether every preparation compatible with the record predicts the same outcome to the requested tolerance. For a scalar output and absolute error $\varepsilon$, a shared prediction exists exactly when the compatible range has width at most $2\varepsilon$ for a nonempty bounded family. This connects the architecture to [Hidden Phase](https://github.com/s0m3body-github/relative-infinity-project/tree/a14245214ea902ef0c1e330ac873db9f09930732/foundations/hidden_phase).

## Implementation contract

Use immutable snapshots for inspection. Keep inputs to the read step limited to the designated receiver. Give the inference step only the record and declared calibration. Send no answer back to the integrator. A simulated feedback path requires another physical interaction.

~~~python
after = obj(before, steps, dt)
reader = project(after, reader_index)
record = obs(reader)
compatible_counts = infer(record, error=0.01)
~~~

In this interface the caller reuses the result of Obj. The function named `obs` implements the last, read-only part of the composition. The complete observation includes the preceding dynamics and projection. The external analyst can change the decoder without producing a new world.

This is a design constraint for the programme. Existing comparisons using prescribed instruments or ideal diagnostic readouts must continue to identify them. A successful test of one apparatus cannot certify every historical implementation.

## Executable example

The [implementation](observation.py) uses the [same physical contacts](observer_register.py) as the two-round experiment. The [regression tests](test_observation.py) change remote histories, check the observer's complete state, exercise read-only projection and reject forced conclusions from incompatible readings. The [paired trials](../synthesis/consolidation/world/relational/observer/observer-access.json) include physical reset and an isolated reader.

In the [measurement study](../synthesis/consolidation/world/relational/observer/README.md), two or seven writes give the same first-channel reading to the stated precision. With three more active inputs the later target moves differently. The [predictive comparison](../synthesis/consolidation/world/relational/observer/observer-prediction.json) physically removes one contact and checks all 81 combinations. This is the distinction between the physical memory, the accessible record and the set of histories compatible with it.
