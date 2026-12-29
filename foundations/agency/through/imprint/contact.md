# Can the audit change what happens next?

[Study](README.md) · [Registered tests](protocol.md) · [Circuit](slot.py) · [Results](imprintslot.json)

## The earlier organism

In the [compensated controller](../keeper/paths.md) two mistakes can cancel before the recorded visit. A carrier initialized at +1 multiplies by the emitted classical sign $A'$ on departure and by the committed visit on arrival. Remove the known tag only after commitment. The carrier now holds $A'L=EF$, the product of the controller's two hidden errors. It has never read either error. There is no return path into the controller before commitment.

For a flight of d ticks each way and a wait of h, the first usable record at the source arrives at $2d+h$. All 18,816 enumerated branch entries across 49 timing arrangements give the previous **40%, 58%, 100%** agreements for the three couplings at contrast 0.4. The completed two-operation task has the same answer throughout. This costs a blank sign, two nondestructive classical contacts, a tag reference, transport, timing and a fresh preparation or reset. This is a gate and delay model. Energy, hardware noise and a microscopic reset law remain unspecified.

## Give the wire a coherent future

This adds a physical assumption. The previous irreversible output does not establish a coherent wire. Prepare signal A and reference R in $|\Phi\rangle=(|00\rangle+|11\rangle)/\sqrt2$. A meter starts in
$m=\cos(\theta/2)|0\rangle+\sin(\theta/2)|1\rangle$ for $0\le\theta\le\pi/2$. Apply a CNOT from A to the meter before and after the single unknown operation on A. Identity I and flip X leave the intended pair exactly intact with respective meter states m and Xm.

Let D be the trace distance between the retained records for I and X. Let V be the trace distance in RA for the two operations $P_\pm=(I\pm iX)/\sqrt2$. Equal-prior optimal accuracy for either discrimination is one half plus half its distance. For this meter
$$
D=\cos\theta,\qquad V=\sin\theta,\qquad F_\Phi=(1+V)/2,
$$
where $F_\Phi$ is the probability of passing a Bell test after undoing the intended $P_+$ alone. The meter overlap multiplies the cross term between the two orthogonal Bell outputs. An uninspected, perfectly informative record still halves this return.

**Any fixed once-only circuit with disjoint output systems obeys $D^2+V^2\le1$.** Purify all unused degrees of freedom. Write a and b for the two unit outputs on I and X. Linearity gives $(a\pm ib)/\sqrt2$ on the other two operations. In the auxiliary state $(|0\rangle a+|1\rangle b)/\sqrt2$, measure $Z\otimes O_M$ and $Y\otimes O_{RA}$ in separate trials. Here each O is the sign of the corresponding reduced density difference with a binary choice on its kernel. The expectations have magnitudes D and V. These two reflections anticommute since the O factors act on disjoint systems. A real unit linear combination squares to identity. Maximizing its mean proves the disk bound even with imperfect basis restoration. The auxiliary qubit is a proof device. The auditor receives no operation label.

## Three traps

* A single raw copy before the operation carries no flip information. It gives the same $P_+$ return F and can disturb even an identity trial. Always check the basis operations.
* A blind coin choosing U with probability $(1+\sin\theta)/2$ and ZUZ otherwise reproduces **the entire signal channel** for any U. Split U into $(U+ZUZ)/2$ and $(U-ZUZ)/2$. The contacts attach m and Xm respectively. Tracing them out attenuates the cross term by their overlap, just like the coin. The coin knows nothing about which operation occurred. An accessible meter test separates these mechanisms.
* Reversing the complete circuit including the meter returns the initial state. Copying its computational basis into a protected blank before that reversal leaves Bell return $1/2$ for $P_+$ even at $D=0$. Tracing the copy dephases the meter, equivalent to applying meter Z half the time. Conjugation back through the circuit gives a traceless signal Pauli factor in that arm, orthogonal to the initial Bell state. Protecting a copy changes the available inverse.

The [tests](test_slot.py) and 28,032 seeded numerical splits challenge the algebra. Numerical seeds sample circuits only. They cannot establish fundamental indeterminacy. The one-use restriction matters. A second call to a repeatable basis gate on a known blank gives the flip bit without touching the first output. Repetition of an unknown physical event would require its own justification.

For context see [Englert's visibility inequality](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.77.2154) and the related pre- and post-operation controls in [Pauli check sandwiching](https://arxiv.org/abs/2206.00215) and [coherent Pauli checks](https://arxiv.org/abs/2212.03937). The next question is [how the cost scales with physical access](bounds.md).
