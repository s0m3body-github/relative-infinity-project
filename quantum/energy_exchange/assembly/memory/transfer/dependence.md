# Locating a record by disturbing it

[Study](README.md) · [Selected orbit](ring.md) · [Prediction](dependence-plan.md) · [All subsets and interventions](dependence.json)

## Three different questions about the same preparation

Here we start **one period earlier** than the parity experiment. Put an arbitrary spin on body 0 and independent maximally mixed spins on 1, 2 and 3. Use the same cyclic positions, speeds and gate as the selected [return experiment](ring.md). For the reference test start body 0 entangled with an otherwise isolated qubit. Evolve without any interim measurement. On fresh copies of the preparation ask three questions at each period.

* Which single bodies tell us anything about the initial spin?
* What is the smallest set of bodies from which the entire spin could be recovered coherently?
* Which individual replacements change the eventual reference overlap at period 12?

The second question gives a mathematical recoverability condition. An apparatus performing that decoding on an arbitrary subset was not supplied. The third uses the specified future collisions as a physical decoder. The reported joint reference comparisons are calculated diagnostics, with access to the isolated reference assumed for a final verification. The local detector in the parity experiment has no such access.

| Period | Body with visible input component | Smallest full set | Replacement damages recovery on |
|---:|---|---|---|
| 0 | 0, all | 0 | 0 |
| 1 | none | 1,2,3 | 1,2,3 |
| 2 | none | 0,1,2 | 0,1,2 |
| 3 | none | 0,1,2 | 0,1,2 |
| 4 | 1, Y | 0,1,2,3 | 0,1,2,3 |
| 5 | 0, Y | 0,3 | 0,3 |
| 6 | 1, Z | 1,2,3 | 1,2,3 |
| 7 | 0, Z | 0,1,2 | 0,1,2 |
| 8 | none | 0,1,2,3 | 0,1,2,3 |
| 9 | none | 0,1,2,3 | 0,1,2,3 |
| 10 | none | 0,2,3 | 0,2,3 |
| 11 | 1, all | 1 | 1 |
| 12 | 0, all | 0 | 0 |

“Visible” names the input component that the local state depends on. Its local measurement axis can change. The two time conventions have different initial conditions. In particular, injecting an X eigenstate on 0 gives the earlier three-spin parity preparation at period 1. Its periods 11 and 12 here correspond to periods 10 and 11 of the parity experiment.

## Why the last two columns agree

Let $U$ be the one-period unitary and $P_j(n)=U^n \sigma_j^{(0)}U^{-n}$ for $j=X,Y,Z$. Each $P$ is a signed product of Pauli matrices. With initial Bloch vector $b$, the four-body density operator is

$$\rho(n)=\tfrac1{16}(I+b_x P_X+b_y P_Y+b_z P_Z).$$

The [independent matrix calculation](handoff.json) gave the following images in body order 0,1,2,3.

| Period | $P_X$ | $P_Y$ | $P_Z$ |
|---:|---|---|---|
| 1 | $IXXX$ | $-IYZY$ | $-IZYZ$ |
| 4 | $-ZXZY$ | $-IZII$ | $-ZYZY$ |
| 11 | $IXII$ | $IYII$ | $IZII$ |
| 12 | $XIII$ | $YIII$ | $ZIII$ |

At period 1 tracing out even one of 1,2,3 erases every term containing input data. Body 0 is already independent of the spin. The three-body record is a mixed-state encoding with discarded alternatives in the initial preparation. It does not assert universal pure-state masking. [Background on masking](https://doi.org/10.1103/PhysRevResearch.3.033176)

In general, a subset sees a component precisely when it contains that component's support. Two visible components imply the third by multiplication. The three together generate a Pauli algebra on the subset. To see the decoder, choose a basis of the positive eigenspace of $P_Z$ there and pair each vector with its image under $P_X$. In this basis the operators are ordinary one-spin Pauli matrices tensored with identity. The smallest full set is therefore the union of supports.

Replacement swaps a body with an independent, maximally mixed spin and isolates the outgoing one. Every product nontrivial at that location disappears. Let $k$ be the number of surviving components. After the remaining operations to period 12, the overlap with the original Bell state is $(1+k)/4$. This follows by expanding its projector as $(II+XX-YY+ZZ)/4$. Loss of an outside body gives 1. A body occurring in two products gives 1/2, and one in three gives 1/4. The identity of the sensitive set now follows without looking at the observer's private information.

The [separate simulation](dependence.py) uses a five-spin density matrix, integer grid motion and basis amplitudes. It traces every subset including the empty set and compares the reference with the retained spins. Trace distances from the independent state were 0, 1/2 and 3/4 for zero, one and three visible components. Direct interventions and the operator calculation agree within $6\times10^{-16}$ in these checks.

**An unread copy can cause damage even where it reveals nothing.** At period 1, an X copy on 1 alone has a fair result independent of the input. Isolating it preserves the eventual X reading perfectly but reduces the reference overlap to 1/2. Full replacement there reduces it to 1/4. Replacement on 0 at this same time has no effect. If a copy can return and be undone it belongs to a different experiment.

## Timing errors and accumulated phase errors differ

Let each participating spin independently undergo a Z flip with probability $r$ after each contact. A Pauli product acquiring $N$ anticommuting opportunities has mean sign $(1-2r)^N$. Count X and Y factors only on the two participating bodies just after each gate. For the 12-period reference transfer the three counts were 160, 80 and 80. For the original 11-period X-parity experiment the count was 142. With $t=1-2r$,

$$F_{\rm return}=(1+t^{160}+2t^{80})/4,\qquad P_{\rm parity}=(1+t^{142})/2.$$

| Flip probability per participant per contact | Parity correct | Bell overlap |
|---:|---:|---:|
| 0 | 1 | 1 |
| 0.001 | 0.876276 | 0.857483 |
| 0.01 | 0.528384 | 0.359190 |

Errors at different times can be correlated in a real apparatus. These formulas require independent draws. The exact geometric tolerance of the [contact order](ring.md) confers no protection against this mechanism. Localizing a record by deliberate loss also depends on the specified replacement, the accessible reference and the future evolution. None of these tests establishes self-regulation or subjective experience.
