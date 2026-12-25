# What a calibration copy tells the oscillator

**Relative Infinity™ · 25 December 2026 UTC · Internal assessment**

Martin Hajduch proposed reversing the reference and comparing a shared calibration with an independent one. The prediction is borne out for the registered binary channel. At a 50% reversal probability, either copy alone gives chance accuracy. A known positive copy with the same hidden orientation gives perfect sign recovery on the seven tested pairs. A reliably opposite orientation works just as well if the observer knows to invert the decision.

[The follow-up](rotor-record.md) lets the reference turn under a physical torque and keeps its angular momentum between the calibration and test.

[Public forecast](reference-forecast.md) · [Receipt](public_reference_push.json) · [Decoder](reference.py) · [Exact weights and randomized counts](reference_results.json) · [Research ledger](runs.md)

## Why a hidden reversal matters

For fixed $0<p<1$ let $S=\pm1$ be the fair material sign, $A=\pm1$ the test orientation independent of $S$ and $C$ the calibration orientation. Both copies use the same $p,\lambda$, initial actuator and field. The positive calibration has known material sign. Only the oscillator record at $x=1$ reaches the decoder. The comparison assumes fresh preparations and a reference fixed within each shot.

For the incident coefficients, $|c_1|^2=1-p$, $|c_2|^2=p$ and $c_1^*c_2=ih$. Thus $c_{-}$ equals $Zc_{+}$ up to a common phase with $Z=\mathrm{diag}(1,-1)$. Applying the transformation to both directions preserves their norms and current. Conjugating $Y$ by $Z$ changes its sign. The field reaction and the driven matter equations transform together. Given unique evolution, the oscillator, field and total-density centroid depend only on $SA$. The material clock can use a coherent sum and is excluded here. The endpoints have no sign to infer.

The apparatus has equal initial model energy in both orientations. The matrix has the same spectrum, and $f=0$ makes its interaction energy vanish. This statement excludes the cost of making copies, setting and maintaining orientations, recording data and erasing them.

## The optimal decision with partial calibration

Let $U$ be any calibration record independent of $S$. Suppose that conditional on $(S,A,U)$ the test record has law $K_{SA}$. This excludes hidden labels in the noise and dependence on calibration beyond $A$. With $\mathrm{TV}(P,Q)=\sup_E|P(E)-Q(E)|$, the best success probability is

$$
P_*=\tfrac12\left[1+\mathrm{TV}(K_+,K_-)\,\mathbb E\big|\mathbb E[A\mid U]\big|\right].
$$

**Proof.** Given $U=u$, write $a=P(A=+1\mid u)$. Interchanging $S$ swaps the mixture weights of $K_+$ and $K_-$. Subtracting the two conditional laws gives $(2a-1)(K_+-K_-)$. For any decision region the excess success over one half is one half the signed difference on that region. Take the supremum and average over $u$. This also shows precisely where a leaked orientation label or disturbance of the test copy would invalidate the argument.

If the calibration resolves $C$ and has no further information about $A$, the expectation above equals $\sum_c |P(C=c,A=+)-P(C=c,A=-)|$. No calibration gives $|1-2r|$ with $r=P(A=-1)$. Shared and reliably opposite calibration give one. For fair marginals and $d=P(A\ne C)$ the factor is $|1-2d|$. Correlation of the two orientations alone need not suffice for biased marginals. With independent copies, $U$ conveys no orientation information.

Perfectly resolved oriented readings have $\mathrm{TV}=1$. The disjoint bounded-error boxes below suffice for this idealization. A fixed detector that maps both signs to a common trace has $\mathrm{TV}=0$. Extra calibration cannot restore information that never reached that detector.

## Exact and randomized checks

The comparison used the two signed oscillator templates of each of the seven interior occupations in the [original experiment](closed-record.md). One direct reversal was already in the archive. For the other reversed records the replay used the symmetry above. The separate [finite-reference protocol](rotor-forecast.md) specifies fresh direct reversals with $g$ fixed. The original software test failure and [its diagnosis](closed-record.md#numerical-objection-and-resolution) remain in the record.

| Orientation law | Optimal from test alone | Optimal with calibration | Always treat a match as positive |
|---|---:|---:|---:|
| 10% reversed, shared | 90% | 100% | 100% |
| 10% reversed, independent | 90% | 90% | 82% |
| Fair, shared | 50% | 100% | 100% |
| Fair, independent | 50% | 50% | 50% |
| Fair, 10% disagreement | 50% | 90% | 90% |
| Fair, 90% disagreement | 50% | 90% | 10% |
| Fair, always opposite | 50% | 100% | 0% |

These are exact channel probabilities for disjoint records. The randomized check used 20,000 synthetic trials per occupation and law, with fair signs and uniform bounded readout errors. All three rules used the same draws within each cell. The largest signed departure in magnitude was −0.0075 on the single-shot rule for pair 4 at 50% shared reversal. The prespecified limit was 0.02. All 16 checks passed. The archived joint reversal differed by at most $4.17\times10^{-17}$ in the oscillator record. Replaying a solution many times gives no additional independent evidence for the dynamics.

**When a direct comparison is safe.** Let $\rho$ be the largest per-coordinate error including numerical allowance for a pair. With the same hidden orientation, equal signs differ by at most $2\rho$. Opposite signs differ by at least the template gap minus $2\rho$. Thus a gap greater than $4\rho$ suffices for the stated matching rule. The signed weakest peak, positive minus negative, was −0.0057230958 in velocity at 5.5. Its excess absolute gap above $4\rho$ was 0.0057190584. Against known templates every pair first separated at 2.375. The direct bound first passed at 2.375 for pairs 3–5 and 2.5 for pairs 1, 2, 6 and 7. These are first qualifying samples on the 1/8 grid.

## A conditional retention requirement

If an initially fair orientation flips at Poisson rate $\nu$ only between calibration and use, the alternating even and odd Poisson probabilities differ by $e^{-2\nu\Delta}$. With a perfectly resolved oriented record,

$$
P_*=\tfrac12(1+e^{-2\nu\Delta}),\qquad
\Delta_{\max}=-\log(2P_{\rm target}-1)/(2\nu)
$$

for $\nu>0$ and target accuracy above half. The maximum products $\nu\Delta$ are 0.111572 for 90%, 0.0526803 for 95% and 0.0101014 for 99%. A measured rate is needed to convert these to seconds. For zero rate no loss follows from this channel. For unresolved templates the TV factor further reduces the attainable accuracy. The rate law says nothing about changes during a shot. The [inertial reference experiment](rotor-forecast.md) addresses that distinct question.
