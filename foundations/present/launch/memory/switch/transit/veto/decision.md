# How two local records can withhold an answer

[Protocol](protocol.md) · [Local gate](gate.py) · [Contacts](trial.py) · [Scoring](risk.py)

## What is inside the observer?

The original eight moving springs meet a blank bank with the same frequencies. A [local rotation](../../balance.md) puts $x/\sqrt2$ into each arm. Each has half the signal energy and half the kinetic reserve. Each arm has two guided parts and its own transverse profile, meter, and arrival line. The two arms then evolve separately. Their errors can be strongly correlated. The rotation, matched frequencies, equal launch velocities and supports are supplied.

The two physical meter readings are $m_i=\operatorname{round}(v_0(p_{i1}-p_{i2}))$ in detector units of $10^{-10}$. Rounding is to even at exact ties. The meter refuses to encode values outside the signed range −32,767 to 32,767. The two exit momenta of each arm survive in the world. The detector stores only the indicated integer. A local swap puts the integer in that port's previously empty slot. An occupied slot containing zero has received a signal. If either slot is empty the pointer waits.

A three-position register starts at zero. Once both slots are occupied, the controls are their signs after the fixed wiring orientation. Equal nonzero signs move the register one step in their common direction. In every other case it stays at zero. A separate ready bit marks completion. The update is modular addition, invertible on the ready and unready sectors by subtraction with the controls still present. A second wiring uses the sign of the sum of the oriented integers. Both rules have access to the same two marks. Only the pointer and ready bit are projected. There is no ready time used for classification.

The release vector, calibration labels, speed, mesh, numerical diagnostics and history stay outside this step. [Tests](test_gate.py) check both arrival orders, absence of an input, all sign pairs and a return intervention. Two waiting pointers can look identical, retain opposite first marks and respond differently to one identical second mark. A full replacement followed by the same input has the same result. Gate reversibility does not undo rounding or restore either spring bank. These are ideal discrete meter and register interactions with no estimate of manufacturing, energy dissipation or reuse costs.

## Which disagreements can be informative?

Let $K(A,r)$ be the unrounded exit impulse for a full bank with contact matrix $A$, at fixed forward velocity and incoming relative velocity $r$ in nominal speed units. Hold the other starting coordinates fixed with zero transverse displacement.

**Splitting.** Multiplying spring coordinates and momenta by $1/\sqrt2$ halves the quadratic forces on the body. Halving all its masses leaves its acceleration, spring frequencies and trajectory unchanged, and halves the outgoing momenta. This applies with reaction at finite strength. The independent time integrator uses this identity to change units back to the original mass. The position integrator evolves the physical half arms directly.

For identical contacts the two unrounded readings are therefore both $K/2$. Agreement is exactly the rule $|K|>1$ applied to the original continuous impulse before rounding. It has no new evidence about the history. This is different from putting a higher threshold on a stored integer. Values of $K$ either side of one can generate the same integer. Both comparisons belong in the test.

**Opposite couplings.** Reflection of the relative coordinate and its momentum reverses $A$, so $K(-A,r)=-K(A,-r)$. Before rounding the difference of the two opposed half arms with a shared $r$ is

$$
\frac{K(A,r)+K(A,-r)}{2}.
$$

This cancels the entire odd dependence on the common launch error, including the direct incoming bias. The even response can still depend on the error. With *opposite* relative errors the two oriented half readings instead coincide at $K(A,r)/2$. The supposed protection can fail completely. Rounded subtraction has up to one unit of absolute rounding error. It uses both local marks and no access to the incident velocity.

**Timing.** In free spring motion $\dot x=Jx$. Differentiating $q(x)=x^TAx/2$ gives $\dot q=x^TBx/2$ with $B=J^TA+AJ$. The two oriented contacts with profiles $A+hB$ and $-A+hB$ therefore implement $(q+h\dot q)/2$ and $(q-h\dot q)/2$ at first order in contact strength for nominal speed and centred launch. In this linearized calculation, agreement means

$$
|q|>1+h|\dot q|.
$$

A large rate of change raises the required margin using only the actual spring motion. This result uses a tangent approximation to a shift of the release time. It does not certify every delay in an interval or compensate for unknown deformations of the field. The finite trials keep those distinctions visible.

## Limits of the gate

Suppose at least one signed mark is correct and nonzero, but either port might be the one that failed. Requiring agreement cannot then produce a wrong answer. With opposite signs either one could be the correct one. If the healthy port can also give zero, a lone nonzero mark could be the failed one. Under that enlarged promise the most informative sign-only rule guaranteeing no false answer is agreement of two nonzero signs. This statement presumes an honest nonzero reading has the right sign. It cannot protect against a common false physical preparation. Both contacts can confidently report the same wrong answer.

For analysis only, partition the histories by identical complete discrete readings. In a class with $n_+$ fresh and $n_-$ older examples, the best constant answer costs $\min(n_+,n_-)$ errors, or one can withhold $n_++n_-$ answers. The least total loss for blank price $c$ is the sum over classes of
$$
\min\{\min(n_+,n_-),\ c(n_++n_-)\}.
$$
The reduction keeps the nondominated pairs of total errors and blanks by combining these two options per class. It also checks every threshold on the original integer mark. The first is a bound for unrestricted deterministic lookup on a specified sample. The second restricts the decision to magnitude thresholds. Both use the answer key after the experiment. A calibration learned from these labels would need its own transfer test.
