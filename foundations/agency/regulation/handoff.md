# Can an error in one task change the privacy of the next one?

[Study](README.md) · [Registered before these tests](split.md) · [Implementation](split.py) · [Results](split.json)

Give the [predictor](controller.md) a mechanical way to release or retain one message about a new pilot. Imagine two local detectors that each always produce a fair bit. Together their reports can identify a label of the pilot. Is there time to bring both to the place where initial activity is set? Who operates the second transmitter?

## What a partial record permits

Take $0\le V,\lambda\le1$. With $a=\sqrt{(1+V)/2}$ and $b=\sqrt{(1-V)/2}$ prepare either of two records, conditional on a fair label $c$. The label is one bit or the XOR of two bits of a newly prepared [private seed](information.md).

$$
 |R_c\rangle = a|00\rangle|T_0\rangle + (-1)^c b|11\rangle|T_1\rangle ,
 \qquad \langle T_0|T_1\rangle=\lambda .
$$

The labels have $|\langle R_0|R_1\rangle|=V$. Each single register has the same reduced state for either label. In the first two registers the label changes only the sign of the off-diagonal term $ab\lambda$ between $00$ and $11$. The half trace norm of their difference is $2ab\lambda=\lambda\sqrt{1-V^2}$. Access to the full record would give $\sqrt{1-V^2}$.

Measure each of the first two independently in the X basis. Using bits $x,y$ for the signs gives

$$
P(x,y\mid c)=\frac{1+(-1)^{x+y+c}\lambda\sqrt{1-V^2}}4 .
$$

Each message alone is fair. Comparing their parity attains the best joint guess for these two registers. The detectors need no joint quantum gate. Send each bit with a presence signal one site per tick. The first detector is one step away. Latch its answer. The builder closes at tick four. A second detector at distance four qualifies, one at five misses. Neither the builder nor the receiver can revisit a late report. The [code](split.py) constructs the full density matrices, traces out unused registers, propagates both messages, and scores the likelihoods on the [actual failures](access.json) for each label in either geometry.

| With $V=0,\lambda=1$ throughout | Worst prompt failure |
|---|---:|
| Both X results reach the builder on time | $9/128$ |
| Either arrives one tick late | $9/256$ |
| Second report withheld | $9/256$ |
| Both measured in the computational basis | $9/256$ |

At $\lambda=0$ the two X reports together have no label information even for $V=0$. The full record can still be orthogonal. Treating every discarded record as available would double the predicted loss here. This is also a way to challenge [the earlier echo experiment](../echo.md) with a new accessible reference.

## Let a local record control delivery

Hand off once just after a chosen predictor action and its comparison. A new independent pilot is supplied. The error latch can enable the second transmitter. The builder can tell absence from a zero. The choice of whether to release is independent of the pilot label. Write $p$ for the release probability. The optimum after learning which reports arrived is

$$
P^*_{\rm mean}=\frac9{256}(1+p\lambda\sqrt{1-V^2}).
$$

This follows by applying the [same receiver and converse](information.md) separately on each reachable branch. In the tests, $p$ is the measured error frequency, its complement, one or zero. The exact mean test is $p^2\lambda^2(1-V^2)\le49/81$. To protect every reachable latch value, any $p>0$ also requires the released branch itself to pass.

The [reduction](split.json) retains all 20 record settings. At $V=0,\lambda=1$ the following counts are over 12 handoff stages in 12 target schedules. They describe a design grid, without a population frequency assumption.

| Transmission rule | Mean criterion passes out of 144 | Every reachable latch value passes out of 144 |
|---|---:|---:|
| Send on error | 117 | 28 |
| Send on success | 90 | 11 |
| Always send | 0 | 0 |
| Never send | 144 | 144 |

For instance, take alternating regimes starting with a flip. The first action is certainly wrong. The second has a fair alternative and error probability $1/2$. Forcing this alternative one way or the other selects which branch the next pilot encounters. Sending on this error passes on average at $27/512$, but the disclosed branch fails.

Borrow an independent predictor's latch with identical target schedule. This preserves $p$ and thus every mean risk. The recipient's earlier alternative can no longer change release. In the companion action test a fixed borrowed sequence also cuts later action changes. All subsequent targets and changes are reconstructed exactly and all later gate settings are supplied externally. For any donor word and any recipient tape the only possible action change is at the forced stage. The computation checks a paired set covering every donor tape. The [full donor calculation](choices.json) weights all independent donor and recipient tapes for the action distribution.

The gate changes access to existing uncertainty. The preparation, timing, third register, latches, presence signals, goal and additional coupling are supplied. The controller does not learn to protect a pilot and there is no repeated adversary in this experiment. Once measured, the two messages can also be sampled from the displayed classical law. Nothing here determines which kind of source is present from the builder's observations alone.
