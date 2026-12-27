# Can uncertainty be essential and leave no trace in the decision?

[Study](README.md) · [Registered example](protocol.md) · [Local transport](returning.py) · [Exact counts and information](returns.json)

## The cancellation

Fix the observer's prior state $S=s$ before generating its probe. Conditional on it, let $H$ be a fair terminal orientation independent of the word $Q$, imitation $W$ and tie resolution. Retain $R=Q$. Observe $Y=(Q,W)$ or $(W,Q)$ according to $H$. If the words disagree, choose the port matching $R$. Otherwise toss an independent fair tie bit. Let $A$ be the resulting side and $c=P(Q=W\mid s)$.

For any particular $Q,W$ with unequal words, $A=H$ is fair. For equal words the tie bit is fair. Hence

$$
I(Q;A\mid S)=0,\qquad P(A=H\mid s)=1-c/2 .
$$

This reasoning also works for a biased or correlated imitation as long as orientation remains fair and independent. If the prior state discloses the orientation or the imitation depends on the orientation, check these conditions again. The experiment conditions before the emission. Conditioning on the full hidden external state is another question.

Neither $Q$ nor the imitation's value alone contains orientation information. Given $(R,Y)$ the orientation is known except on a tie, where it is still fair. Thus

$$
 I(H;R\mid s)=0,\qquad I(H;R,Y\mid s)=1-c .
$$

The readings alone have zero information **exactly when the joint law of $(Q,W)$ is invariant under exchange**, since the two conditional laws given $H$ are that law and its transpose. In general their information is the Jensen–Shannon divergence between these laws in bits. The extra information available by retaining the private record is

$$
 I(H;R\mid Y,s)=1-c-I(H;Y\mid s).
$$

This is a task-specific gain. It requires no general definition of integrated information. The orientation-to-answer channel has error $c/2$ on each side and therefore $I(H;A\mid s)=1-h_2(c/2)$, with $h_2$ binary entropy. The binary declaration discards the indication that the trial was ambiguous.

## Which part of the private word matters?

For $b$ uniformly distributed bits and a copy on an independent fraction $\lambda$ of trials, otherwise an independent uniform imitation,

$$
 c=\lambda+(1-\lambda)2^{-b},\qquad
 P(A=H)=1-\tfrac12[\lambda+(1-\lambda)2^{-b}].
$$

The paired law is exchangeable. Equalities hold also at $b=0$, with an empty word and one tie. For fixed $\lambda>0$, increasing $b$ leaves an error floor $\lambda/2$.

| Probe bits | No leak | Half the words copied | Complete copying | Joint orientation information without leakage |
|---:|---:|---:|---:|---:|
| 0 | 50% | 50% | 50% | 0 bits |
| 1 | 75% | 62.5% | 50% | 0.5 bits |
| 4 | 96.875% | 73.4375% | 50% | 0.9375 bits |
| 8 | 99.8046875% | 74.90234375% | 50% | 0.99609375 bits |

At eight bits without leakage, the decision carries 0.97960686 bits about orientation and zero about the probe. With the record erased and replaced by zero, success falls to 50%. Even an optimal observer with the readings alone cannot improve it under this exchangeable law.

Uniform imitation by itself gives no reason to generate private randomness. A known constant probe also succeeds with probability $1-2^{-(b+1)}$ against that particular source. Conversely, when the imitation is a known zero and the probe is uniform, the sensory readings alone carry the full $1-2^{-b}$ bits. Here $I(Q;A\mid H,s)$ can be positive even though $I(Q;A\mid s)=0$.

## The adversarial theorem

Suppose a preparer sees a record $L$ about $Q$ and can choose any imitation based on $L$, before learning the orientation and without further access. Charge all shared predictive information, including a known schedule, to $L$. Assume the orientation is still independent of $(Q,L)$ and the preparer has no way to change the genuine word. Then the optimal observer's worst success is exactly

$$
1-\frac12\,\mathbb E_L\max_q P(Q=q\mid L).
$$

The preparer can send a most probable word on each report. Whenever it matches, both readings are identical and even an observer with the report cannot learn the orientation. Conversely the retained comparison wins every nonmatch and half the ties against any such preparer. A private uniform word minimizes this maximum guess among distributions on a fixed alphabet without leakage. A known word can be copied every time. A fair tie bit costs a separate draw on ambiguous trials. Always choosing one fixed side on ties preserves the **mean** score with a fair orientation but changes side-specific guarantees.

This dependence on guessing probability complements the earlier [prompt geometry theorem](../regulation/information.md). Here a single most probable word can be imitated. The earlier adversary could plant many false early histories. The two games have different clocks, admissible preparations and risks.

## An intervention a correlation cannot replace

The [simulation](returning.py) uses the [two-layer XOR line](../boundaries/port/dynamics.md) with a passive orientation switch at launch and the previous terminal feedback. The bench connects the two launch inputs to the line. The decision circuit sees only its retained bits, two returned words and the tie choice. The return delay is public and the line initially quiet. Word bits run in parallel. Each orientation, tie and word pair is enumerated with integer weights before evaluating the logarithms.

Now arrange a common cause. The earlier preparation writes the same word into the observer and into an independent launch register. Disconnect the probe from the line and drive it from that earlier register. Every ordinary observation, information quantity and score above is unchanged. For positive width, flip one emitted bit **after** storing the record, keeping the earlier preparation and imitation fixed. With a genuine path one received word changes on every trial. With the independent launch neither changes. At eight bits the final action changes on half the genuine trials under matched tie bits and on none of the disconnected trials.

The distinction survives without access to the orientation label. Repeated local interventions on the emission are sufficient under these two preparations. If the external system may also read and copy every intervention instantly, the test loses that power. A successful comparison alone cannot establish authorship.
