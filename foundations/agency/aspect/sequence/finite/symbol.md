# Three symbols suffice to change a permanent disposition

[Experiment](README.md) · [Frozen question](cut-plan.md) · [Noise challenge](noise.md) · [Exact tables](cut.json)

## The memory being counted

A device speaks, then listens. It emits a sign $Y$ and retains a symbol $U$. A wire returns $W$. Every internal influence across that interval must pass through $U$. The next state may use $U,W$ and independent fresh draws. Neither a private copy of $Y$ nor a clock, stored random tape, or hidden type may cross for free. The sign travelling on the wire is a separate resource. The future law given $U,W$ and ordinary continuation is time independent.

Ordinarily $W=Y$. Require **every** ordinary word to have the probabilities of a fair, permanent sign $T$ reported correctly with probability $b=7/8$ independently at each step. This is a specification of records. A competing machine need not have stored $T$ at birth.

A fresh fair command $C$ arrives independently of the device. Before seeing any reports a sender schedules $L$ signs or bypasses. Each requested sign independently replaces the return with probability $r$. The receiver sees only the ordinary reports after disconnection. It knows the protocol. No changes to the deadline, other signals or receipt flags are available. First grant it the entire tail. For the constructions below a long majority approaches the optimal decision.

## Exact limits

| Available local symbols | Maximum probability of recovering $C$ from the tail |
|---|---|
| One | Cannot meet the ordinary law |
| Two | $1/2+(b-1/2)[1-(1-r)^L]$ |
| Three or more | $1-(1-br)^L/2$ |

These count distinguishable states at one physical cut. Three symbols require two bits in a fixed binary register. The calculation supplies stochastic gates, timing and an arbitrarily accurate readout. It does not minimize total apparatus size.

**Why two symbols force a particular wiring.** Define the sign of a passive infinite tail by whether its positive frequency is $b$ or $1-b$. Such a sign exists almost surely under the required mixture. After a passive prefix ending in $y$, its probability of being positive is a convex combination of the probabilities for $U=u,W=y$. For either fixed ending $y$, choosing longer prefixes with many positive or many negative signs makes that posterior arbitrarily close to one or zero. Hence the finite set of probabilities at that ending must contain both extremes.

One symbol fails. With two symbols, each of the two endings must associate one symbol with each tail sign. Thus on a passive step the pair $(T,Y)$ determines $U$ uniquely. Conversely $(U,W)$ identifies the tail sign. All four input pairs occur passively with positive probability. Conditional on $T$ and the ending, the passive future is the independent product law of that type. As the complete cut fixes its future law, these kernels also govern the next emission after any substitution. Reapplying this argument at successive emissions is legitimate because every substituted pair is a passive input pair.

There are only two possibilities up to relabelling. The two endings either use the same assignment, which never changes the type, or exchange it. In the exchanged assignment $U$ records whether the emission matched the current type. The next type equals $W$ on a match and $-W$ otherwise. Each successful substitution therefore sets the requested sign with probability $b$, independent of the previous type. With no delivery the type is fair. Only the last delivery matters. Repeating $C$ attains the stated bound. Randomizing a precommitted plan cannot improve it.

**Why even a larger device has a limit.** Under passive operation condition on either type of the full word. At each requested slot the emitted sign can disagree with the proposed sign with probability at most $b$. With probability at least $(1-br)^L$ no accepted request changes any sign. On that event the perturbed path follows the passive one. Given the passive type, the subsequent ordinary tail is independent of these earlier emissions and delivery coins. Each of the two command laws therefore contains the same passive mixture with mass at least $(1-br)^L$. A receiver errs on at least half the common mass. This argument needs only the passive word law and the restrictions on the sender and wire.

**How three symbols attain it.** Between rounds keep a type. Generate an emission agreeing with it at rate $b$. Across the cut keep exactly one of the following.

| Stored symbol | When emitted | Type after return |
|---|---|---|
| Match | $Y=T$ | $W$ |
| Positive exception | $Y\ne T$ and $T=+1$ | $+1$ |
| Negative exception | $Y\ne T$ and $T=-1$ | $-1$ |

An ordinary return never changes the type. Repeating $C$ never spoils a correct type. At each slot a wrong type becomes correct with probability $br$. With noiseless ordinary return the new type survives any subsequent delay. The third symbol protects the target from being undone by an occasional erroneous emission.

## What monitoring buys

For $r=1/4$ and 32 requests the two-symbol optimum is 87.4962%, the three-symbol optimum 99.9815%. With **nine** late reports, type accuracy $v$ gives command accuracy $e_9+(1-2e_9)v$, where $e_9$ is the binomial majority error. The results are **87.31% and 99.73%**. The three-symbol rule also changes fewer returns on average, 1.43 against 2.03. It changes the type at most once.

Let the sender monitor the crossed device. Before each opportunity, take nine ordinary reports. Request $C$ only if the majority disagrees with $C$. A wrong type is corrected with probability $(1-e_9)rb$ per block, a correct one lost with probability $e_9r(1-b)$. Over 32 blocks the late nine-report accuracy reaches **99.70%**. Inverting the decision rule gives **19.08%**. The sender now pays 288 extra observations, a majority register and a conditional gate. The open-loop bound no longer applies.

The [enumeration](cut.py) checks all deterministic binary-type encodings and restoring decoders through four symbols. The proof covers other implementations under the stated cut. The broader problem of minimal prediction for input-output processes has an established [transducer literature](https://arxiv.org/abs/1412.2690). Here the passive law stays fixed and the quantity optimized is the effect of replacing a returned signal.
