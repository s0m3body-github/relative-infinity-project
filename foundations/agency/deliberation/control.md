# Can a learner discover which of its own judgements has consequences?

[Study](README.md) · [Prediction before testing](control-plan.md) · [Controller](control.py) · [Evidence](actuator.json)

Two local lines give the same answer to the question *did I revise my judgement?* One line is the actual feedback path. The other is a duplicate. The learner has no access to the wiring diagram. What can it discover by acting?

## The two decisions

Let $T=1$ connect the ordinary comparator and $T=0$ connect the duplicate. The switch is initially fair. On the first conflict cue the order gives a fair report $R$ independent of $T$. A local probe can flip the comparator according to a function $f(R)$. Only the connected line reaches the gate. The action is

$$
A=U[R\oplus T f(R)],\qquad P(U=1)=q.
$$

Before the next computation, the controller receives $A$ through a line with independent flip probability $e$. Denote that received bit by $L$. The hidden switch independently changes with probability $s$. The controller must commit one address before seeing the next evidence. It wants to **reverse the next order relative to leaving both lines alone**, using only one inversion. The next proposal is independent with the same probability $q$. The next classifier really receives its two inputs in order $A$. The simulator compares interventions on identical underlying inputs. The learner never sees that comparison.

## With a one-bit record

Invert the comparator every time. For a known $R$ the two possibilities for $T$ are a zero action or a Bernoulli action of parameter $q$, with their roles determined by $R$. Their total variation distance is $q$. Skipping the intervention for that $R$ produces identical actions and cannot improve discrimination. Return errors and switch changes multiply the difference by $1-2e$ and $1-2s$. The exact best probability of choosing the effective line is therefore

$$
P_{\rm keep}=\frac{1+q|(1-2e)(1-2s)|}{2}.
$$

The circuit chooses $L\oplus R$, complemented if the two known channel factors have negative product. For equal priors this implements the more likely address, with either address permissible on a tie. Private randomization can only mix available deterministic strategies.

## What survives when the report is erased?

The erased controller may retain neither $R$ nor any copy such as the intervention bit. It can act on $R$ before erasure. Only the subsequent order signal reaches its address selector. The new calculation has yet to supply its first reading.

Always inverting the comparator leaves $A$ equally distributed under the two wirings. But **selectively intervening can store evidence in the next action**. Set $f(R)=R$. If the comparator is connected, this clears the gate and forces $A=0$. Otherwise $P(A=1)=q/2$. Silence now favours the comparator. The controller chooses $1\oplus L$, with the same reversal convention. This is optimal since the bypass probability stays $q/2$ while the comparator probability must lie in $[0,q]$. Hence

$$
P_{\rm erase}=\frac12+\frac{q|(1-2e)(1-2s)|}{4}.
$$

This costs an addressable intervention before forgetting. It also changes the environment being diagnosed. A borrowed independent report cannot recover the extra advantage of genuine storage. A late readout or a fresh fair switch removes both advantages.

## Using the record

Only a correct address **and** a positive new proposal change the next order. The exact probability is $qP_{\rm keep}$ or $qP_{\rm erase}$. With $q=7/8$ and a reliable static switch the two identification rates are $15/16$ and $23/32$. The corresponding action changes occur with probabilities $105/128$ and $161/256$. Both are measured against the unchanged action with the same inputs. Two inversions give $7/8$ without any diagnosis, a control for the cost of the task.

The effect can be tested using ordinary fair tapes. For the raw proposal the implementation groups every binary word by its OR before evolving both decisions. No claim follows about an intrinsic origin of the inputs. The intervention policy, two accessible lines, return channel and objective are provided. Discovering control over a system and experiencing oneself as its author remain different scientific questions.
