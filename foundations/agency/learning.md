# Can an action teach a rule without leaving a record of the alternative?

[Study](README.md) · [Initial predictions](protocol.md) · [Density matrices](rule.py) · [Numerical record](rule.json)

## Three different readings

The reference $R$ stays isolated. The environment has a fair persistent bit $C$. Its reversible reply into a blank is $Y=A\oplus C$. The observer can operate on $A,Y$ only. A second controlled flip from $A$ to $Y$ leaves

$$
\left(\sqrt p\,|00\rangle+\sqrt{1-p}\,|11\rangle\right)_{RA}|C\rangle_Y
$$

in the ideal circuit. The environment keeps $C$. The reply is perfectly informative about the rule and carries no remaining tag of the alternative conditional on $C$. A classical test with $A=0$ learns the rule just as well. This task by itself cannot demonstrate a quantum advantage.

Suppose an unread projection in the action basis occurs with probability $q$ during contact. The two diagonal weights stay $p,1-p$ and the off-diagonal becomes $(1-q)\sqrt{p(1-p)}$. On separate preparations measure the rule record, a decision and the projection on the initial pair. The last measurement is a joint diagnostic requiring access to both systems. Its probability is

$$
F=p^2+(1-p)^2+2(1-q)p(1-p)=1-2qp(1-p).
$$

For the ordinary decision, copy $Y$ and invert the copy if two independent fair bits are both one. A classical device has the same 75% success and $1-H_2(1/4)=0.18872187554$ bits of mutual information for a uniform rule. The [path comparison](rule_study.py) feeds the last action XOR the parity of the round number back as the next rule. Both starting rules and all twelve-action histories gave matching probabilities to within $4.86\times10^{-17}$. More generally, replacing each fresh classical-output trial by a kernel with the same conditional probabilities leaves every such feedback history unchanged by the chain rule. This argument excludes coherent access to the unused outputs.

## A task that uses the returned pair

Issue independent uniform questions $x,y$ after separating the stations. Give one station $R$ and the other $A,Y$. They cannot communicate until committing bits $a,b$. The second uses its learned memory to flip its answer. An external check scores $a\oplus b=xy\oplus C$. Neither station consults that check.

For each fixed $C$, XORing the four required answers gives one. XORing any local deterministic table gives zero, since each answer occurs twice. At most three questions can be won. Mixtures with question-independent shared randomness obey the same bound. [Enumeration](rule.py) lets even the first station know $C$ and attains 3/4 among 256 tables. One extra message carrying $x$ after the questions allows perfect success even with fair individual outputs. Isolation is an assumption that cannot be inferred from those marginals.

Use the [CHSH game](https://eu-de.quantum.cloud.ibm.com/learning/en/courses/basics-of-quantum-information/entanglement-in-action/chsh-game) with $Z,X$ at the first station and $Z\cos t\pm X\sin t$ at the second. Before the record flip the surviving correlations are $\langle ZZ\rangle=1$ and $\langle XX\rangle=v=2(1-q)\sqrt{p(1-p)}$ in these planes, with zero mixed terms. Hence

$$
W=\frac12+\frac{\cos t+v\sin t}{4}.
$$

With fixed $t=\pi/4$ and $p=1/2$, this gives $W=1/2+F/(2\sqrt2)$. Only $F>1/\sqrt2$ beats the local ceiling with those axes. Setting $t=\arctan v$ in advance instead gives $1/2+\sqrt{1+v^2}/4$ and costs a calibration of the channel. The fixed axes can perform worse than a classical strategy.

| $p$ | $q$ | Rule correct | Ordinary decision correct | $F$ | Fixed-axis $W$ |
|---:|---:|---:|---:|---:|---:|
| 1/2 | 0 | 1 | .75 | 1 | .853553 |
| 1/2 | 1/2 | 1 | .75 | .75 | .765165 |
| 1/2 | 1 | 1 | .75 | .5 | .676777 |
| 3/4 | 0 | 1 | .75 | 1 | .829870 |
| 3/4 | 1/2 | 1 | .75 | .8125 | .753323 |
| 3/4 | 1 | 1 | .75 | .625 | .676777 |

Replacing the record by an independent fair bit gives $1/2$, flipping it gives $1-W$. We checked each rule separately on the entire quarter-step grid, including unentangled endpoints, positivity, normalization and both local marginals. The maximum absolute discrepancy was $3.34\times10^{-16}$ or less. This is a resource comparison under conventional quantum mechanics. A centralized classical computer evaluated it.

For the balanced pair, a reversible phase shift of $\pi/2$, a retained orthogonal tag and complete dephasing all give $F=1/2$ and $W=0.676777$ to six places. The imaginary quadrature of $2\rho_{11,00}$ is one in the first case and zero in the others. Reversing the tagging gate before decoding restores the pair. If the tag is inaccessible forever, experiments restricted to the same reduced state and the same subsequent channels cannot distinguish a hidden tag from the projected mixture. Loss of interference alone cannot establish irreversibility or elementary volition.

## Which clock counts?

[Timed protocol](time-protocol.md) · [Route and markers](branch_clock.py) · [9,600 comparisons](timing.json)

Let the observer send a carrier to a remote objective $G$ at distance $d$ links. Use the [early or late order](echo.md). Make $m$ decisions with the same probe and fresh decision blanks. Uncompute the carrier each time. The two trips out and back, remote gates and two decision slots expose $L=4d+4$ slots per round. Loading and clearing cost two additional slots per round, and preparing and decoding the reply cost three per experiment. The elapsed duration is $s[m(L+2)+3]$ at external slot duration $s$.

Each marked interaction rotates a fresh environment bit conditional on the carrier. If the carrier distinguishes branches, the corresponding marker overlap multiplies the fringe. Compare four candidate prescriptions calibrated to the same synthetic $b=15/16$ in one early round with $s=d=1$. The early active predictions for $2F-1$ are $b^{msL/8}$ per exposed duration, $b^{mL/8}$ per exposed update, $b^m$ per write from carrier to decision, and $b^m$ per designated use. The last prescription requires the gate role as an additional input. A microscopic law cannot consult a future assessment of usefulness.

| One early round | Duration $F$ | Update $F$ | Write $F$ | Designated use $F$ |
|---|---:|---:|---:|---:|
| $d=1,s=1$ | .968750 | .968750 | .968750 | .968750 |
| $d=1,s=4$ | .886238 | .968750 | .968750 | .968750 |
| $d=4,s=1$ | .925499 | .925499 | .968750 | .968750 |
| $d=4,s=4$ | .762230 | .925499 | .968750 | .968750 |
| $d=1,s=1$, write and unwrite an extra scratch bit | .961248 | .961248 | .911987 | .968750 |

The disposable writes contribute two more slots and change the write exponent to $3m$. Bypassing the remote answer leaves the local rule and halves success averaged over goals. Sending only the decoded reply leaves $F=1$ even with markers, since the carrier now has identical values on the two branches. The markers themselves can still change. The largest discrepancy was below $2.45\times10^{-15}$. Varying elapsed time distinguishes specified channels in this experiment. Nothing here calibrates subjective duration.

## Removing the external gate sequence for one round

[Protocol](clock-protocol.md) · [Hamiltonian](cursor.py) · [Results](clock.json) · [Earlier construction](../process_budget/realization/receiver/dynamics.md)

The clock carries the message. Give each program step a separate physical clock label, including revisits to the same location. For $n=4d+9$ steps, hopping from label $j$ to $j+1$ applies the local unitary $U_j$ with strength $\omega\sqrt{(j+1)(n-j)}$. Include the Hermitian conjugate hop. Use $\omega=\pi/(2ns)$. Undoing the cumulative gates in the basis at each label maps this Hamiltonian to $2\omega J_x$ for spin $n/2$. Starting at label zero, the midpoint probabilities are $\binom{n}{j}2^{-n}$ and the final clock reaches label $n$ at $ns$. The initial mean energy in this convention is zero and the variance is $n\omega^2$. Both are conserved.

We propagated the coupled Hamiltonian directly, retaining all $64(n+1)$ amplitudes for $R,A,Y,D,M,E$ and the clock in each fixed rule and goal sector. We compared the four sectors, both orders, with and without a single write marker, five distances and four speeds against the two-branch calculation. The 320 intact comparisons, including norm, energy moments and midpoint distribution, agreed within $4.89\times10^{-15}$. Both broken-link controls lost the endpoint. At $d=s=1,C=0,G=1$ the marked early round has $F=.96875$ and marker-inclusive return $.9384765625$. The late round has $F=1$ but marker-inclusive return $.87890625$.

The Hamiltonian encodes the program in its couplings. It needs a prepared reference, clock, blank work, marker, fixed supports and a timed read. Changing $s$ changes the hardware. This nearest-neighbour hopping model supplies neither an exact light cone nor support recoil. The separated game is a separate measurement contract. We have no autonomous reset or derivation of the marker strength.
