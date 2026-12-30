# Can another route account for the response?

[Overview](README.md) · [Device and costs](protocol.md) · [Earlier operator argument](../../bounds.md) · [Checks](reproduce.md)

## The physical boundary

Fix a classical prior before the questions. It may include earlier trials, the choice of strategy and a mixed state. Require the quantum law within each component. The first and distant questions $x,y$ are independent fair bits. No communication between the sites is allowed until every sign is fixed. Commit the first result $R$. At the local site, one qubit $Q$ passes once through a trusted switch. Everything else available to the later reader is memory $M$. That includes arbitrary extra quantum channels and returning fields, provided they have no independent access to the private gate. Let $B$ be the distant system. Its single answer $W$ serves both comparisons.

A rival can choose a first question for which, after either committed answer of positive probability, the full state on $QMB$ is a mixture of states with

$$
\operatorname{tr}_M\rho_{QMB}=\rho_Q\otimes\rho_B .
$$

Each term may have arbitrary correlations through $M$, even a purification of the displayed product. The mixture may depend on $x,R$. This covers sending an independently prepared probe while keeping the original system elsewhere, including a locally entangled probe. It covers a classical continuation in which, conditional on saved data, the late systems are independent of the distant station. The other first question is unrestricted. A separable marginal by itself gives less information about the full extension, as the [correction-bit example](protocol.md#one-bit-can-hide-a-connection) shows.

## Hide both signs and the exchange

Use $D_0=Z,D_1=X$. Choose $G$ uniformly among the eight signed permutations of these axes, implemented by $I,X,Y,Z$ and the Hadamard matrix times each, ignoring global phase. The levers of the switch do not reach the late reader. For the fair delayed physical request $z$ and raw sign $S$, define $k,e$ through

$$
G^\dagger D_z G=eD_k,\qquad S'=eS.
$$

Only the analyst uses $k,e$ after commitment. Under the [protected masked timing](protocol.md), $k$ is uniform and independent of the first record. The late observable $E_z$ on $QM$ is an arbitrary Hermitian contraction, potentially depending on the first sign and all earlier data. Other independent late inputs conditional on $z$ can be averaged into it. Any processing of the returned system can be pulled back into $E_z$.

Expand $E_z$ in the four Pauli components on $Q$. For fixed $k,z$ there are four gates, with independently fair signs on the two axes. Multiplication by $e$ and averaging kills the identity, the other axis and the $Y$ term. The last cancellation uses the sign of the permutation times the product of the two signs. Averaging over $z$ leaves the effective observable

$$
D_k\otimes L,\qquad
L=\tfrac14\sum_{z=0}^1\operatorname{tr}_Q[(D_z\otimes I)E_z].
$$

Each Pauli coefficient is half the difference of two diagonal blocks in its eigenbasis. Thus $\|L\|\le1$. Crucially **the same memory observable appears for both logical requests**. The [operator check](switch.py) also tries four rotations and, separately, four sign patterns without an exchange. Both smaller sets fail this identity for some receivers.

## Two disks and one sign constraint

Use $U=RW(-1)^{xy}$ and $V=S'W(-1)^{ky}$. Denote the four population coordinates by

$$
a=\sqrt2\,E[U],\quad m=\sqrt2\,E[V\mid k=x],\quad
o=\sqrt2\,E[V\mid k\ne x],\quad h=E[RS'\mid k=x].
$$

The CHSH scores are $2\sqrt2\,a$ and $\sqrt2(m+o)$. On a logical match $UV=RS'$. Consider the statistic

$$
J=(1-d)a+b m+c o+d h.
$$

For the distant binary measurements, dilate both to reflections $B_0,B_1$ with a common initially blank auxiliary space. In each two-reflection block the sum and difference divided by $\sqrt2$ are orthogonal Pauli axes with nonnegative lengths $s,t$ satisfying $s^2+t^2=2$. This follows by diagonalizing the anticommutator, which commutes with both reflections. Within a sector of fixed squares the normalized sum and difference anticommute. Use the spectral integral if necessary. One-dimensional sectors follow by embedding with a zero coefficient on the missing axis. Tracing unused factors and conditioning on a distant block preserve a product marginal. The unconditional block weights before the local questions are the same for both choices, by isolation.

Fix $x,R$ and call the corresponding axes $Z_B,X_B$ and $Z_Q,X_Q$, interchanging them together for $x=1$. Now $s$ denotes the length for the first question and $t$ the other length. The unscaled coordinates are

$$
K=R\langle Z_B\rangle,\quad M_0=\langle Z_Q L Z_B\rangle,\quad
O=\langle X_Q L X_B\rangle,\quad H=R\langle Z_Q L\rangle.
$$

Contributions to $(a,m,o,h)$ are $(sK,sM_0,tO,H)$. The operator for $O$ anticommutes with the operators for both $K$ and $H$. All have norm at most one. Squaring any real linear combination in each pair gives

$$
K^2+O^2\le1,\qquad H^2+O^2\le1.
$$

The commuting variables for $K,H$ have product mean $M_0$. The ordinary sign inequality gives $|K|+|H|\le1+|M_0|$ by choosing the signs of both variables so their means are nonnegative. It also holds for a bounded outcome of $L$.

## What an independent probe cannot do

In a product component we also have

$$
|M_0|+|O|\le1.
$$

Here is a proof allowing the probe's partner and the original spin to be processed jointly. Write $\sigma=\rho_Q\otimes\rho_B$ on the two qubits. Conditioning the two-qubit state on the positive and negative effects $(I\pm L)/2$ gives a signed difference $\Delta$ between $-\sigma$ and $\sigma$. Hence $\Delta=\sqrt{\sigma}F\sqrt{\sigma}$ with $\|F\|\le1$ on its support. Each signed sum is bounded by the trace norm of $\sqrt{\sigma}(ZZ\pm XX)\sqrt{\sigma}$.

For the plus sign use $ZZ+XX=2(P_{\Phi^+}-P_{\Psi^-})$. With $p,q$ the two Bell diagonal entries of $\sigma$ and $j$ the cross entry, the squared trace norm is $4[(p+q)^2-4|j|^2]$. Substitution of local Bloch vectors $u,v$ gives

$$
(1-u_y^2)(1-v_y^2)-(u_z v_x-u_x v_z)^2\le1.
$$

Conjugating one side by $Z$ gives the other sign. [The direct comparison](disk.py) checks 101,000 cases, including complex states. This proof allows all extensions of a product state. It does not impose a dimension limit on the receiver's memory.

## A ceiling for the union

Allow any mixture of first score at most two, second score at most two, and an independent probe or classical continuation for at least one first setting. A different failure may apply on each prior. The following bounds use $0\le d\le c\le1$ and $0\le b\le c$.

**First score.** Subtract $(1-c)a$ and add at most $(1-c)/\sqrt2$. For the remaining expression use both disks and $M_0\le1$. At fixed $s,t$ the upper bound is $bs+\sqrt{((c-d)s+d)^2+c^2t^2}$. The square root is concave in $s^2$ since its argument is affine plus a nonnegative multiple of $s$. Averaging over the swapped lengths gives the maximum at $s=t=1$. The ceiling is $b+(1+c)/\sqrt2$.

**Second score.** Subtract $b(m+o)$ and add at most $\sqrt2 b$. Now use $\sqrt{((1-d)s+d)^2+(c-b)^2t^2}$ and the same concavity. This gives $\sqrt{1+(c-b)^2}+\sqrt2 b$. In the wider [exploratory grid](score.py) subtract only $\mu(m+o)$ with $0\le\mu\le b$. The leftover $b-\mu$ must be included. Both final designs use $\mu=b$.

**Independent probe on one question.** Put $w=(1-d)s+d$. Take any $0\le\lambda\le\min((1-d)s,d)$. Pay for $\lambda(|K|+|H|)$ with the sign constraint and use $|M_0|\le1-|O|$. The remaining two disk terms are at most $(w-2\lambda)\sqrt{1-O^2}$. This gives the bound

$$
F(s,t)=2\lambda+bs+
\sqrt{(w-2\lambda)^2+\max(0,ct-bs-\lambda)^2}.
$$

The unrestricted question gives $bt+\sqrt{((1-d)t+d)^2+c^2s^2}$. Average the two bounds and maximize over all distant lengths. The [rational check](rounded.py) divides $s^2$ into 8,192 intervals. For each, increase $s,t$ independently to rational upper endpoints **before** applying the inequalities to the nonnegative absolute terms. Clamp $(4w-3(ct-bs))/5$ to the allowed multiplier interval there. Enclose each square root from above using integer square root at scale $10^{22}$. A particular valid multiplier suffices, even if it is suboptimal.

| Statistic | First ceiling | Second ceiling | Independent probe on one question | Safe ceiling |
|---|---:|---:|---:|---:|
| Four terms | 1.384420448 | 1.384420448 | 1.343549456 | **1.38442046** |
| Three terms | 1.404387942 | 1.404387942 | 1.376227681 | **1.40438796** |

Bounds are rounded up. [Designs and forecasts](protocol.md) specify the actual coefficients. A population excess requires positive prior weight outside all three classes. This excludes the defined detour for either first question on those components. The score need not diagnose a particular trial or locate an experience. These are sufficient inequalities. The exact boundary of the earlier unmodified full-table experiment remains open.
