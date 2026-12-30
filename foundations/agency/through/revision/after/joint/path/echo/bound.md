# What the returning field can change

[Overview](README.md) · [Routing and references](returns.md) · [Limits from energy](energy.md) · [Trial design](protocol.md)

## Which states does the claim cover?

Keep the [original preparation and comparison](../bound.md). The first and distant stations draw independent fair questions $x,y$. The first result $R$ is fixed before a private uniform signed permutation $G$ on one qubit $Q$. An equivalent series of independent gates has no intermediate access to $Q$. The delayed masked question $z$ is fair and independent of the switch and preparation. The late answer $S$ and distant answer $W$ are committed before revealing the scoring data. The distant side is isolated throughout. Set $D_0=Z,D_1=X$. Only the analyst translates $G^\dagger D_zG=eD_k$ and $S'=eS$. The exchange bit is $w=z\oplus k$.

Set $U=RW(-1)^{xy}$ and $V=S'W(-1)^{ky}$. The four means and the proposed score are

$$
a=\sqrt2 E[U],\quad m=\sqrt2 E[V\mid k=x],\quad o=\sqrt2 E[V\mid k\ne x],\quad
h=E[RS'\mid k=x],\qquad J=(1-d)a+bm+co+dh .
$$

Assume quantum mechanics within each prior, possibly conditioned on earlier history. Allow the union of three explanations, chosen separately in each prior.

1. The first Bell comparison stays at or below two, so $a\le1/\sqrt2$.
2. The late comparison stays at or below two, so $m+o\le\sqrt2$.
3. For at least one first question $x$ and every possible $R$ on it, the full extension on $QMB$ is a mixture in which $QB$ is product in each term. The late memory $M$ can purify that product. The remote system is $B$.

The third condition allows extra paths carrying the actual spin while a separate probe enters the switch. [A separable marginal](../protocol.md#one-bit-can-hide-a-connection) alone does not ensure the stated decomposition of the extension.

## A return depending only on the exchange

First suppose a joint field in state $\sigma_w$ arrives independently of $QMB$ given the exchange. It can include phase references. The late measurement $E_z$ is an arbitrary Hermitian contraction on all local systems. The coefficient $F_z=\operatorname{tr}_Q[(D_z\otimes I)E_z]/2$ is a contraction. Averaging over the two independent signs kills all other Pauli terms as [before](../bound.md#hide-both-signs-and-the-exchange). The translated observable for $k$ becomes $D_k\otimes L_k$ with

$$
L_k=\tfrac12\sum_z\operatorname{tr}_{\rm field}[(I\otimes\sigma_{z\oplus k}) F_z],\quad
\|L_k\|\le1,\quad \|(L_0-L_1)/2\|\le D=\tfrac12\|\sigma_0-\sigma_1\|_1 .
$$

For nonnegative $u,v$, choose $P$ so that

$$
\|u\sigma_0+i v\sigma_1\|_1 \le \sqrt{u^2+v^2+2uvP}.
$$

The trivial value 1 always works. [Complementary photon sectors](returns.md#how-the-parity-enters) give much better choices for the listed models. Interchange of $\sigma_0,\sigma_1$ leaves the norm unchanged by adjunction and multiplication by $i$. Taking matrix elements of $uL_x+i vL_{1-x}$ between two unit memory vectors leaves, for each $z$, a contraction on the field paired with one of these complex combinations. Trace duality and averaging give the same upper bound for the operator norm. Either sign of $i$ works.

## Constraints on the four means

Use the [two-reflection reduction](../bound.md#two-disks-and-one-sign-constraint) for the distant binary measurements. In each block let the normalized axes be $Z_B,X_B$, with matching and other lengths $s,t\ge0$, $s^2+t^2=2$. Relabel the axes on $Q$ correspondingly. The block contributions are $(sK,sM_0,tO,H)$ where

$$
K=R\langle Z_B\rangle,\quad M_0=\langle Z_Q L_x Z_B\rangle,\quad
O=\langle X_Q L_{1-x} X_B\rangle,\quad H=R\langle Z_Q L_x\rangle .
$$

The first distant sign anticommutes with the operator for $O$. The commuting measurements for $K,H$ have product mean $M_0$. Thus $K^2+O^2\le1$ and $|K|+|H|\le1+|M_0|$ still hold.

For the other pair, $Z_Q$ and $X_Q X_B$ anticommute. In axes where these two reflections are $X,Y$ on a common factor, the real linear combination of the operators for $H,O$ has off-diagonal blocks $u L_x\pm i v L_{1-x}$ up to signs. Consequently

$$
u|H|+v|O|\le\sqrt{u^2+v^2+2uvP}.
$$

For $A,B',V'\ge0$ split the coefficient $V'$ between the $K$ and $H$ inequalities in the ratio $A:B'$. Concavity of the square root then gives

$$
A|K|+B'|H|+V'|O|\le
\sqrt{(A+B')^2+V'^2+2P B'V'} .
$$

When $A+B'=0$ use $|O|\le1$.

On a product component a second constraint is

$$
|M_0|+|O|\le 1+D.
$$

Write the two $L$ operators as their half-sum plus or minus their half-difference. Apply the [product trace-norm inequality](../bound.md#what-an-independent-probe-cannot-do) to each common operator separately. For any signs of the means, one operator multiplies $ZZ+XX$ and the other $ZZ-XX$ up to overall signs. Their norms are bounded by 1 and $D$. This step is valid for arbitrary joint processing at the late site.

## From each constraint to one ceiling

Use $0\le d\le c\le1$ and $0\le b\le c$. Subtract $(1-c)a$ on the first class and $b(m+o)$ on the second, adding back their respective limits. Use the preceding inequalities on the remaining terms, with $|M_0|\le1$. In the first class, the square root has argument $((c-d)s+d)^2+c^2t^2+2Pdc t$. In the second it is $((1-d)s+d)^2+(c-b)^2t^2+2Pd(c-b)t$. Each is concave in $s^2$ before and after the square root. Both first questions have the same unconditional distant block weights and swap $s,t$. Averaging places the maximum at $s=t=1$. The ceilings are

$$
N_1=(1-c)/\sqrt2+b+\sqrt{2c^2+2Pdc},\qquad
N_2=\sqrt2 b+\sqrt{1+(c-b)^2+2Pd(c-b)} .
$$

For the product question, set $w'=(1-d)s+d$. Spend $\lambda$ of both the $K,H$ coefficients on their commuting sign constraint. Use the product inequality on the resulting $(bs+\lambda)|M_0|$ and set $y'=\max(0,ct-bs-\lambda)$. Any $0\le\lambda\le\min((1-d)s,d)$ yields

$$
C=\lambda+(bs+\lambda)(1+D)+\sqrt{(w'-2\lambda)^2+y'^2+2P(d-\lambda)y'} .
$$

The other first question contributes at most

$$
C'=bt+\sqrt{((1-d)t+d)^2+(cs)^2+2Pdcs}.
$$

Maximize $(C+C')/2$ over all distant lengths and take the maximum with $N_1,N_2$. The [interval calculation](certificate.py) brackets $s^2$ in 8,192 cells, increasing $s$ and $t$ separately for the original nonnegative absolute terms before choosing $\lambda$. It clips $(4w'-3(ct-bs))/5$ to the allowed range. Square roots are rounded upward by integer square root at scale $10^{22}$. The two old ceilings are retained whenever larger. See [exact rationals](certificate.json).

With $d=0$ the field penalty $P$ disappears. At $D=0.22$ the product ceiling is below 1.404299 and the original full 1.40438796 bound survives. At $0.24$ the safe ceiling rises to 1.40691259. The forecast loses its gap by $0.26$. These are sufficient checks, with no claim of an optimal threshold. The [energy argument](energy.md) gives conditions under which the first of these conclusions survives a shared memory. A field revealing the signs requires a different calculation.
