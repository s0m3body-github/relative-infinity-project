# How much does an identical forward experiment determine?

[Study](README.md) · [First prediction](replacement.md) · [First results](loop.json) · [Revised prediction](extension.md) · [Full propagation](extension.py) · [Test results](echo.json)

## The initial failure

The primary holds a probe $A$ entangled with the reference $R$. Given a fixed basis bit $C$, its reply qubit is initially $Y=A\oplus C$. In the early order send a coherent copy of the computational bit to the remote unit, add the remote goal $G$ there, return the message and copy its XOR with $A$ to a blank decision $D$. Reverse the route and decode $Y$ locally. In the late order decode $Y$ first and omit the extra action XOR. A clean round in either order gives

$$
Y=C,\qquad D=C\oplus G.
$$

All gates are reversible on arbitrary inputs. Copying a basis bit means a CNOT, which generally entangles its target with a superposition. There is no duplication of an unknown quantum state. Each diagnostic uses a separate preparation.

We replaced one message with a fair donor in two ways. A swap with half of a Bell pair replaces every input by the maximally mixed state at the public port. XOR with a fair bit instead produces $(\rho+X\rho X)/2$, preserving the two $X$ eigenstates. The first early test produced identical fair decision histograms in the two treatments. Their probe fidelities were 1/2 and 1. In both cases projecting the entire work back onto its blank succeeded with probability 1/2.

**Two registered expectations failed.** I expected a preceding phase rotation to affect the returned state in the masking treatment, and expected its donor blank to be restored. In that treatment, the phase commutes through the intervening basis operations and cancels in the inverse. The decision remains correlated with a donor bit. Reversing the other gates cannot undo that copy. The [original executable expectations](forecast_replacement.py) and the [regression](test_extension.py) record both. These corrections were anticipated during gate construction, before reading the first scores. The failed forecast was run unchanged.

## A sharper question

[Prior work and a short alternative construction](../../repo/publication/diligence/papers/literature.md#device-specific-reversal) isolate what is specific to the retained decision.

Could full characterization of the forward operation settle the discrepancy? Require the **same isometry into the message and every work register**, including its action on superpositions. Even that leaves the following range under device-specific reversal.

**Proposition.** For the early circuit below with a balanced probe, a forward device that completely replaces the message by $I/2$ can have any probe return fidelity in $[1/2,1]$. A common forward isometry realizes the entire range. Returning the message and donor to their initial joint blank succeeds with probability exactly $1/2$ throughout. Joint return including the probe also succeeds with probability $1/2$.

### Proof

Use message $M$, blank environment $E$ (including the purification of any donor), and $J|s\rangle=|s,0_E\rangle$. Write $U$ for the intervention on $ME$. Complete replacement requires

$$
\operatorname{tr}_E UJ\rho J^\dagger U^\dagger=I_M\operatorname{tr}(\rho)/2
$$

for every input operator. This forward marginal has no dependence on the message even in the presence of a reference. It does not stipulate permanent isolation. The return explicitly accesses the other outputs via $U^\dagger$.

Let $K=U^\dagger Z_M U$. Then $J^\dagger KJ=0$ by the condition above. Hence $w_s=KJ|s\rangle$ are orthonormal, both orthogonal to the input subspace. Put $s=a\oplus C$ for action branch $a$. The outbound copy starts with $X_M^s$. In the $D$ basis $|+\rangle,|-\rangle$, copying the decision applies identity on the plus branch and the signed carrier observable on the minus branch. Pull that observable back through $U$, undo the first copy and suppress the final factored $Y=C$. This gives the conditional work vector

$$
|\chi_a\rangle=
\frac{|+\rangle_D|0,0_E\rangle
 +(-1)^{a+G}|-\rangle_D X_M^s |w_s\rangle}{\sqrt2}.
$$

Every minus term has the donor outside its initial subspace. Thus work success and joint success both equal the plus weight, $1/2$. This includes all entanglement with the work and leaves the decision untouched.

For $C=0$ define $h=\langle w_1|X_M|w_0\rangle$. Then

$$
v=\langle\chi_1|\chi_0\rangle=\frac{1-h}{2},\qquad
F_{RA}=1-2p(1-p)(1-\operatorname{Re}v).
$$

For $C=1$ the overlap is conjugated. By Cauchy–Schwarz $|h|\le1$. The normalized complex fringe therefore lies inside a disk of radius $1/2$ centred at $1/2$. At $p=1/2$ this gives $F_{RA}=(3-\operatorname{Re}h)/4$. After late decoding both work vectors are identical, so $F_{RA}=1$.

### Attaining every point

In basis order $M,B,P$, prepare a Bell pair on $BP$ from blank qubits then swap $M,B$. Call this $U_0$. Precede it by $W^\dagger$, with $W$ the identity except on the plane spanned by $|110\rangle,|001\rangle$, where it acts as

$$
W=\begin{pmatrix}
 h^* & -\sqrt{1-|h|^2}\\
 \sqrt{1-|h|^2} & h
\end{pmatrix}.
$$

All devices satisfy $U_0 W^\dagger J=U_0 J$ exactly. We have $U_0^\dagger Z_M U_0=X_B$, so $w_0=|010\rangle$ and $w_1=h^*|110\rangle+\sqrt{1-|h|^2}|001\rangle$. Their required matrix element is $h$. This proves attainability, including the boundary.

| $h$ | Balanced early fringe at $C=0$ | Probe fidelity | Joint fidelity |
|---|---|---:|---:|
| $+1$ | $0$ | 0.5 | 0.5 |
| $0$ | $1/2$ | 0.75 | 0.5 |
| $i$ | $(1-i)/2$ | 0.75 | 0.5 |
| $-1$ | $1$ | 1 | 0.5 |

The forward input never occupies the two directions on which $W$ acts. Copying the decision populates directions that the inverse can distinguish. **The permitted future operation is part of the equivalence question.** A fixed common return $U_0^\dagger$ instead leaves every implementation with the same result. Erasing $D$ before reversal restores all preparations. The models differ physically in their available controls. No identical complete worlds with identical future laws diverge here.

## Numerical challenge and limits

We checked 644 unitaries including 384 random extensions, the four named examples and 256 points on polar spokes. Each faced basis and off-diagonal matrix units, complementary inputs, both goals and rules, three Schmidt weights, both decoding orders, erased and retained records, a common inverse and a sign reversal for the dephasing control. This gave 46,368 full pure-state returns with largest discrepancy below $1.45\times10^{-15}$. A wrong blank preparation fails the channel check. The algebra establishes the continuous disk. Sampling checks its implementation.

This comparison is related to [implementation dependence under coherent control](https://arxiv.org/abs/1810.09826) and the [quantum no-hiding experiment](https://arxiv.org/abs/1004.5073). Here even the forward purification agrees. We supply a particular decision and access to the actual reverse circuit. We claim no priority. Destruction of the donor or arbitrary recovery in place of that inverse changes the problem. No awareness assumption entered this derivation.
