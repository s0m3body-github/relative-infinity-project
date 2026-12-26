# Why two readouts of one clock can have opposite signs

[Study](README.md) · [Prediction before reading](detector.md) · [Original results](fringes.json) · [Refinement plan](resolution.md) · [Higher resolution](resolved.json)

The wave leaving a source, the perturbation of a bound pair and the number recorded by a detector are three different physical quantities. This experiment uses the [same saved field](motion.json) twice. Only the analyzer changes. In one case even the sign of the clock shift depends on that choice.

## Hold the source and exposure fixed

Use the radius-8 layer, the **upper** level of the lightest local emitter, shared scale variations and the prepared joint motion. Place the equal-mass clock at radius 2. Start the bound states at time zero. Read fresh copies at the two ends of each interval. For a clock gap $\Omega=M_2-M_1$ and emitter mass $M_s$ use the same nominal field normalization as the shell evolution,

$$
 X_0=\frac{\sqrt{2E/M_s}}{\omega},\qquad \epsilon=\frac{\gamma M_s X_0}{a^2},\qquad
 B=\frac{\Phi_{\rm flat}-\Phi_{\rm driven}}{T\Omega\epsilon}
$$

at first order. Positive $B$ denotes a reduction in accumulated clock phase. Here $\epsilon=2.74274\times10^{-7}$ and $\Omega=0.00014553749325$. The entries are normalized derivatives, not fractional changes of order one in the physical frequency.

| Laboratory times | Diagonal pole response | Ordinary mixing | Matched mixing | Rotation from another composition |
|---|---:|---:|---:|---:|
| 0 to 2 | +1.787550 | +0.156074 | +1.787550 | +3.127988 |
| 0 to 64 | +0.100487 | +0.077338 | +0.100487 | +0.080538 |
| 47 to 111 | −0.076640 | **+0.027735** | **−0.076640** | −0.166257 |

The mean energy and inward force are independent checks of the coupling. Let $P_i=7\sum_\mu c_{s\mu}c_{i\mu}u_\mu/r$ so $\delta M_i=-\gamma P_i$. In the same units the mean response is $\gamma\overline{(P_1+P_2)}/[(M_1+M_2)\epsilon]$ and the inward acceleration is minus $a$ times its radial derivative. This uses the gradient of the same shift for a supported test body at rest. In the last window the [motion record](motion.json) gives −0.0780292 and −0.1442381 respectively. There is no independent adjustment to the attraction. This is a linear force coefficient, without integrating a free orbit or adding the receiver's field.

At radius 30 the common field cancels for the prepared motion. The massive fields can matter there. For the upper local emitter, unrestricted field and equal-mass receiver at times 0 to 2, the normalized diagonal beat is +2.54103 while the mean is about $1.81\times10^{-7}$. With the shared restrictions the beat is about $6.17\times10^{-8}$. A zero common outgoing wave does not imply a zero exterior response of every clock.

## What propagates inside the pair?

The [implementation](fringe.py) uses the [original flat squared Hamiltonian](../scales.md) at total momentum zero. The point probe samples the exterior field at its center and applies it uniformly over the one-dimensional relative dynamics. This separation is a model assumption. A resolved spatial probe or an inhomogeneous internal field can couple other momenta. With the uniform probe, reflection symmetry gives an invariant even sector, so the positive and negative momenta can be folded together exactly for this initial state and this gate.

Let $H_j^2=D_j-W_j$ on this finite sector. For scale coordinate $l$ differentiate both energies in $D$, the two normalization factors in $W$, its internal vacuum loops and its bare strengths. In the eigenbasis of the positive root the perturbation column from the ground state is

$$
 h_{jnl}=\frac{\langle jn|\partial_l H_j^2|j0\rangle}{E_{jn}+E_{j0}} .
$$

This follows by differentiating $H_jH_j$. A signed perturbation of the full squared matrix in a seven-coordinate direction checks the analytic column. Its largest discrepancy in the initial run is below $8.73\times10^{-11}$ in norm. The spatial field derivative with respect to the nominal amplitude is
$b_l(t)=-7\gamma\sum_\mu e_{l\mu}c_{s\mu}u_\mu(t,r)/(r\epsilon)$
with $e_{l\mu}$ the mode basis. First-order evolution from the flat ground wave gives

$$
 \delta a_{jn}(t)=-i\sum_l h_{jnl}\int_0^t
 b_l(s)e^{-i(E_{jn}-E_{j0})(t-s)}\,ds .
$$

The phase of the unperturbed ground state has been factored out. Retain every coefficient through the readout. The excited modes carry amplitudes of first order even though their populations start at second order. For the selected 1,536-node example the excited norms per unit $\epsilon$ reach 0.67827 and 0.65902 at time 111. Orthogonality to the original ground states alone cannot eliminate their interference at a different detector.

The integral uses a cubic interpolant and exact oscillatory integrals on each interval. With $z$ the excitation gap times the knot spacing, set $I_j=\int_0^1 s^j e^{-iz(1-s)}\,ds$. Then $I_0=(1-e^{-iz})/(iz)$ and $I_j=(1-jI_{j-1})/(iz)$, using the convergent Taylor series about zero for small $|z|$. For prepared motion a separate solution integrates the two exponentials of the exact sinusoid.

## A physical gate and its selection rule

Let $v_j$ be the flat real ground wave of channel $j$. Denote the two ground-phase-stripped internal states by $\psi_j=v_j+\epsilon\,\delta v_j$. Apply a fixed unitary $U$ on the upper branch. With mixing phase $k\pi/2$, the two outputs are the sum and difference of the lower wave and $i^k$ times the rotated upper wave, with unitary normalization. A degenerate blank bit flips on the lower output. Summing over the unobserved relative momenta leaves

$$
 p_k(t)=\tfrac12[1+\Re(i^k e^{-i\Omega t}J)],\qquad
 J=\langle\psi_1|U|\psi_2\rangle .
$$

The archived pairs of arrays are the four probabilities at zero field and their four first derivatives. Each bit readout gives one outcome. The calculation uses ideal distributions and an independent time and phase reference. Only the bit data enter the inferred phase. Set $Z=p_0-p_2+i(p_1-p_3)$, recover $\partial_\epsilon\Phi=\Im(Z'/Z)$, then difference the two endpoints with the sign above. Blocked read and unconditional transfer have zero contrast. The detector never looks up the held level or the source trajectory.

For ordinary mixing $U=I$. For matched mixing choose the real reflection
$U=I-2dd^T$, $d=(v_2-v_1)/\|v_2-v_1\|$, with identity if the two already agree. Thus $Uv_2=v_1$ and $U^\dagger v_1=v_2$. In $J'$ both excited-state terms vanish by orthogonality. Only the difference of integrated diagonal shifts survives. The result holds for arbitrary time dependence at first order.

There is also a necessity statement for robustness against **arbitrary independent orthogonal perturbations**. With nonzero contrast the phase derivative must vanish for an excited wave and for $i$ times that wave. Both quadratures of its overlap must then vanish. This requires $Uv_2$ parallel to $v_1$ and $U^\dagger v_1$ parallel to $v_2$. A phase-only operation diagonal in relative position can achieve this only for equal ground-wave magnitudes in that representation. Actual incident fields access a more restricted set of perturbations. No claim is made that these conditions are necessary for that subset.

The calibrated reflection requires access to the relative wave and a physical interaction implementing the rotation. Its pulse work, precision and construction cost are unknown. The rotation transferred from the next composition cyclically tests the price of getting that calibration wrong. Internal modes remain distinct states capable of affecting other gates and future exchanges.

## Resolution and controls

The initial 192 and 384 node calculations showed differences as large as 0.15038 in the unrestricted set. Changing momentum coordinates at 384 nodes still changed some readings by 0.00959. These discrepancies motivated [four finer calculations](resolution.py) on the wide map. The largest change over the recorded and sinusoidal detector cases from 1,152 to 1,536 nodes was below $7.92\times10^{-6}$. The largest matched versus diagonal discrepancy over the four finer grids was below $2.37\times10^{-11}$. Those tests address different errors.

| Nodes | Ordinary, recorded | Matched, recorded | Ordinary, sinusoid | Matched, sinusoid |
|---:|---:|---:|---:|---:|
| 576 | +0.02773185 | −0.07663971 | +0.02773185 | −0.07663971 |
| 768 | +0.02773088 | −0.07663971 | +0.02773088 | −0.07663971 |
| 1,152 | +0.02773472 | −0.07663971 | +0.02773472 | −0.07663971 |
| 1,536 | +0.02773480 | −0.07663971 | +0.02773480 | −0.07663971 |

The late sign was selected after the first run. It survives the specified refinement on both drives. The initial comparison of time spacings 1/4 and 1/8 changed some unrestricted readings by 0.00147 and shared readings by $1.02\times10^{-6}$. The unrestricted difference from an exact sinusoid reached 0.000145. All refinements are numerical sensitivity tests. They do not give a rigorous continuum error bar.

The sudden common perturbation is especially useful. For the same local equal-mass material and times 0 to 2 the ordinary analyzer gives +0.106386, the matched analyzer +1 and the transferred one +1.723084. Directly multiplying the whole Hamiltonian gives +1 for all three because it never excites a relative wave. Freezing the bare strengths during the common displacement gives −3.425061 with the matched gate. The [earlier sudden failures](../../dressing/receiver.md) address a different drive and finite gate. Their original criteria remain unchanged.
