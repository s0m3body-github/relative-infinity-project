# Which launch errors can a mechanical coordinate ignore?

[Forecast](guide-plan.md) · [Component solver](guide.py) · [Guided pair](../internal.md)

Put three equal sliders on a common longitudinal guide. The disturbance can move all three sideways together or give one end more speed than the other. The meter compares the motion of the middle slider with that of the ends. A uniform push and a steady gradient both disappear from this difference. A push concentrated on the middle slider does not.

## Exact separation with reaction

Use $n$ equal parts, total mass $M$, common forward position $s$, and lateral coordinates $z_i$ measured from neutral. Put $\langle a,b\rangle=n^{-1}\sum_i a_i b_i$. Choose a unit mode $g$ in this metric, orthogonal to the constant vector. Replace the former half separation by $y=\langle g,z\rangle/\ell$ in the [same potential](../derivation.md). The kinetic energy is
$$
K=\tfrac12 M\left(\dot s^2+\langle\dot z,\dot z\rangle\right).
$$
Write $z=\ell yg+z_\perp$. Orthogonality removes the cross term. The conjugate momentum of $y$ is $\ell\sum_i g_i p_i$, with $p_i=M\dot z_i/n$. The active mode therefore has the same equations as the two-part guide, including the reciprocal forces on the springs. The perpendicular modes move freely. Neither changing their initial positions nor changing their velocities can affect $y$, the forward trajectory or the evolving springs if the active and forward initial conditions stay fixed. The collective meter reads $v_0\sum_i g_i p_i$ at exit. Quantizing the individual impulses before taking the combination is a different instrument.

For three parts, the vectors
$$
1=(1,1,1),\qquad b=\sqrt{3/2}(1,0,-1),\qquad g=(1,-2,1)/\sqrt2
$$
are orthonormal. The admitted disturbances are combinations of $1$ and $b$ in both position and velocity. Changing the velocities by $\epsilon v_0 b$ or $\epsilon v_0 g$ adds the same kinetic energy $E_0\epsilon^2$ to a straight launch. Only the latter changes the incident reading, by $2E_0\epsilon$. With misalignment $g_\theta=g\cos\theta+b\sin\theta$, a gradient projects onto the active coordinate with coefficient $\epsilon\sin\theta$. The entire active evolution follows that projected input. No external estimate is subtracted at the meter.

These statements condition on fixed forward velocity. A tilt at fixed total energy also changes that velocity. The labels are fixed to the apparatus. Affine dependence on arbitrary physical positions after the sliders move is a different condition. A subsequent collision with one part could distinguish the freely moving modes. Even their total kinetic energy may be different. The result justifies ignoring them only for the specified contact and collective readout.

## How many parts are needed?

Suppose the launch disturbance on distinct attachment labels is an arbitrary polynomial of degree at most $d$. A nonzero linear coordinate cancelling every such disturbance requires **at least $d+2$ parts**. If $n\le d+1$, interpolation permits arbitrary values on all $n$ labels. A linear functional that vanishes for all those values is zero. At $n=d+2$, the polynomial evaluations have rank $d+1$, so there is a one-dimensional orthogonal complement. On equally spaced labels take the alternating binomial coefficients of order $n-1$, normalized in the above metric. Their contraction with any polynomial of lower degree is its vanishing finite difference up to sign. This proves both the lower bound and attainability in the stated class.

This result does not give a free way to suppress arbitrary noise. The initial mode must still be prepared, and the guide must implement the specified weights in both the potential and the meter. An unknown error along the active coordinate remains fully effective. A claim about weighted guides in this mechanical model cannot select a universal rest frame.
