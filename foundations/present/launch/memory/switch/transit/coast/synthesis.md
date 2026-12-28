# How many delayed copies can make one timing measurement?

[Forecast](synthesis-plan.md) · [Construction](synthesis.py) · [Scheduled checks](synthesis_study.py) · [Physical approach](timing.md)

The local clock has eight oscillators. One ordinary contact reads a quadratic form in their positions and momenta at first order in the interaction. A shaped contact also responds to the rate at which that form changes. Can the two instruments have exactly the same leading response on every input?

**For linear combinations of delayed readings the smallest total absolute weight is $\sqrt{17}/4$. Achieving that minimum needs 32 distinct phases per channel.** This is a result about the specified class of real linear instruments. It leaves open cheaper ways to produce a sign, architectures that change the interaction, and designs that tolerate some error.

## The limit comes from the fastest harmonic

Write $f(\theta)=q(R(4\theta)x)$ with $q(x)=x^TAx/2$ and $R$ free evolution. Products of modes $1,\ldots,8$ give sums and differences through $n=16$. The desired reading is
$$
\mathcal L(f)=f(0)+b f'(0),\qquad b=h/4,\qquad h=1/16 .
$$
A delay $4\theta$ in model time supplies $f(\theta)$. The opposite channel has $-b$ in place of $b$. Consider arbitrary real weights on those delayed measurements. Their total absolute value measures the gain needed when a lossless split allocates fractions of a fixed signal budget and each output can be wired in either orientation.

Put $\phi=\arctan(nb)$ and $L=\sqrt{1+n^2b^2}$. The function $g(\theta)=\cos(n\theta-\phi)$ is bounded by one and $\mathcal L(g)=L$. Therefore
$$
L=\sum_j w_jg(\theta_j)\le\sum_j|w_j|.
$$
Equality requires every nonzero term to have $|g(\theta_j)|=1$ and the correct sign. This confines the support modulo $2\pi$ to
$$
\theta_j=(\phi+j\pi)/n,\qquad 0\le j<2n .
$$
The same argument works for a finite signed measure with its total variation as budget. A positive normalized average alone cannot supply gain greater than one.

## The weights and their uniqueness

Reproducing the complex harmonics requires $\sum_jw_j e^{ik\theta_j}=1+ikb$ for $-n\le k\le n$. On the permitted equally spaced nodes the equations $-n<k\le n$ determine the weights uniquely by Fourier orthogonality. For the highest harmonic, $(1+inb)e^{-in\theta_j}=(-1)^j L$ is real. Hence the inverse transform gives real weights and also satisfies the omitted negative harmonic.

For an explicit form set
$$
D(t)=1+2\sum_{k=1}^{n-1}\cos(kt)+\cos(nt)=\sin(nt)\cot(t/2).
$$
A finite geometric sum gives the last identity. The real inverse transform is $[D(\theta_j)-b D'(\theta_j)]/(2n)$. The term containing $\cot(\theta_j/2)$ vanishes because $\sin\phi=nb\cos\phi$. This leaves
$$
w_j=\frac{(-1)^j b\sin\phi}{4n\sin^2(\theta_j/2)}.
$$
All $2n$ coefficients are nonzero and have the signs required for equality. The negative channel uses the mirrored phases and the same weights. The two sets of phases are disjoint here. Zero delay need never be used. This proof specifies the minimum number of phases **at minimum gain**. It does not impose that count on an arbitrary higher-gain device.

For a fixed matrix, demanding equality of quadratic forms on all $x$ is equivalent by polarization to equality of symmetric matrices. Under free rotation the Fourier components of $R^T A R$ carry distinct characters. If its $k$th matrix coefficient is nonzero, the corresponding scalar moment equation is necessary. To see this, also apply the matrix identity to each freely rotated input and compare its $k$th Fourier coefficient. The numerical shape check recorded nonzero matrix components for all 17 nonnegative harmonics of this calibration. The argument for the whole trigonometric space is independent of that numerical observation.

## What must actually be built?

Each of the two channels receives half the input spring energy and half the kinetic allocation. Inside a channel use shares $a_j=|w_j|/L$ and a common contact matrix $LA$. A sequence of the [matched rotations](../../balance.md) realizes the split with 63 initially empty eight-mode banks for the 64 outputs. The amplitude in each sub-bank is multiplied by $\sqrt{a_j}$ relative to the half signal. All masses in that arm are scaled by $a_j$. The spring equations are linear for a given carrier trajectory, and the forces on the carrier are quadratic in the springs. This scales forces and momenta by $a_j$ while preserving the trajectories exactly. This is why the calculation can integrate the equal-mass system and weight its outputs. The [scaled-mass test](test_synthesis.py) checks the extreme shares directly.

Each arm runs backwards into a harmonic track with the prescribed half-period and then through the same contact. The two channels have identical spatial couplings. The cost of this simplification is a set of calibrated returns, different masses and a larger common gain. The nominal support impulse magnitudes sum to $4E_0/v_0$ across the full apparatus. The smallest share is approximately 0.00005745 of one channel. It has only 2.87 detector units of incident kinetic energy. The required highest angular return frequency is about 51.30 per model time. The longest wait is 25.07 model units before contact begins. Blank space, reaction and the high frequency are substantial assumptions.

An ideal pointer receives a signed translation from each local outgoing momentum. A canonical shear generated by $G=\sigma P_z p_j$ shifts a pointer coordinate $z$ by $\sigma p_j$ and the conjugate carrier position by $\sigma P_z$ in normalized units. A pointer prepared with zero conjugate momentum has no such displacement of the carrier. Translations commute. A bank of occupied slots prevents reuse or early reporting. The implementation uses exact addition on the supplied binary momenta to represent this ideal accumulation. Quantize once and then use the [two-record gate](../veto/decision.md). The digital control quantizes each contribution first. An unknown pointer offset, thermal noise, finite precision during storage and generating the shear autonomously remain physical costs. The observer never receives the flight settings or the answer key.

The interpolation identity holds for the free quadratic reading. At finite coupling the carrier changes the spring motion. A reproducible first-order identity alone does not establish exact equality of the final marks or complete states. Even an identical pair of marks leaves additional carriers and spring banks that can interact again.
