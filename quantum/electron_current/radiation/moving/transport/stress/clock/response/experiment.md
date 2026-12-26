# From a source to a stored reading

[Results](README.md) · [Proofs and scope](derivation.md) · [Protocol](protocol.md) · [Receiver](receiver.py) · [Refinement](refinement.py)

## What is actually transmitted?

Take the [direct neutral density kernel](../source.md) of distinguishable complex scalars, with static transfer momentum $k$. The source is initially held in a definite bound level $s$ and has vertex $g_s$. In the static Born approximation the receiving shift of level $i$ is $V_{si}=-g_s^t Wg_i$. Transposition reverses the roles of the bodies. The experiments assume a prescribed stationary distribution of **source matter**. The resulting drive on the clock is determined by $W$.

At the calibrated strength the static inverse has a positive margin. It gives a massive mode and $U_{si}=\lim k^2V_{si}=0$. A pole ratio there is undefined. Retain the nonzero regular response $V_{si}(0)$ as a separate test. For a critical neutral multiplier $c_*$ take $W_*=\lim k^2 W$, the numerator matrix at zero divided by the derivative of the denominator with respect to $k^2$. The archived residue is $-U_{si}/(M_s M_i)$. Restore **both masses and the sign** before differencing the two levels.

For the original two charged fields and a lower 0.20 source, the ordered row of $U$ is

$$
 (-2.4249080023,-2.3984629377,-1.7765028199,-1.7541987410).
$$

All four choices of source reproduce the same two critical ratios. At the final archived momentum $k=0.2/2^{13}$ the largest error in the ratio is $8.74\times10^{-7}$ or less. The [source replay](source.py) recomputes exterior vertices using the parameter integral. It also checks the regular forward matrix and the individual coefficients along the momentum sequence.

At criticality the matrix has rank one. After removing the source factor the mass-normalized receiving charge is

$$
 h_j=x_j+r_0(1+j\eta)y_j,\qquad
 r_0=b\sqrt{\frac{\sum_i a_i^{-2}}{2(1+\eta^2)}}.
$$

This follows by dividing the charged-to-neutral block $c_*\lambda_j$ by the charged-to-charged block $c_*^2 L(0)$ and using $c_*^2 A(0)L(0)=1$ in the notation of the [neutral ladder](../source.md). The common factor cancels in $D$ after multiplying each $h_j$ by its own mass. The regular kernel lacks this factorization. Changing the source there does affect $D$.

| Charged fields in loops | Static margin at calibration | Mode mass | Critical multiplier | Critical $D$ by receiving field |
|---|---:|---:|---:|---|
| 0.20 | 0.741747 | 0.397885 | 3.872176 | −14.145433 |
| 0.20, 0.35 | 0.702557 | 0.397763 | 3.361991 | −15.008166, −35.294059 |
| 0.20, 0.35, 0.80 | 0.695631 | 0.397743 | 3.285483 | −15.150456, −35.598238, −171.488890 |

Adding a third field changes the denominator and requires a **new** critical tuning. The normalized strength spread increases from 61.30% to 88.70% between the last two rows. A 1% increase beyond each tuning gives a negative static eigenvalue of −0.01. The positive untuned margins and the monotonic subthreshold bubble exclude an untuned massless pole here. This local calculation establishes no global vacuum stability. The attractive scalar quartic has no lower bound for arbitrarily large field amplitude.

## The full relative-wave experiment

At a long-wavelength antinode let the density modulation about a subtracted background be $Xk^2$ for the critical pole and $X$ for the regular forward test. A signed modulation can describe an increase or decrease around a background. Neither sign stands for the mass of an isolated negative body. The species vector of squared-mass slopes is

$$
 \gamma=-W_*g_s\quad\text{or}\quad\gamma=-W(0)g_s .
$$

For the two-species critical example the vector in charged and then neutral order is $(-0.49590719,-0.49590719,-1.63156245,-1.59925428)$. This changes the input masses in **both** the kinetic and the normalization terms. The contact remains fixed. No phase term is added. Reversing the source composition changes the mean and beat slopes while preserving their critical ratio. For example, on the 0.20 receiver the two estimated mean slopes are −2.46091 and −1.80288. The corresponding sudden clock slopes are +36.94332 and +27.06491.

For box length $L$ and pitch $h$ use the [original symbol and filter](../../rule.py) in the even momentum basis. With one-particle energies $u,v$ and filter $f$ form

$$
 D=(u+v)^2,\quad w=f^2(1/u+1/v)/L,\qquad
 H_j=\sqrt{\mathrm{diag}(D)-\lambda_j\sqrt w\,\sqrt w^{\,t}} .
$$

Halve the endpoint weights. Solve once for the unperturbed contact at the original 0.98 pole on each regulator. Keep every even mode of both sectors. Prepare equal amplitudes of the two flat bound states at relative phases $0,\pi/2,\pi,3\pi/2$. Switch to the source Hamiltonian and wait either zero or $\pi/(2\Omega_0)$. A comparison uses bound states prepared under the drive. The latter requires a separate assumed preparation.

An initially blank degenerate bit interacts for one time unit through $(\pi/2)P_A\otimes\sigma_x$, where $P_A$ projects onto the original flavour. In energy bases its off-diagonal block is half the overlap matrix between the two bases. During the gate evolve the joint state, including the free clock. The two $\sigma_x$ eigenchannels give the receiver amplitudes by a sum and difference. Trace over the clock. Each setting supplies only the resulting stored probability. No observer reads the energy labels or phase of the wave function. The external analysis forms

$$
 z(t)=(p_0-p_\pi)+i(p_{\pi/2}-p_{3\pi/2}),\qquad
 \theta=\arg(z(t)/z(0)).
$$

This is a local quarter-turn comparison without a winding ambiguity. Normalize the signed central difference of $\theta$ by the unperturbed advance. Independently normalize the difference of stationary mass sums. Extrapolate each slope as $(4d_{\delta/2}-d_\delta)/3$ with $\delta=0.00002$, then divide. Each setting uses a fresh blank and fresh state. These are probabilities from state evolution. Finite shot statistics, support, pulse timing, source turn-on and a physical decoder have no independent cost model here.

On the first four grids the fringe exceeded 0.99995. The norm error was below $8\times10^{-15}$ and the switch-work imbalance below $1.2\times10^{-14}$. Identity and zero-area gates had no useful contrast. Peak infidelity approached one half. This read is invasive. The archive retains the initial quench work, readout work, leakage and each probability. The energy check concerns the receiver switch and the clock. There is no computed energy balance for field transport from the held source.

## Why the first scale control missed

The imposed positive control rescales both masses by $e^X$ and the contact by $e^{2X}$. All first-run estimates were within 1% of the prediction. The pitch changes from 1 to 0.5 nevertheless exceeded 0.5% for all three scaled compositions and all three readouts. For example the stationary 0.20 ratios were 0.991993 and 0.997987. This discrepancy exists before the gate.

For $d=D-S$ the discrete pole obeys $\sum w/d=1/\lambda_j$. At a fixed regulator differentiation under common scaling gives

$$
 S'=\frac{\sum (w/d)[D'/d-2-w'/w]}{\sum w/d^2}.
$$

With fixed physical momentum $u'=a^2/u$, $v'=b^2/v$. Scaling the whole apparatus inversely with the masses instead gives $D'=2D$, $w'=0$, hence $S'=2S$ at any pitch. The [follow-up](refined.json) keeps these two changes distinct. The independent fixed-grid derivative agrees with the stationary slope ratios to within $2.63\times10^{-6}$. At pitch 0.25 the largest last pitch change across the nine comparisons was below 0.159% and the last length change below 0.263%. The fixed-grid derivative reaches 0.999967–0.999969 at length 1024 and pitch 0.0625. This diagnoses the leading pitch error. The small sudden-versus-dressed difference can also depend on dephasing after the quench.

## The separated and moving controls

At finite separation use both signed level energies from the [Gaussian Fourier sum](../source.md#what-two-localized-centres-experience) with the same held source. Their negative spatial derivatives give the right forces. In a projected elastic calculation the free gap is shifted by the difference of these two energies times the source modulation. A four-state matrix exponential evolves the two levels and the bit with the fixed flat overlap. The modulations are $0,\pm0.01,\pm0.005$. There is no rate fit. The predicted and measured ratios differ by less than $6\times10^{-8}$ relative on the four grids. This tests the readout of projected energies. It omits off-shell excitations, changes of the overlap, recoil and retardation.

At fixed centre momentum $P=0,0.2,0.5$ solve the moving spatial pole with the same shifted constituent masses. For a static scalar shift the prediction is

$$
 E=\sqrt{P^2+M^2},\qquad \partial_X E=(M/E)\partial_X M,\qquad
 \partial_X\log E=(M/E)^2\partial_X\log M .
$$

At $P=0.5$ the lower 0.20 level has fractional slope +0.79333649 under the imposed scaling and −1.96374856 under the tuned source. A common rescaling of the entire moving energy at fixed momentum would give different answers. Changing the spatial ruler also changes what is held fixed. The 320- and 640-node slopes differed by at most $5.31\times10^{-11}$. This check constrains the response of moving matter. The [separate release](../clock.md) and [resolved stress](../../derivation.md) tests still do not derive an active moving gravitational source.
