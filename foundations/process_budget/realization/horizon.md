# How many particles buy a longer observation?

[Finite experiment](README.md) · [Original paper, Sections 7–9](../../../repo/publication/drafts/hidden-phase/paper.md#7-from-the-tail-integral-to-a-common-start) · [Sine sources](resources.py) · [Conditions to challenge](#what-would-falsify-the-argument)

**Proposed result for review.** On suitable fixed phase intervals the required product-source size grows quadratically with the deadline. If the experiment fixes only the initial intensity and allows number correlations, linear growth suffices. A limit on lost one-particle coherence interpolates between the two laws. These are source costs for an unrestricted measurement. They do not count the cost of constructing that measurement.

## The contract

Use the paper's fixed lattice of centres $X=12k$ inside $0.04t\le X\le0.11t$, with $t+|X|+12\le T$. Units are those of the classical massive Thirring equation with characteristic speed one. The schedule can request any single sample time. At each requested time one position law gives all admitted windows. The outputs to be matched are the **means**, uniformly in input phase and query to fixed error $0<\eta\le0.01$. The target field has charge 2.4 and each reading is a fraction of that charge. A source may be prepared anew for another time. No demand for a common path distribution, repeated nondestructive measurements or the same apparatus for different $T$ enters this contract.

In the two-mode, fixed-$N$ boson sector the family is $\rho_\theta=e^{i\theta n_O}\rho_0 e^{-i\theta n_O}$. Only the source receives the unknown phase. Require $\langle n_O\rangle=N/3$. The central and symmetric outer orbitals have disjoint support, so this fixes the normalized initial spatial intensity. Ancillas are independent of preparation. Allow arbitrary quantum operations followed by randomization, with no discarded trials. A measurement can depend on the task and time. Processing and auxiliary resources are unrestricted. For the product preparation every particle occupies

$$
\psi_\theta=\sqrt{2/3}\,C+e^{i\theta}\sqrt{1/3}\,O .
$$

Write $\gamma_\theta$ for the one-particle density matrix of trace one. Limit the fraction outside that orbital by $1-\langle\psi_\theta,\gamma_\theta\psi_\theta\rangle\le\kappa$. This requirement measures fidelity to a specified orbital, including phase. At $\kappa=0$ the occupation of the orthogonal mode is a positive operator with zero expectation, so the state is supported on the unique all-in-one-orbital vector. Correlation then gives no freedom.

## A ceiling independent of the deadline

Every allowed mean is an input effect with $0\le E\le I$. Between two phases separated by $d$ its change is bounded by the trace distance. For a product input this equals

$$
D_N(d)=\sqrt{1-[1-(8/9)\sin^2(d/2)]^N}.
$$

With $e$ the tolerated error in predicting *quantum* means, partition $I=[13\pi/16,15\pi/16]$ into arcs no wider than

$$
d_e=2\arcsin\sqrt{(9/8)[1-(1-4e^2)^{1/N}]} .
$$

The coordinatewise midpoints of the ranges within each arc have error at most $e$. The predictor sees the phase and can send an arc label. For $e=0.01$ the [ball check](certificate.py) verifies the following **upper** bounds.

| Particles | 1 | 100 | 10,000 | 1,000,000 |
| --- | ---: | ---: | ---: | ---: |
| Labels at most | 10 | 93 | 926 | 9,256 |
| Fixed-length bits sufficient | 4 | 7 | 10 | 14 |

This need not be the minimum for a particular receiver. The predictor's midpoint vector need not itself be a realizable position law. The approach follows the use of state discrimination to restrict nonlinear approximations by [Childs and Young, Section 4](https://arxiv.org/pdf/1507.06334#page=12).

For a general source write $\sigma^2=\operatorname{Var}(n_O)$. Purify the state and apply the phase only to the source. After subtracting the mean in the generator the distance of the two vectors is at most $\sigma |d|$ by $|e^{ix}-1|\le |x|$. Taking a partial trace cannot improve distinguishability. Thus at most

$$
\max\{1,\lceil |I|\sigma/(2e)\rceil\}
$$

labels suffice for any collection of bounded means. A classical packing requiring $cT$ labels at 0.01 therefore forces $\sigma=\Omega(T)$ for $\eta<0.01$ by setting $e=0.01-\eta$. At $\eta=0.01$ we need a slightly stronger packing. The snapshot test in Section 8 gives pairwise differences above $0.2574-0.000013-2(0.005)>0.24$. Thus even $e=0.01$ works, since $2(e+\eta)=0.04$. We require this stronger separation at the endpoint in what follows. The product variance is $2N/9$. This proves **$N=\Omega(T^2)$ on the full phase interval** under the paper's packing hypotheses. It uses no global upper estimate on the scattering error.

## The cost of preserving the orbital

Here is a sharper statement. Suppose a fixed closed phase set $K$ has the same linear packing lower bound and has the following continuity property. For some $a>0$, any two phases of $K$ closer than $a/T$ give all allowed means within $\eta/2$ for all large $T$. Then the minimum particle count under the contract satisfies

$$
\boxed{N_{\min}(T,\kappa)=\Theta_\eta\!\left(\min\{T^2,T/\sqrt\kappa\}\right)}
$$

for $0\le\kappa\le1$, using infinity in the second term at zero. Constants can depend on $K$ and the task, uniformly in $\kappa$. The [phase sets below](#where-the-classical-premises-hold) supply examples. A statement about this entire curve is stronger than contrasting two special inputs.

**Necessity.** In the two-mode spin representation $J=N/2$, $n_O=N/2-J_z$, $J_z=(n_C-n_O)/2$, $J_x+iJ_y=a_C^\dagger a_O$. The component along the prescribed orbital's Bloch vector is at least $N(1/2-\kappa)$. For $\kappa\le1/2$, the spin Casimir gives

$$
\sigma^2\le\sum_i\operatorname{Var}(J_i)
=J(J+1)-\|\langle\mathbf J\rangle\|^2
\le N/2+N^2\kappa(1-\kappa).
$$

For all $\kappa$ use the weaker $N/2+N^2\kappa$, using $\sigma^2\le N^2/4$ at large loss. For each deadline at least one of these two terms exceeds a fixed positive multiple of $T^2$. For background on spin and metrology see [Pezzè et al.](https://arxiv.org/abs/1609.01609).

**Sufficiency with product inputs.** A fixed mode rotation and count measures the mean of $N$ independent signs with expectation $m(\theta)=2\sqrt2\sin\theta/3$. Throughout $I$ its derivative has magnitude at least $b=(2\sqrt2/3)\cos(3\pi/16)$. Clip to $m(I)$ and invert. The mean square phase error is at most $1/(Nb^2)$. Project to a nearest point of $K$ if necessary, at most doubling the error in angle. By Markov's inequality $N\ge8T^2/(b^2 a^2\eta)$ makes the probability of missing the phase tolerance at most $\eta/2$. Sample a position from the normalized classical density at the estimated phase. This single distribution works for every window at that time. The unconditional error is at most $\eta/2+\eta/2$. This expensive use of a classical solver is part of the allowed construction.

**Sufficiency with correlations.** Choose $N$ divisible by three, $L\ge1$, $N\ge6L$. Use a normalized number superposition with amplitudes zero outside $|n-N/3|\le L$ and inside

$$
w_n e^{in\theta},\qquad
w_n=\frac{\sin[\pi(n-N/3+L+1)/(2L+2)]}{\sqrt{L+1}}.
$$

Reflection fixes the mean occupation. The overlap of adjacent real weights is $\sum_n w_n w_{n+1}=\cos[\pi/(2L+2)]$ by the sine addition rule and the two zero boundary values. This uses the standard sine profile of [Berry and Wiseman](https://arxiv.org/abs/quant-ph/0009117), translated to meet the intensity constraint.

Use the $N+2$ Fourier effects with vectors $\sum_{n=0}^N e^{in\phi_j}|n\rangle/\sqrt{N+2}$, $\phi_j=2\pi j/(N+2)$. The extra point prevents aliasing of the first harmonic. Orthogonality gives a complete measurement and

$$
\mathbb E\,|e^{i\phi_j}-e^{i\theta}|^2=2-2\sum_n w_n w_{n+1}
\le\pi^2/(2L+2)^2.
$$

Project to the nearest point of $K$ in chord distance. The chord error at most doubles, and on $I$ angular distance is at most $\pi/2$ times chord distance. As before, $L=\lceil A_\eta T\rceil$ with a sufficiently large constant suffices for the error budget.

For the orbital loss, put $f(x)=\sqrt{x(1-x)}$. The phase-aligned coherence is

$$
u=\sum_n w_n w_{n+1}\sqrt{(n+1)(N-n)}/N
\ge \sum_n w_n w_{n+1} f((n+1/2)/N).
$$

The weights pair symmetrically about $1/3$ in the midpoint argument. The linear Taylor term cancels. On $[1/6,1/2]$, $|f''|=1/(4f^3)<5$. The fraction outside the desired orbital is therefore bounded by

$$
4/9-(2\sqrt2/3)u
\le \pi^2/[8(L+1)^2]+3(L/N)^2 .
$$

For $\kappa\ge\pi^2/[4(L+1)^2]$, take the next multiple of three above $\max(6L,\sqrt{6/\kappa}\,L)$. Otherwise take the product construction. Taking the cheaper available construction proves the upper bound. [Forty finite examples](measurements.json) check normalization through the occupation mean, spin variance, depletion and the actual Fourier probabilities. The inequalities establish the scaling.

The endpoint superposition $\sqrt{2/3}|0\rangle+\sqrt{1/3}e^{iN\theta}|N\rangle$ illustrates a danger. Its variance is $2N^2/9$, yet phases differing by $2\pi/N$ produce identical states. A large variance is necessary but by itself cannot ensure successful global estimation.

## Where the classical premises hold

The following argument is conditional on the [paper's single-phase aperture asymptotics](../../../repo/publication/drafts/hidden-phase/paper.md#6-from-two-poles-to-one-measured-pulse), its packing proof and the [simple spectral branch](../../../synthesis/consolidation/returns/pattern/compact/balls/README.md). In particular $b_\theta=\tanh h_\theta$ is Lipschitz on the compact arc by analytic dependence of a simple root. Its image has positive length inside the cone. The limiting translated profiles $W_\theta$ are continuous in sup norm and uniformly Lipschitz under translations. Fixed bounded times give uniform continuity by continuous dependence. These inputs matter for an *angular* precision guarantee. A count of labels alone allows disconnected classes.

1. Repeat the closed-set argument of Section 7 with error $d=\eta/32$. For integers $n$ and rational $p$ take the phases for which $|Y_\theta(t,X)-W_\theta(X-b_\theta t-p)|\le d$ for all $t\ge n$ and **all real centres** in the cone. These sets are closed by finite-time continuity and cover $I$ by individual asymptotics. No common onset is assumed.
2. On one such set, late differences are bounded by $2d$ plus the profile variation and a constant times $T|\theta-\phi|$. Baire gives a nondegenerate interval inside one set. Section 8 packs linearly many speeds there. Thus the theorem holds on suitable fixed subintervals for each fixed $\eta$.
3. More generally use a finite union $K$ of these sets. If two sets meet at $\zeta$, their two limiting profiles at $\zeta$, translated by their respective constants, differ in sup norm by at most $2d$. To see this take $X=b_\zeta t+z$ for each fixed real $z$ and let $t$ grow. For sufficiently close phases in the two sets the translated profiles then differ by at most $3d$, by compactness and continuity. Otherwise two violating sequences have a common limiting phase in the intersection. Disjoint compact sets have a positive gap. There are finitely many pairs. For late times this bounds the difference by $5d+C T|\theta-\phi|$. Treat earlier times by compactness. Choosing $a$ small proves the required continuity even across the different shifts.
4. The union can contain the interval from step 2 and omit arbitrarily little Lebesgue measure of $I$, by exhaustion. Choose this fixed set before varying $T$. No postselection of trials within $K$ is allowed. The constants can deteriorate as $K$ expands.
5. On the **whole** of $I$ the same conclusion would follow from the proposed [uniform aperture result](../../../repo/publication/drafts/hidden-phase-review/uniform.md) with its continuous shift. That step remains under review. Separate soliton-resolution treatments by [Saalmann](https://arxiv.org/abs/1807.00623) and [He, Liu and Qu](https://arxiv.org/abs/2307.15323) do not by citation alone establish the needed uniformity.

## What would falsify the argument?

* Find an unaccounted source of phase information, a dependency on the requested window when sampling the position, or a phase-dependent ancilla. Any such change alters the contract.
* Challenge the single-phase scattering reduction or the uniformity of the bounds on the selected set. One failing permitted query breaks a uniform approximation.
* Require local autonomous processing. Under product preparation any readout that accesses at most $k$ initial particles has the same ceiling with $k$ in place of $N$. This also holds for a phase-independent convex mixture of such effects. A single terminal wire in a depth-$D$ circuit with gates of fan-in at most $f>1$ and product inputs sees at most $f^D$ initial wires. The lower bound forces $D\ge2\log_f T-O(1)$ in this architecture. A distributed terminal measurement or a delocalized input encoding changes that inference. An arbitrary quantum measurement need not respect this circuit budget.
* Demand an actual preparation, clock, controller, conservation law, readout, uncertainty and reuse record. Neither the Fourier receiver nor the product benchmark supplies these dynamics. No cost in joules, laboratory time or computational capacity follows from the particle counts alone.
