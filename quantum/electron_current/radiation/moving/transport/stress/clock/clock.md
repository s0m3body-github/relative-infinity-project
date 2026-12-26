# One contact matrix, two levels and a readout

[Study](README.md) · [Frozen tests](protocol.md) · [Equations in code](poles.py) · [Receiver](beat.py) · [Packets](packets.py)

## What is new in this experiment?

The [earlier signed interval](../challenge.md) compared two different binding preparations. Here the two interactions are the eigenvalues of one fixed matrix. The apparatus can create interference between its two bound levels. This adds an internal degree of freedom, coherent preparation and a measurement of one physical channel.

Use $c=\hbar=1$ in one space dimension, in the laboratory rest frame of the preparation. Let $a=0.2$, $b=0.8$, $M_0=0.98$ and let $\eta$ be the conversion amplitude relative to the diagonal interaction. The fields A and B have identical mass and charge. The normalized symmetric and antisymmetric channels have strengths $\lambda_\pm=\lambda_0(1\pm\eta)$. Label the more strongly bound level 1. In the continuum set

$$
d(z,S)=a^2z+b^2(1-z)-S z(1-z),\quad
\Pi(S)=\int_0^1\frac{dz}{4\pi d(z,S)},\quad
\lambda_0=\Pi(M_0^2)^{-1}.
$$

Solve $\Pi(S_i)=1/\lambda_\pm$ with $S_i=M_i^2$ below threshold. The integrand of $N_i=\Pi'(S_i)$ is positive in the interior, so the pole is simple. Its sensitivity is

$$
\frac{\partial M_i}{\partial\eta}=\frac{\mp\lambda_0}{2M_i\lambda_\pm^2 N_i}.
$$

At zero mixing these derivatives are $\mp 0.03580091325$. The [two integrations](records/beat.json) at 0.01 give masses 0.979640692682 and 0.980356707217. The period is 8775.220338 in model time. Spatial momentum integration and Feynman parameters agree to $3\times10^{-15}$ in these masses.

### What the clock can display

In the rest-frame reduced model the squared generator in each sector is $D^2-\lambda_\pm |f\rangle\langle f|$ in momentum space. Here $D=\omega_a+\omega_b$, $\omega_j^2=m_j^2+k^2$ and $f^2=(1/\omega_a+1/\omega_b)/2$ for measure $dk/(2\pi)$. Substituting these into the rank-one pole equation gives the same continuum loop. The ordinary normalized relative waves have shapes $f/(D^2-S_i)$. Align their signs at $k=0$. Their overlap is

$$
V=\frac{1}{\sqrt{N_1 N_2}}\int_0^1
\frac{z(1-z)\,dz}{4\pi d(z,S_1)d(z,S_2)} .
$$

This follows by taking the divided difference of the loop. It remains well conditioned near degeneracy in the integral form. Projecting the coherent sum on A and ignoring relative momentum gives

$$
P_A(t)=\tfrac12[1+V\cos(\Omega t-\varphi)],\qquad \Omega=M_2-M_1.
$$

At mixing 0.01, $V=0.999963139189$ and $P_{A,\min}=0.0000184304054$. The relative waves retain distinguishing information. A single level and an equal average of four phases both give $1/2$. A sign reversal interchanges the probabilities. At zero mixing the initially aligned sum stays in A with no clock cycle.

The [evolution](beat.py) uses the finite spatial symbol and filter of the transport study, on the full even momentum space with separate endpoint weights. Odd waves decouple at rest under the specified interventions. The pair hop vanishes here. Fix the base strength once per flat grid, then split it. Propagate both positive square roots. The reference period sets the sample times only. The cosine above enters the [score](beat_study.py) after propagation.

| Relative length | Pitch | Period | Largest probability error over two periods |
| ---: | ---: | ---: | ---: |
| 128 | 1/2 | 8785.9716 | 0.0076881 |
| 128 | 1/4 | 8783.5701 | 0.0059725 |
| 128 | 1/8 | 8782.9697 | 0.0055435 |
| 256 | 1/2 | 8778.4205 | 0.0022905 |
| 256 | 1/4 | 8776.0208 | 0.0005731 |
| 256 | 1/8 | 8775.4209 | 0.0001436 |

Reducing pitch in the short box leaves a substantial volume error. Only the finest large box had to satisfy the declared continuum accuracy. Its relative period discrepancy was $2.286\times10^{-5}$. The 33 sample times check a trace over a finite interval. A small frequency error can accumulate over many cycles.

### From channel probability to a physical record

For a prepared lower level the pulse $\pi(P_A-P_B)/(4t_p)$ acts during $t_p=4$ or 40. Its switch-off defines the reference phase. In the length 256, pitch 1/4 run, the two pulses leave respectively 0.00003656 and 0.00002762 of the norm outside the bound levels. The net work supplied is 0.00036008 and 0.00035905. Every mode remains in the subsequent evolution.

A degenerate receiver begins in state 0. During its exposure the Hamiltonian is $H\otimes 1+W\otimes\sigma_x$, where $W=gP_A$. For input $x$ and duration $d$, form $x_\pm=\exp[-i(H\pm W)d]x$. The two outgoing matter components are $u=(x_++x_-)/2$ and $v=(x_+-x_-)/2$. The receiver record is the population $\|v\|^2$. With the coupling off its marginal is stationary. Switch-on work vanishes in the blank. Switch-off work is $-2\mathrm{Re}\langle u|W|v\rangle$. Its difference from the matter energy change stayed below $6\times10^{-14}$ including the preparation checks.

The minimum full-area range over inputs and grids was 0.9997893. The largest absolute deviation from the short-contact benchmark across the receiver tests was 0.00045814. Replacing the projector by the identity leaves the same receiver response for every input phase. At zero area the record stays empty.

Measurement changes the object. Relative to the free state $y=e^{-iHd}x$, the matter infidelity after tracing out the receiver is $1-|\langle y|u\rangle|^2-|\langle y|v\rangle|^2$. It reached 0.49999995. At a quarter period on the length 256, pitch 1/4 grid with unit duration and full area the absolute bound coherence fell from 0.5 to 0.00015734. These probability curves describe ensembles of fresh trials. A single binary read cannot determine a continuous phase. Repeated interrogation, supplying blank receivers, external scheduling and a physical phase comparison remain costs or open problems.

## What forces common scaling?

Keep bare masses proportional to $e^X$. Changing the integration variables gives

$$
\Pi_X(S)=e^{-2X}\Pi_0(e^{-2X}S).
$$

Thus $\Lambda(X)=e^{2X}\Lambda(0)$ is sufficient to move both rest poles by $e^X$. Conversely, if both pole masses must scale this way then their individual pole equations fix both eigenvalues to scale by $e^{2X}$. For a fixed exchange basis their sum and difference fix both diagonal and conversion terms. This converse requires two identified levels, a constant basis, the same loop and no extra source vertices. A source-dependent change of eigenvectors, derivative couplings or curvature terms need further observables. The microscopic origin of a common scale remains open.

For the three source prescriptions use

$$
\Lambda_v(X)=\lambda_0(e^{2X}1+\eta e^{vX}\sigma_x).
$$

Write $m_i(\eta)$ for the flat solutions and $\Omega(\eta)=m_2-m_1$. Factoring the pole equation gives an exact uniform-field identity

$$
M_i(X)=e^X m_i(\eta e^{(v-2)X}),\qquad
R_v=1+(v-2)\eta\partial_\eta\ln\Omega .
$$

The released kinetic law uses ordinary flat dispersion. In the weak and slow limit a packet initially at rest has acceleration $-\alpha_i\nabla X$ with $\alpha_i=\partial_X\ln M_i$. Let bars denote arithmetic means and evaluate derivatives at zero source. The difference of the two mass derivatives gives

$$
R_v=\bar\alpha+\frac{\bar M}{\Omega}(\alpha_2-\alpha_1),\qquad
T|\alpha_2-\alpha_1|=\frac{2\pi}{\bar M}|R_v-\bar\alpha|.
$$

The pole is analytic near $\eta=0$ and exchange interchanges the levels when $\eta$ changes sign. The signed gap is odd with nonzero linear term. Hence $R_v\to v-1$, $\bar\alpha\to1$ and

$$
\lim_{\eta\downarrow0} T|\alpha_2-\alpha_1|
=\frac{2\pi|v-2|}{M_0}.
$$

For frozen conversion this is $4\pi/0.98$. For $v=1$ the first-order clock sensitivity tends to zero. At fixed interrogation time the absolute phase shift from a weak source vanishes with the gap. A full cycle is a declared observation cost. These equations do not impose a universal minimum time for every phase estimator.

### How the predictions were challenged

The [plateau calculation](packets.py) solves the two local pole equations afresh. Evolve each supported component to a common quarter of the flat period and obtain the phase from the two quadratures of its coherence. This ideal comparison assumes the same phase convention and no branch-dependent trap shift. The held runs use the unperturbed quadratures directly. They do not model the switched receiver, a support device or signal transfer across the ramp. Independent implicit differentiation evaluates the work identity

$$
\Omega(X_R)-\Omega(X_L)=-\int_{x_L}^{x_R}(F_2-F_1)\,dx,\qquad
F_i=-\partial_x M_i .
$$

For release, recompute the flat poles with total momentum $p$ by integrating over both signs of spectator momentum, using $\omega_a(p-k)$ and $\omega_b(k)$. Fit the curvature at $p=0,0.004,0.008$. Evolve a rest Gaussian separately on each branch with the positive root of

$$
H_i^2=E_{i,\rm flat}^2(-i\partial_x)-E_{i,\rm flat}^2(0)+M_i(X(x))^2.
$$

This leading local approximation omits derivative couplings and channel transitions. Use the even second difference of the centroid at times $\pm64$ and $\pm128$, remove the leading time-step bias, and divide the signed response to the two opposite ramps by twice the negative gradient. The zero-source run and reversed ramps check the sign independently.

| Mixing | Period | $R_0$ from held phases | $\alpha_2-\alpha_1$ from motion, frozen | $T\lvert\alpha_2-\alpha_1\rvert$ from pole derivatives |
| ---: | ---: | ---: | ---: | ---: |
| 0.01 | 8775.22 | −0.99997916 | −0.001461199 | 12.82274629 |
| 0.001 | 87751.75 | −0.99999979 | −0.000146122 | 12.82282635 |
| 0.0001 | 877517.46 | −1.000000005 | −0.0000146122 | 12.82282715 |

At mixing 0.01 the frozen pole slopes were 1.00073620 and 0.99927495. The width 128, 512-site packet coefficients were 1.00072028 and 0.99925908. The common law gave a clock slope within $5\times10^{-9}$ of one at every mixing. Its finite-width packet coefficients need not be exactly identical. At mixing 0.01 the split was $2.32\times10^{-8}$. The largest individual discrepancy from the pole slope on the specified scoring grid was $1.60\times10^{-5}$. The maximum frozen relative differential error was below 0.0032%. Doubling width from 64 to 128 reduced the deviation appreciably more than doubling the site count. The signed work comparison for $v=0,2$ agreed to better than $1.5\times10^{-9}$ relative. [All signed runs](records/fall.json)

These tests extend the [separate static metric directions](../metric-protocol.md). At momentum transfer 2.59951690178 compute parity splittings for both exchange sectors and difference their unnormalized slopes before dividing by their flat moving gap. With 128 periods, the strain readings at 12, 24 and 48 sites per period were −0.00031862, −0.00007995 and −0.00001999. The last lapse reading was +0.17353516. The sum agreed with the original conformal interval to within $2.1\times10^{-9}$ on matched grids. This is a finite-wavelength standing-wave perturbation. The uniform clock slope and this response answer different questions. [Signed spectra](records/interval.json)

The distinction between internal energy and differential acceleration has precedents in [Di Pumpo et al. on clock and interferometer tests](https://arxiv.org/abs/2104.14391) and [Zych and Brukner on internal energy operators](https://arxiv.org/abs/1502.00971). The powers of $e^X$, this two-channel reduction and its calibration specify the limits above. There is no priority claim.
