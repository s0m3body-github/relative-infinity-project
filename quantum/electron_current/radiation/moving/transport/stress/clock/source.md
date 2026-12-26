# Can the contact carry a universal force?

[Study](README.md) · [Registered source test](source-protocol.md) · [Neutral kernel](neutral.py) · [Scan and packet sum](source_study.py) · [All ordered pairs](records/source.json)

The [source-driven experiment](response/README.md) restores both level masses in the potential and follows the resulting perturbations through a switched receiver. The [signed extension](response/derivation.md) keeps the nonnegative result below and allows a different pair of real density weights for each level across three compositions.

## Three different questions

The uniform-source test asks how the mass of one body **responds** to an externally supplied scale. The source test switches off that scale and all electromagnetic exchanges. It asks whether the same interaction can **transmit** a force between two massive bodies. A separate control asks whether a force made long range by hand has the correct composition dependence.

### The charged channel

With $S$ the invariant squared energy, the original one-channel inverse is $K(S)=\lambda_0^{-1}-\Pi(S)$. The [positive derivative of the loop](clock.md) makes $K$ strictly decreasing below threshold. The calibrated zero at $S=0.98^2$ excludes a simultaneous zero at 0. With $\Pi(0)=0.367726000254$ the inverse is 2.355991083642 at zero. A zero there needs strength 2.719416085096, a factor 7.406920049 above calibration. At 99% and 101% of that critical strength the pole has $S=+0.01453723$ and $-0.01458982$, respectively. The negative squared frequency at rest signals an instability.

The same argument applies separately to either diagonalized doublet channel. Charge conservation presents a second restriction. A diagonal transition between unchanged charged states cannot emit a single charged pair. A neutral sector requires its own calculation.

### A neutral approximation

The [quartic interaction](../derivation.md#fields-before-the-energy-integral) in the exchange basis contains $\lambda_j |\phi_i|^2|\chi_j|^2$. Here $\phi_i$ is charged, $\chi_j$ is a neutral complex field and $\lambda_j=\lambda_0(1\pm0.01)$. Keep only direct chains of neutral density bubbles. This is a new truncation. It omits self-energy feedback, crossed diagrams, exchange of constituents between external packets and other neutral channels. A complete four-body evolution could differ.

Use one charged species of mass 0.2, then include a second distinguishable species of mass 0.35 with the same couplings. Both share the two neutral modes of mass 0.8. For static momentum $k$ use a diagonal matrix of loops

$$
B_i(k)=\frac{1}{4\pi}\int_0^1\frac{dz}{m_i^2+k^2z(1-z)}
=\frac{\operatorname{asinh}(k/(2m_i))}{2\pi k\sqrt{m_i^2+k^2/4}} .
$$

At zero use $1/(4\pi m_i^2)$. The off-diagonal block of $C$ is $\mathbf 1\lambda^t$ and the remaining cross block is its transpose. Both same-type blocks vanish. Define $A=\sum_i B_{\phi_i}$ and $L=\sum_j\lambda_j^2 B_{\chi_j}$. A multiplier $c$ is one for the candidate. Summing $W=cC+cCBW$ gives

$$
W=\frac{1}{1-c^2AL}
\begin{pmatrix}
c^2L\mathbf 1\mathbf 1^t & c\mathbf 1\lambda^t\\
c\lambda\mathbf 1^t & c^2 A\lambda\lambda^t
\end{pmatrix}.
$$

The smallest eigenvalue of $1-c\sqrt{B}C\sqrt{B}$ is $1-c\sqrt{AL}$. Both sums decrease with $k^2$, so a positive static margin at zero holds throughout the spacelike axis. Continuing $k^2$ to $-r^2$ below the lowest threshold makes both loops strictly increasing in $r>0$. The lightest loop diverges as $r$ approaches 0.4. The positive margin therefore crosses zero exactly once before that threshold. This identifies a massive collective response within the truncated kernel. It says nothing about stability of the full interacting vacuum. In particular the attractive quartic alone gives no global lower bound at arbitrarily large field amplitude.

For an exterior body of mass $M$ use the two [scalar insertions](../derivation.md#a-closed-expression) of its own legs, $g_f(k)=I_f(k)/(2\sqrt{M^2+k^2/4})$, and zeros for all other flavours. The direct static Born interaction is $V_{ij}=-g_i^t Wg_j$. The two legs are interchangeable as source and receiver. In the extended model, the finite-difference mass derivative and zero-transfer triangle agreed within $1.5\times10^{-10}$ relative. At sampled momenta the boundary formula and the independent parameter integral agreed within $5\times10^{-14}$. The normalized triangle at zero transfer is positive by its integral representation. The candidate has a nonzero negative forward value and is regular near zero. It follows that

$$
\lim_{k\to0}\frac{V_{ij}(k/2)}{V_{ij}(k)}=1,\qquad
\lim_{k\to0}\frac{-k^2V_{ij}(k)}{M_iM_j}=0.
$$

These limits use the positive margin and finite triangles. The scans challenge their numerical implementation.

| Charged masses | Static margin | Neutral pole mass | Last ratio over all pairs | Critical multiplier | Relative spread of critical residue |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.20 | 0.7417473 | 0.3978853 | 1.000000056–1.000000059 | 3.8721764 | 2.19% |
| 0.20 and 0.35 | 0.7025572 | 0.3977627 | 1.000000048–1.000000058 | 3.3619906 | 61.30% |

The grid starts at 0.2 and halves thirteen times. As a control, the free density of a scalar of mass 0.98 gave 1.005188176, 1.001300413 and 1.000325315 at 0.2, 0.1 and 0.05. A unit-residue mediator of mass 0.0001 gave 3.999997 at the first ratio but 1.16876 at the last. A finite range can imitate a massless interaction.

### What two localized centres experience

Convolve $V$ with two normalized Gaussian centre densities of standard deviation 4. In a periodic box of length $L_x$ their energy at separation $r=x_R-x_L$ is

$$
U(r)=L_x^{-1}\sum_k V(k)e^{-16k^2}\cos(kr).
$$

Use the full Fourier grid, counting the zero and Nyquist modes once. The force on the right centre is $-\partial_r U$ and on the left it is $+\partial_r U$. The calculation reverses the two exterior legs for the second force. Reciprocity follows here from a symmetric static potential. This checks both roles within the same approximation. Retarded energy and momentum transport have yet to be calculated.

| Separation | Energy range across 16 ordered pairs | Right force range |
| ---: | ---: | ---: |
| 16 | −0.01611 to −0.00823 | −0.002803 to −0.001515 |
| 32 | −0.000924 to −0.000327 | −0.000166 to −0.0000667 |
| 64 | −2.79e−6 to −4.89e−7 | −5.10e−7 to −9.96e−8 |
| 96 | −7.83e−9 to −7.14e−10 | −1.45e−9 to −1.46e−10 |

The table uses the extended catalogue at length 2560 and pitch 0.5. Varying the two finest pitches and lengths independently changed the interaction by less than $7\times10^{-17}$ absolute. This small difference describes the Gaussian Fourier sum. It places no bound on omitted field diagrams. The large-distance tail of a folded packet also depends on the external form factors. It need not measure the neutral pole mass directly.

## Why tuning the range fails

At $c_*=[A(0)L(0)]^{-1/2}$ the neutral static denominator vanishes. Since $B_i'(0)=-B_i(0)/(6m_i^2)$ with respect to $k^2$, the derivative $D'=-c_*^2(A'L+AL')$ is positive. Divide the numerator of $W(0)$ by this derivative to obtain the coefficient of $1/k^2$. Its matrix has rank one. The final ratios were within $6\times10^{-7}$ of four. One percent more coupling takes the smallest static eigenvalue to −0.01. This critical adjustment is independent of the original calibration.

A universal attractive pole would require the same positive coefficient in $-k^2V_{ij}/(M_iM_j)$ for every pair. In the extended example the limiting coefficients range from 0.977812 to 2.526746. Even the original two levels fail the registered 1% criterion. The separate tests of range, strength and stability are essential.

### A stronger bound on positive density couplings

This is a **post-study extension**. Keep the two pole preparations fixed, keep a given neutral label and allow any nonnegative common weights $u,v$ on the two constituent densities, at least one positive. The charged weight must be the same for the two charged species. The neutral weight may differ between the two exchange labels. Let $S=M^2$ and use

$$
x=\frac{I_a(0)}{2S}=\frac{\partial\ln M}{\partial a^2},\qquad
y=\frac{I_b(0)}{2S}=\frac{\partial\ln M}{\partial b^2}.
$$

The normalized source at either vertex is $h=ux+vy$. The ratio of heavy to light compositions is a weighted mean of $x_H/x_L$ and $y_H/y_L$, with weights $ux_L,vy_L$. Both are nonnegative. It follows that

$$
\frac{h_H}{h_L}\le \max(x_H/x_L,y_H/y_L).
$$

| Level | $a$ | $x$ | $y$ | Upper bound on $h_H/h_L$ |
| --- | ---: | ---: | ---: | ---: |
| Lower | 0.20 | 2.807236 | 0.663888 | |
| Lower | 0.35 | 1.300843 | 0.560738 | 0.844628 |
| Upper | 0.20 | 2.796842 | 0.662525 | |
| Upper | 0.35 | 1.298768 | 0.560118 | 0.845429 |

A single pole with any such weights fails universality even with one endpoint held fixed. This bound does not cover sign-changing projections, independently assigned flavour weights, a vertex on the binding term or other channels.

**How to verify the strict separation.** In [the portable certificate](../../../../../../../simulator/lab/bound.py), write $t=S-a^2-b^2>0$, $D=4a^2b^2-t^2$ and $\ell=4\pi\Pi=2(\pi-\arctan(\sqrt D/t))/\sqrt D$. Bracket each mass by the archived decimal estimate plus or minus $10^{-10}$. Certify opposite signs of $(1\pm0.01)\ell(S)-\ell_{0}$ at the endpoints using integer square root bounds, Machin's formula for $\pi$ and consecutive alternating sums of the arctangent series with 32 and 33 terms. Monotonicity then locates the true root irrespective of the accuracy of the initial estimate. In this domain the numerator and denominator of

$$
x=\frac{(S+b^2-a^2)\ell+(S+a^2-b^2)/a^2}
{2S[2+t\ell]}
$$

increase separately. Use opposite endpoints to enclose the quotient and interchange the masses for $y$. Round the final upper ratios outward to millionths. The code also rounds intermediate bounds for $\ell$ outward on a $10^{-20}$ grid. All bracket and comparison operations use rational arithmetic. The bound assumes the continuum pole and density formulas. The finite packet and trajectory checks remain floating-point calculations.

### Which source could weigh the whole object?

Differentiating the homogeneous pole equation gives an exact constraint for each level with eigenvalue $\lambda_j$,

$$
2a^2 x+2b^2 y+
2\lambda_j\partial_{\lambda_j}\ln M
=2a^2 x+2b^2 y-\frac{1}{S\lambda_j\Pi'(S)}=1 .
$$

The last term is negative. The scale response therefore includes the change of interaction strength as well as both matter terms. This supplies a target for a microscopic vertex. Inserting that vertex by hand would assume the desired response. The present contact calculation has produced neither a gapless pole nor a dynamical reason to select this particular combination.

## Where a higher-dimensional test would start

The $1/k^2$ diagnostic has its Newtonian $1/r$ interpretation in three spatial dimensions, as in [Bjerrum-Bohr, Donoghue and Holstein](https://arxiv.org/abs/hep-th/0211072). One space dimension permits a momentum-scaling test and a stress cancellation. In two spacetime dimensions $R_{\mu\nu}=Rg_{\mu\nu}/2$, so the Einstein tensor vanishes identically. [Cangemi and Jackiw](https://arxiv.org/abs/hep-th/9203056) discuss alternatives for lineal gravity.

With a second spatial direction, take transfer along axis 1. Conservation still fixes the longitudinal column of the elastic stress, while $T^{22}$ becomes an independent observable. Ordinary 2+1 dimensional vacuum Einstein gravity has no local propagating degrees of freedom, as reviewed by [Carlip](https://arxiv.org/abs/gr-qc/0409039). A three-dimensional spherically symmetric calculation can address static sourcing. A radiative test needs a nonspherical source, causal response, polarization and energy carried away.

[Weinberg and Witten](https://www.sciencedirect.com/science/article/abs/pii/0370269380902129) constrain a proposed massless spin-two carrier. In a Lorentz-invariant theory with a Lorentz-covariant conserved energy-momentum tensor that generates translations and has the required physical one-particle matrix elements, massless particles of helicity greater than one cannot carry that four-momentum. Before a spin-two interpretation, specify the conserved tensor, its covariance on physical states, the forward limit and the representation of translations. A static one-dimensional scalar response has none of the required spin-two evidence. No evasion of the theorem has been demonstrated.
