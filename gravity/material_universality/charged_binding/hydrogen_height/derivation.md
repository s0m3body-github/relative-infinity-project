# Transporting a hydrogen binding energy

## From a measured optical phase to passive weight

Use time read by the distant reference clock in the static weak field and set the lapse to one at its reference potential. Let $u=\delta\Phi/c^2$, so $N=1+u+O(u^2)$. The local reference observer is at rest with the apparatus. Spectra use its proper time, with the published corrections for the beam velocity and transfer of the frequency reference. Let $I(u)>0$ be the reversible local work of taking a neutral hydrogen atom at rest to a proton and an electron at rest at mutual infinity. If those coordinate energies are $N E_{\rm sep}$ and $N E_{\rm bound}$, the weight difference in a conservative field is
$$
 m_{\rm pass,sep}-m_{\rm pass,bound}
 =\left.\frac{1}{c^2}\frac{d(N I)}{du}\right|_{0}
 =\frac{I(0)}{c^2}(1+\beta_I),\qquad \beta_I=\left.\frac{d\ln I}{du}\right|_0 .
$$
This inference assumes a slowly moved atom, no excitation or energy loss, a stationary external source and ordinary clock and ruler transport. For free fall the acceleration also uses the inertial mass. A state-independent change of the particle masses or an independent source coupling requires its own test. [Previous two-charge work and molecular inertia](../derivation.md)

On the minimally coupled constant-strength branch, the same lapse multiplies the kinetic, field and interaction energies. The local hydrogen Hamiltonian has fixed gaps and the local frequencies all have $\beta=0$. GR with local atomic physics gives the same prediction. For a clock ratio $j/{\rm Cs}$ the measured slope is $\beta_j-\beta_{\rm Cs}$. A finite laboratory protocol can use changes of the same two frequencies at two potentials. The slopes below describe its linear response, evaluated at the extremely small observed changes of $u$. [Observed frequencies](README.md)

## Two optical gaps and their missing continuum contribution

Use reduced Bohr radii for $r$ and reduced Hartrees for energy. Introduce a common fractional change $g u$ of the Coulomb gross spectrum and an additional central interaction $uW(r)$ per electron–proton pair, where $W$ tends to zero at separation. The unperturbed ground binding is $1/2$, the 1S–2S interval $3/8$, and the 2S–6P interval $1/9$. Their sum divided by $1/2$ is $35/36$. The unresolved 6P binding is $1/72$. The fractions measure energy coverage. The distribution of a new perturbation among the states must be derived.

Write $a,b,d$ for the radial expectations of $W$ in 1S, 2S and 6P. First-order perturbation theory gives the two optical responses $O,P$ and the threshold response $I'$ (the dimensionless $\beta_I$)
$$
 O=g+\tfrac83(b-a),\qquad P=g+9(d-b),\qquad I'=g-2a.
$$
Thus
$$
 I'=\tfrac34O+\tfrac14P+\tfrac14(b-9d).
$$
Subtracting the caesium coefficient from all three leaves exactly the same identity. For a single exponential with inverse range $q>0$, $W=\lambda e^{-qr}$, write $S_O,S_P,S_I$ for the three responses at $g=0,\lambda=1$. Eliminating the electric amplitude gives
$$
 I'=(1-w)O+wP,\qquad w(q)=\frac{S_I-S_O}{S_P-S_O}.
$$
At $q=4$, $a=1/27$, $b=0.00416$, $d=0.00001444044$, $S_O=-0.08767210$, $S_P=-0.03731004$, $S_I=-0.07407407$, and $w=0.27000532$. Allowing an arbitrary $g$ includes a common variation of reduced mass or gross electrical scale. The observed energy fraction using the measured fine-structure centroid and the 2024 ground-state binding, shifted from $F=0$ to the centroid, is 0.97222239. Replacing just the denominators by the measured intervals changes $w$ to 0.27000607. The two measured fine-structure components give 0.27000599–0.27000610. This check probes the energy denominators. The radial matrix elements use the nonrelativistic point-Coulomb wavefunctions. Independent anomalous hyperfine, relativistic, recoil or nuclear responses would add parameters. In particular the 6P measurements resolve individual hyperfine components and the published 1S–2S centroids use a hyperfine correction. [Finite radial integrals](response.py) · [Measured denominator check](data/results.json)

## An entire class with an exact response interval

For $q\ge2$ a finite certificate gives $0.26424450628\ldots=w(2)\le w(q)<8/29=0.27586206897\ldots$. Let $D=S_P-S_O,\ T=S_I-S_O$. Write the normalized radial function $R_{nl}=\sqrt{K}\,e^{-r/n}\sum_j p_j r^j$. Its expectation of $e^{-qr}$ is the finite sum $\sum_{ij}Kp_ip_j(i+j+2)!/(q+2/n)^{i+j+3}$. Multiply $D,\ T-w(2)D,\ (8/29)D-T$ by the positive denominator $(q+2)^3(q+1)^5(q+1/3)^{13}$. After substituting $q=2+x$, all coefficients of these polynomials are nonnegative rationals. Their respective nonzero coefficient counts are 19, 18 and 17. $D$ and the third difference are positive at $x=0$. The upper endpoint follows from the limiting 1S to 2S contact-density ratio of 8, with 6P vanishing at the origin. [Polynomial certificate](response.py)

For any sum $\sum_j\lambda_j e^{-q_jr}$ with all $\lambda_j$ of one sign, the resulting $w$ is the positive weighted average of $w(q_j)$ with weights $|\lambda_j|D(q_j)$. The same proof applies to a one-sign measure with convergent level expectations. It includes a screened $e^{-mr}/r=\int_m^\infty e^{-qr}\,dq$ for $m\ge2$. The hypothesis concerns the derivative of the interaction with potential. Positivity of the original field energy alone allows either sign of that derivative. The degenerate zero perturbation gives $I'=O=P$.

Using the disjoint optical campaigns and the errors in the measurement study, each fixed $w$ has statistical variance $(1-w)^2\sigma_O^2+w^2\sigma_P^2$. The upper 95% limit is convex in $w$ and the lower limit is concave. Taking the envelope at the two endpoints gives [−0.013862, +0.000578]. It covers each admissible fixed shape under the adopted uncertainties. Allowing a free common 2019 run-B offset gives $-0.00142\pm0.00559$ at $q=4$. Using only variation within the five settings gives $+0.0512\pm0.0385$ after scaling the error for scatter. [Full fits](data/results.json)

### A bound when the sign may change

Suppose an external physical argument gives $|W(r)|\le A e^{-qr}$, with $A$ in reduced Hartrees per unit $u$. For any transfer weight $w$ the omitted threshold slope has kernel $K_w(r)=\sum_i k_i R_i(r)^2$ integrated against $r^2 W(r)\,dr$, with
$$
 (k_1,k_2,k_6)=\left(\frac{2-8w}{3},\frac{35w-8}{3},-9w\right).
$$
Cauchy–Schwarz bounds the error by $A[2k^\mathsf{T}Gk/q^3]^{1/2}$, where $G_{ij}=\int r^2e^{-qr}R_i^2R_j^2\,dr$. Each entry is a finite rational sum for rational $q$. Minimizing the quadratic in $w$ and taking an outward rational square root gives the following coefficients. This minimizes the stated sufficient bound.

| $q$ | Weight on 2S–6P | Upper bound on the magnitude of the missing response |
| ---: | ---: | ---: |
| 2 | 0.269033 | $0.00181069 A$ |
| 4 | 0.272197 | $0.000239570 A$ |
| 8 | 0.274356 | $0.000019729 A$ |

For $q=4$ the optical estimate is $-0.00655\pm0.00363$, with an additional deterministic allowance of $0.000239570 A$. The optical data give no independent ceiling on $A$. The bound remains meaningful if a microscopic law or another experiment supplies one. [Exact rational endpoints](data/results.json)

## How a spin-independent perturbation changes the maser

At leading Fermi order the hydrogen hyperfine splitting is proportional to the magnetic contact coefficient times $|\psi_{1s}(0)|^2$. A scalar radial interaction redistributes orbital probability even though its direct expectation is the same in singlet and triplet. For $W=e^{-qr}$, let $m=q+2,\ a=8/m^3,\ \psi=e^{-r}(1+u f(r))/\sqrt{\pi}$. Regularity and normalization yield
$$
 f''+(2/r-2)f'=2(e^{-qr}-a),\qquad
 f'=\frac{4}{m^3 r^2}\left[B(2r)-e^{-qr}B(mr)\right],\quad B(s)=1+s+s^2/2 .
$$
Since $\int 4 r^2 e^{-2r}f(r)\,dr=0$, $f(0)=-\int_0^\infty e^{-2r}B(2r) f'(r)\,dr$. Integration by parts and $\int_0^\infty(e^{-ar}-e^{-br})dr/r=\ln(b/a)$ give
$$
 S_H(q)=2 f(0)=-\frac{8}{m^3}\left[\frac m2+2-\frac6m+2\ln(m/2)\right].
$$
At inverse ranges 2, 4 and 8 this gives −0.485787, −0.229527 and −0.076951. A separate finite-difference Schrödinger solve with zero boundary conditions at $r=0,24$, normalized eigenvectors, spacings 0.04, 0.02 and 0.01, and potential amplitudes ±0.001 checks the formula. At $q=4$ it gives −0.230297, −0.229720 and −0.229575. We extrapolate six samples of the radial wavefunction to the origin and use the symmetric logarithmic density difference. The logarithm in the analytic calculation uses the project’s rational enclosure. [Finite differences](radial_check.py) · [Analytic calculation](response.py)

For one more restrictive model, hold the masses and dimensionless spin moments fixed, multiply the electric strength by $1+\kappa u$, and give the magnetostatic spin interaction the same strength factor. The gross Coulomb frequencies scale as the square of this factor, while the Fermi frequency scales as its fourth power. Three powers come from the contact density and one from the magnetic interaction. Add $\lambda u e^{-4r}$. Then $O=2\kappa+S_O\lambda,\ H=4\kappa+S_H\lambda,\ I'=2\kappa+S_I\lambda$.

Let $o=O-\beta_{\rm Cs}$, $h=H$ from Galileo, and $s=H-\beta_{\rm Cs}$ from the terrestrial maser/fountain comparison in the solar field. Assume the same coefficients for both sources. The absolute optical response is $o+h-s$, and
$$
 \lambda=\frac{-h-2o+2s}{S_H-2S_O},\qquad
 I'=o+h-s+(S_I-S_O)\lambda,\qquad P-\beta_{\rm Cs}=o+(S_P-S_O)\lambda .
$$
Propagating the three disjoint experiment errors before recombining shared variables gives $\lambda=0.001020\pm0.000930,\ \kappa=(5.90\pm5.67)\times10^{-5}$, and $I'=(4.24\pm4.52)\times10^{-5}$. The withheld 2S–6P slope forecast is $(7.82\pm6.68)\times10^{-5}$ against $-0.02415\pm0.01335$. Releasing the magnetic response or allowing distinct source coefficients releases this tighter inference. [Clock inputs and systematics](README.md#the-hydrogen-maser-and-an-absolute-redshift)

## Why finitely many bound-state clocks leave a separation ambiguity

Consider an arbitrary finite collection of stationary bound-state transitions with measured frequency references. First-order perturbation of a level by a central pair potential is integration against its normalized radial probability measure. Relativistic or hyperfine wavefunctions can be used if the perturbation enters as the same additive spatial scalar times the identity in internal space. For multiple distinguishable charged pairs, sum their marginal measures with the physical coefficients. A spatially constant pair energy shifts every state with the same particle content equally. Each transition response, or linear combination forming a frequency ratio, is therefore a finite signed measure with zero integral. This also applies if the same pair interaction acts in the caesium reference. An appropriate diagonal perturbation within any degenerate level group is assumed.

Test these functionals on $W_q=e^{-qr}$. Their responses are Laplace transforms of finite signed measures, analytic for ${\rm Re}\,q>0$, and tend to zero as $q\downarrow0$. The hydrogen threshold functional is proportional to $-\langle1s|W_q|1s\rangle$ with the separated charges at infinity. Its limit as $q\downarrow0$ is nonzero. The physical order of limits matters. At each strictly positive $q$ the interaction vanishes at infinite separation. A caesium-relative threshold also retains the nonzero limit.

If the threshold were fixed by those measured transitions on the span of exponentials in **any open interval of positive inverse ranges**, its linear functional would factor through their finite vector of responses. A linear combination would then equal the threshold transform throughout that interval. Analytic continuation and the unequal limits at zero exclude that equality. Consequently a finite signed combination in the same interval vanishes in every measured clock while shifting the threshold. For $m$ independent transition responses, at most $m+1$ basis exponentials are needed by finite-dimensional linear algebra. This argument concerns first-order response to a short-range perturbation, and leaves room for independent material force, scattering or continuum measurements to constrain it.

An exact Coulomb/Fermi example uses $q_j=2(3/2)^j-2,\ j=2,\ldots,6$. The rational coefficient and the coefficient of $\ln(3/2)$ in $S_H(q_j)$ give two separate rows of the annihilation conditions, in addition to the optical ones. The signed minors of this four-row matrix, normalized to unit total absolute amplitude, give the following potential.

| $q_j$ | 2.5 | 4.75 | 8.125 | 13.1875 | 20.78125 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Weight | −0.0022665023 | +0.0343165016 | −0.1851659881 | +0.4256414126 | −0.3526095955 |

Both leading optical shifts and the leading Fermi response vanish exactly for the unrounded weights. The threshold slope is **$+7.4333663\times10^{-8}$** for this normalization. This number demonstrates identifiability failure, and its magnitude scales with the physical amplitude. The explicit weights cancel the hydrogen proper-frequency anomalies. To observe this particular cancellation in hydrogen-to-caesium ratios requires an independently controlled response for caesium. Comparing two hydrogen ratios taken against the same reference cancels its response. The finite calculation treats the optical readouts as spin-averaged gross transitions. The general functional argument above includes resolved bound hyperfine transitions. In a separate exact example the levels 1S, 2S, 6P, 3S and 8D all shift by the same nonzero amount with five exponentials of inverse range strictly between 2 and 4. [Exact signed fractions and unit tests](data/results.json)

For the displayed optical/maser example, a central perturbation in a fixed $n,\ |m|=1$ Stark manifold has an expectation between the smallest and largest radial expectations over $l=1,\ldots,n-1$. The fractional 2S-to-$n$ response is their difference from the 2S expectation divided by $1/8-1/(2n^2)$. For $n=20$ the ratio of that fractional response to the threshold response lies in [3.93312, 4.04041] and for $n=24$ in [3.96610, 4.02798], rounded outwards. A comparison with resolved experiments would propagate the applied fields, inter-manifold mixing, spin, continuum extrapolation and frequency reference. The forecast selects a measured physical channel to test the explicit example. [Rydberg measurements](https://doi.org/10.1103/PhysRevLett.132.113001) · [New measurement analysis](README.md)
