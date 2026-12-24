# Finite force amplitudes from a turning source

## Which detail survives a turn?

Fix axes to the apparatus, with the measured arm along $x$, the rotor in the $xy$ plane and its axis along $z$. The centre-to-centre vector is $D=(\rho\cos\Phi,\rho\sin\Phi,z)$, with $R=|D|$. The angular phase $\theta$ is relative to an arbitrary starting mark on each ideal ring. Ross et al. surveyed $\rho=1.1802$ m, $\Phi=52.24^\circ$ and $z=0.0100$ m. The inputs describe two or three identical, uniformly dense tungsten cylinders of mass $m=1.0558$ kg with their axes along $z$. Their centre radii are 0.06033 and 0.10478 m. The X-arm mirror of mass $M=39.680$ kg is a uniform cylinder along $x$ with its two vertical flats. The model distributes the weighed mass over this shape. Separately attached ears and dampers, density inhomogeneities, unequal weights and rotor wobble have no independent bounds from the certificate below. [Metrology with units and uncertainty types](data/survey.csv) · [Ross et al., Secs. II–IV](https://arxiv.org/pdf/2107.00141#page=3)

For the weak, quasistatic, universal mass coupling use $K_x(X)=X_x/|X|^3$. For one weight at radius $r$, put $u=r(\cos\theta,\sin\theta,0)+w$, where $w$ is a point in the slug minus a point in the mirror, distributed with the two normalized mass measures. The peak amplitude at the positive harmonic $h$ is twice the magnitude of the Fourier coefficient of $GMm\langle K_x(D+u)\rangle$. This is the Newtonian limit used on the project’s weak branch. The speed and acceleration of the wheel are maintained by a motor. The record is a driven force amplitude inferred from motion of a suspended body. [Weak material response](../mutual_fall/README.md) · [Force reduction](https://arxiv.org/pdf/2107.00141#page=10)

For $N$ equal weights at equal spacings the Fourier multiplier is $\sum_{j=0}^{N-1}\exp(2\pi i h j/N)$. It equals $N$ if $N$ divides $h$, and zero otherwise. The circular aluminum disk contributes a constant. Its fourfold and sixfold families of holes vanish at both measured harmonics. The inner pair alone supplies $2f$, the outer triple alone supplies $3f$. Rotating either family by $\theta_0$ multiplies its coefficient by $\exp(ih\theta_0)$ and preserves its magnitude. Replacing the triple by six half-masses at the same radius preserves both sums of first and second Cartesian moments, including the internal moments of each unchanged slug, but gives exactly zero at $3f$. The ordinary quadrupole therefore cannot determine this measurement for the design family. [Exact selection and moments](moments.py) · [Counterexample tests](../../simulator/test_rotating_source.py)

## The two numbers

In the first nonzero degree $h$, the entire source factor is $S_h=h m r_h^h$. Let $D_-=\partial_x-i\partial_y$. The complex peak coefficient at this order is
$$
 A_h^{(h)}=\frac{2GM S_h}{2^h h!}D_-^h K_x(D).
$$
This follows by expanding the translation exponential for $r(\cos\theta,\sin\theta,0)$ and retaining harmonic $h$. Centered body offsets contribute only at higher degree. The identity
$$
 D_-^h R^{-1}=(-1)^h(2h-1)!!\, (D_x-iD_y)^h R^{-2h-1}
$$
and $K_x=-\partial_x R^{-1}$ give this decoder for the magnitude. Write $v=\rho^2/R^2$.
$$
 |A_h^{(h)}|=2GM\frac{\binom{2h}{h}}{4^h} S_h
 \frac{\rho^{h-1}}{R^{2h+1}}
 \sqrt{h^2+(2h+1)v\big[(2h+1)v-2h\big]\cos^2\Phi}.
$$
The angular term inside the root comes from projecting the force onto the arm. Knowing only the scalar distance is insufficient. Neither the diameters nor the lengths of the tungsten slugs or mirror enter this decoder. The actual encoding is derived from their survey and the shared assumption about pattern symmetry. [Decoder](packet.py)

| Harmonic | Survey moment | Coding range | Byte | Decoded bin midpoint |
| --- | ---: | ---: | ---: | ---: |
| 2 | 0.00768560931324 kg m² | [0, 0.010) kg m² | 196 | 0.00767578125 kg m² |
| 3 | 0.0036436620953539246 kg m³ | [0, 0.005) kg m³ | 186 | 0.003642578125 kg m³ |

The encoding divides each range into 256 equal intervals. Its bin index is the floor of $256 S_h/\mathrm{span}_h$. Decoding replaces the input by the bin midpoint. Since the root factor is at most $h+1$, replacing $S_h$ by its midpoint costs at most the maximum gain times $\mathrm{span}_h/512$. Over the survey box the root is at least $h$. Its sensitivity to the squared direction cosine is at most $(2h+1)/(2h)$. Propagating the decoder’s rational angle and square-root enclosures contributes under 0.00000001 pN. Adding the bin, arithmetic and joint geometric bounds gives errors below 0.166112 and 0.136705 pN. The bounds apply to encoding each possible surveyed apparatus and predicting its two forces at its actual baseline and mass. Monotonicity in $m$ and $r_h$ also puts both corners of this particular survey in the same pair of bins. The prescribed code is an upper bound on the description length for this protocol. [Bounds](results/bounds.csv)

The next term applies the following operator to $A_h^{(h)}$, with central moments of $w$ evaluated at fixed apparatus shape,
$$
 1+\frac{r_h^2}{4(h+1)}(\partial_x^2+\partial_y^2)
      +\frac12\sum_{j=x,y,z}\langle w_j^2\rangle\,\partial_j^2 .
$$
The coefficient of the first correction comes from taking $h+1$ positive and one negative angular factors in the translation exponential. Reflection symmetry removes odd internal moments and mixed second moments. Since $\nabla^2 K_x=0$ outside the bodies, adding a common isotropic variance has zero effect at this order. The tighter prediction needs only the indicated differences of second moments and the ring radius. Evaluating through degrees four and five gives 19.148853 and 9.054194 pN. [Finite polynomial calculation](model.py)

## A bound on every discarded term

Set $H_0=1$, $H_{-1}=0$. The degree-$n$ part of $|D+u|^{-3}$, apart from $R^{-3}$, follows from the generating polynomial $[1+2t(D\cdot u)/R^2+t^2|u|^2/R^2]^{-3/2}$. Its coefficients satisfy
$$
 nH_n=-\big[(2n+1)(D\cdot u)H_{n-1}+(n+1)|u|^2 H_{n-2}\big]/R^2,\qquad
 K_{x,n}=(D_x H_n+u_x H_{n-1})/R^3 .
$$
Project each monomial exactly on $\exp(ih\theta)$ by expanding $\cos\theta$ and $\sin\theta$ in the two unit phases. Disk moments use factorials and uniform line moments use integer divisions. For the mirror face, substituting $y=R_m\sin t$ leaves integrals of integer powers of $\sin t$ and $\cos t$ with $|y|\le w_\mathrm{flat}/2$. Their finite recurrence uses outward bounds on $\arctan$, $\pi$ and square roots. The nominal centre is rounded to a rational vector with an explicit position allowance $\delta$. The spectral norm of the inverse-square kernel derivative is at most $2/|X|^3$ and supplies the corresponding force allowance. All displayed enclosures are rounded outward. [Moment evaluation](moments.py) · [Recurrence, rational enclosures and termination](model.py)

Let $a=r_h+\sqrt{r_c^2+(\ell_c/2)^2}+\sqrt{r_m^2+(\ell_m/2)^2}$ and $q=a/R<1$. A homogeneous regular solid harmonic of degree $k$ oriented along $\hat D$ is the azimuthal mean of $[(\hat D+i e_\phi)\cdot u]^k$, where $e_\phi$ ranges over the perpendicular unit circle. Expanding this mean gives the coefficients of the usual Legendre generating function for $|D+u|^{-1}$, up to alternating sign and powers of $R$. Both $|(\hat D+i e_\phi)\cdot u|\le |u|$ and $|\hat D_x+i e_{\phi,x}|\le1$. Differentiating the polynomial thus bounds its $x$ derivative by $k|u|^{k-1}$. After using $K_x=-\partial_{u_x}|D+u|^{-1}$, summing degrees above $L$, and bounding twice a Fourier coefficient by twice the supremum, the peak error is at most
$$
 \frac{2hGMm}{R^2} q^{L+1}
 \left(\frac{L+2}{1-q}+\frac{q}{(1-q)^2}\right).
$$
The sum tends to zero for the stated disjoint regions. We stop at fixed finite degrees and certify the shorter descriptions against the resulting intervals. Nominal degree 14 gives [19.152445272, 19.152691659] and [9.056543379, 9.059865266] pN with outward rounding. Independent direct quadrature over both volumes gives 19.152568349 and 9.058204153 pN and checks both signed Fourier components. The paper’s independent finite-element calculation gives 19.18 ± 0.14 and 9.07 ± 0.09 pN. Its published point approximation already gives 19.04 ± 0.15 and 8.97 ± 0.09 pN. The contribution here is a uniform stopping bound and a specified input encoding. [Direct integration](volume_check.py) · [Ross et al., Table II](https://arxiv.org/pdf/2107.00141#page=6)

In the survey check all twelve dimensions and masses range together over their listed spreads. $G=6.67430\times10^{-11}$ in SI is held fixed. The quoted spreads are a mixture of half-widths, one Gaussian standard deviation and numerical 68% credible intervals. Their Cartesian product defines a mathematical domain. Its probability content is unspecified. Positions are normalized by $\rho$, the azimuth interval is divided into four pieces, and even unnormalized face moments are bounded by adding strips at either end of the allowable flat width. For complex peak vectors $A$ (kept) and $B$ (discarded through degree 14) compute
$$
 \big||A+B|-|A|\big| =
 \frac{|2\,\mathrm{Re}(\overline A B)+|B|^2|}{|A+B|+|A|}.
$$
This keeps correlations that are lost by independently subtracting interval bounds on two large amplitudes. Both this and $|B|$ bound the finite difference. Add the uniform analytic tail. [Survey enclosure](survey.py)

| Truncation | Nominal amplitude error, $2f$ / $3f$ | Uniform amplitude error, $2f$ / $3f$ |
| --- | --- | --- |
| First nonzero term, full-precision moments | < 0.085499 / 0.081984 pN | < 0.105618 / 0.108171 pN |
| First correction retained | < 0.003839 / 0.005672 pN | < 0.006531 / 0.011162 pN |

The leading complex vector itself loses between 0.355592 and 0.355839 pN at $2f$ and between 0.280791 and 0.284114 pN at $3f$, at nominal geometry with a specified rotor mark. Thus the amplitude stopping rule does not certify the full waveform to 0.20 pN. Even exact magnitudes leave the two starting phases unspecified when the rings can be mounted at different angles. [Nominal vector bounds](results/bounds.csv)

## Testing the distance law

Replace the central acceleration magnitude by $C/d^p$ for $p=1,2,3$, using a 1 m normalization for dimensional comparisons. Allow $C$ to differ among laws. The ratio $k_p=|F_{3f}|/|F_{2f}|$ cancels $C$, both mass scales and any common measured gain. For the new kernel $X_x/|X|^{p+1}$, the recurrence above replaces the two positive numerator coefficients by $2n+p-1$ and $n+p-1$. A separate finite bound follows from factoring $1-2xt+t^2$ into two unit-root factors for $|x|\le1$. The absolute inverse-power coefficient is bounded by the coefficient at $x=1$, namely $\binom{n+p}{p}$. The linear numerator gives at most twice this bound in units $R^{-p}$ for degree $n$. The residual series from $n=L+1$ has successive ratio at most $q[1+p/(L+2)]<1$ for the orders used. Degree 18 encloses the nominal ratios. Degree 16 on the survey box bounds the full ratio after cancelling the same baseline factor in numerator and denominator. Direct volume integration independently checks all three laws. [Ratio implementation](transfer.py) · [Independent check](volume_check.py)

Use the three interior rotor speeds with an available $2f$ reading as controls. With weights $w_i\propto1/\sigma_i^2$ summing to one, their mean is $c=19.1971834$ pN. For any correlations $\sigma_c\le\sum_i w_i\sigma_i=0.372272$ pN. For a held-out reading $y\pm s$ and a fixed ratio $k$, the standard deviation of $kc-y$ is at most $s+k\sigma_c$. For a domain of possible ratios $[a,b]$, a lower bound on the absolute discrepancy in these error units is the distance from $y$ to $[ac,bc]$, divided by $s+b\sigma_c$. The geometry uncertainty enters through the interval. This test assumes the same amplitude scale across the three controls and the target. Frequency-dependent calibration and the gravity-dependent torque reduction remain apparatus assumptions. The two targets share their controls. [All predictions, signed residuals and covariance bounds](results/force_transfer.csv)

| Pair force exponent | Nominal ratio | Outer bound over all survey inputs | Minimum error units at 4.16 / 9.56 turns/s |
| --- | ---: | --- | --- |
| 1 | 0.400633 | [0.39290, 0.40848] | 2.00 / 3.33 |
| 2 | 0.472950 | [0.46364, 0.48244] | 0.22 / 0 |
| 3 | 0.540113 | [0.52870, 0.55176] | 2.58 / 2.24 |

The last column rounds lower bounds down. A zero lower bound permits agreement somewhere in an outer enclosure. The nominal inverse-square forecast and the independently published multipole ratio differ by 0.00173 pN or less using the same controls. The Table IV measurements already incorporate the authors’ Newtonian model of the torque. A stronger distance-law test would predict the uncorrected readout from a torque and suspension calculation for each law.

## The force law the wheel cannot see

An exact finite version of spherical redistribution distinguishes two physical assumptions. Earlier work required that putting a point source onto a spherical shell leave its exterior **potential** unchanged. Suppose only the exterior **forces** must agree. On a connected finite radial grid, potential differences on adjacent nodes then agree. The shell-averaged potential may differ by one constant $c$ over the grid interior. This permits exactly one additional term under the following interpolation rule. [Earlier potential and force comparison](../../foundations/finite_math/two_body_echo/derivation.md#which-physical-rule-selects-the-exterior-law)

Let $r_i=r_0+i h>0$ and $p_i=r_iK_i$, with $p$ piecewise affine between nodes. Assume additive, isotropic pair potentials and ordinary Euclidean spherical area weights in the weak field. The average over a one-cell shell is $(p_{i-1}+2p_i+p_{i+1})/(4r_i)$. Equating its difference from $K_i$ to the same $c$ at each interior node gives
$$
 p_{i-1}-2p_i+p_{i+1}=4c\,r_i .
$$
The second difference of $r_i^3$ is $6h^2 r_i$. Subtract that particular solution and the remaining sequence is affine. Every nodal potential therefore has the form
$$
 K_i=A+B/r_i+D r_i^2,\qquad D=2c/(3h^2).
$$
Two boundary values and the common shift determine the entire finite table. For a shell of $k$ cells, the same finite trapezoidal sum shifts the potential by $D h^2(k^2+1/2)$ at every available interior radius. This follows by summing the cubic at equally spaced nodes. The offset cancels in every exterior finite difference. For the smooth radial representative $A+B/r+D r^2$ the exact angular average shifts it by $D(kh)^2$. The numerical offsets differ by a spatial constant. Requiring equality of the potentials themselves sets $D=0$. No condition at infinite radius enters either calculation. [Exact reconstruction and two-release calculation](shell.py) · [Shared finite shell average](../../foundations/finite_math/two_body_echo/kernel.py)

In the smooth representative, the quadratic term adds a central pair force proportional to separation. For any masses $m_j$ on the rotor and any fixed mirror point $x$, its acceleration contribution is proportional to $\sum_j m_j(s_j-x)=M_\mathrm{rotor}(s_\mathrm{CM}-x)$. With a fixed centre of mass it is independent of rotor angle. This equality holds before the average over the mirror and for every mounting distance. Every alternating harmonic is blind to this term. The finite-table classification is conditional on the adopted shell interchange and interpolation. The rotor null follows directly from pair superposition and the fixed centre.

Two isolated free releases at different distances *would* see this freedom. With positive inward relative acceleration $a(d)=M_\mathrm{total}(b/d^2+\kappa d)$, the directly formed difference
$$
 \frac{d_2^2a(d_2)-d_1^2a(d_1)}{M_\mathrm{total}(d_2^3-d_1^3)}=\kappa
$$
removes the inverse-square strength. This is a mathematical control. A measured counterpart is the difference between the orbital radial and angular motions. A Mars-calibrated extra gradient predicts −0.314 mas/century at Saturn, while a zero gradient also lies in both published ranges. The comparison retains the standard ephemeris and its other forces. [Orbit derivation and data](../orbits/linear_tide/README.md)

## Two mirrors and one readout

In September 2020 the NCal rotor drove the X end mirror, and the PCal laser drove the Y end mirror. In the free-mass band the longitudinal displacement magnitude is $|F|/[M(2\pi f)^2]$. Gravity uses the X-mirror mass and $L_x=3999.49$ m. On Y, reflected light supplies force $2P\cos\alpha/c$ for power $P$ and incidence angle $\alpha$, with its own mirror mass, incidence geometry, rotation and optical calibration. The publication uses the calibrated displacement channel H1:CAL-PCALY_RX_PD_OUT_DQ, applies its correction factor and divides by $L_y=3999.46$ m. Both drives share the differential strain readout. The nominal mirror mass is 39.68 kg. The X torque corrections are 0.339 ± 0.026 and 0.199 ± 0.015 pN, with model phases 0.469 and −0.553 rad. Suspension, magnetic and vibrational coupling and optical scale contribute to the quoted budget. We use the authors’ force and optical reductions. [Jones et al., Secs. III–V and Appendix A](https://arxiv.org/html/2609.01917v2)

The scored datum is the authors’ $\Delta=\bar R_P-\bar R_N$, where $R$ denotes measured over expected strain magnitude and the bars average the two swapped runs. With a common readout gain estimated by $\bar R_P$ and $k=F_\mathrm{finite}/F_\mathrm{published}$ the finite prediction on the published normalization is $(1-k)\bar R_P$. The matched published model gives zero. The same optical input also enters the observation. If its standard deviation is at most $s_P$, the residual standard deviation lies between $s_\Delta-|1-k|s_P$ and $s_\Delta+|1-k|s_P$, regardless of correlation. We use the positive lower endpoint when checking that a row is within two error units. The shared 0.41% optical power scale shifts rows coherently by roughly 0.41 percentage points in the residual. It already contributes to the published error budget. [Individual ratios](data/arm_ratios.csv) · [Signed comparisons and uncertainty sensitivity](results/optical.csv)

A common additive readout offset specific to each run cancels in the pair difference. If the readout gain is static and changes by at most $L$ per Hz, sorting and matching the two frequency pairs bounds the residual from imperfect swapping by $0.0263\,L$ at worst. For an independently changing slope in each run, comparison within each run gives $0.15575\,L$ at worst. These are coefficients multiplying an unknown slope. The measured ratios come from estimates on shared hardware and the same absolute calibration scale. The positive residuals therefore cannot be combined as eight independent detections. [Actual frequencies and epochs](data/runs.csv) · [Frequency matching and diagnostic export](study.py)

## Data provenance

Ross et al. give the geometry in Table I, independent model predictions in Table II and the corrected force peaks and combined measurement errors in Table IV. The unmeasured 8.32 Hz force is blank in the transcription. The instrumentation was operated on 4 December 2019. The 2021 source archive SHA-256 is `a86a77108485bd5f4c14684426309e5d3ee78780ac28dbb5f8f182a50ef11e0e`. [LIGO publication and documents](https://dcc.ligo.org/LIGO-P1900244/public) · [Primary article](https://doi.org/10.1103/PhysRevD.104.082006) · [Source archive](https://arxiv.org/src/2107.00141v1)

Jones et al. give the run times and drive frequencies in Table I and the individual and paired amplitude ratios in Fig. 5. The upper panel provides 32 measured ratios with uncertainties. The lower panel supplies the eight scored differences. The extractor reads vector error-bar endpoints against the figure’s axis ticks and associates the bars with the table frequencies. Reconstructing the paired differences from the upper points agrees within 0.00002 in dimensionless ratio. The figure is the released data product used here. These points carry the authors’ reduction and cannot recover their underlying time-series covariance. The source archive SHA-256 is `aa538aa9459e805666f125435eb0f71143b438edbab5e95255764a9a0c2e0bea` and the extracted vector PDF SHA-256 is `e79f98172b5675b1efdd8c01005db2c8ee258d43422a99373832512868fa8ab8`. [Vector extractor](extract.py) · [Analysis and Fig. 5](https://arxiv.org/html/2609.01917v2) · [Data-bearing source archive](https://arxiv.org/src/2609.01917v2)
