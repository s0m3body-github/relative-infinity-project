# What the detector and the finite calculation bound

## Two counts in one instrument

Prepare unpolarized atomic hydrogen in its ground state. An electron either emerges with the incident energy, leaving the atom in its ground state, or gives it the energy to reach the second level. The 1987 reading is the ratio of these counts after experimental corrections. Write the differential rates as $N$ and $X=X_{2s}+X_{2p}$. For incoherent incident fluence and a common nonnegative acceptance $w$, the detector reads

$$R=\frac{\int wN}{\int wX}=\frac{\int wX(N/X)}{\int wX}.$$

A positive lower bound on $X$ makes the second expression a weighted average. It covers arbitrarily uneven angular efficiency, including efficiency that varies with incident energy. Different transmissions for the two outgoing energies require their own calibration. [Published ratio observations, Table XI](https://doi.org/10.1103/PhysRevA.41.5916) · [Frozen choices](protocol.txt)

The detector calculation holds the proton fixed and uses the archived Coulomb orbitals, exchange columns, spin weights and analytic direct Born completion. For each of 99, 100, 101, 199, 200 and 201 eV we enclose every polar angle in a ten-degree interval about each experimental setting. A separate numerical calculation integrates circular cones, using either the original energy or the line fluences 1/4, 1/2, 1/4. The rigorous enclosure applies on those discrete energies. Extending it across a continuous beam spectrum requires energy-dependent bounds on the scattering matrix, including possible channel thresholds. A coherent time gate also needs the incident phase information. [Integrated cones](beam.csv) · [Interval enclosures](support.csv)

## Proof between angular nodes

Expand the Legendre polynomial in the incident partial wave using

$$P_j(\cos\theta)=\sum_{b=0}^j c_b c_{j-b} e^{i(2b-j)\theta},\qquad c_b=4^{-b}{2b\choose b}.$$

This follows by factoring the generating function for $P_j$. Differentiating gives the associated harmonic for the $|m|=1$ component. Include the exact angular momentum coupling and both complex spin amplitudes. The second derivative of the finite sine or cosine sum is bounded by $\sum_p p^2|C_p|$.

For the direct Born term write $d=|{\bf k}_i-{\bf k}_f|^2$, $U=2k_i k_f$ and $m_j=\sum_r |w_r|r^j$ for the archived radial overlap. On the interval, $d$ is at least its value at the lower angle, and $|d'|,|d''|\le U$. The numerator's angular form is the matrix element of the plane wave between normalized spherical harmonics. Differentiating the exponential and using Cauchy–Schwarz bounds the numerator and its first two derivatives by $B_0=m_0+\delta_{1s}$, $B_1=k_f m_1$ and $B_2=k_f m_1+k_f^2m_2$. The Born contribution to the curvature bound is

$$2\left[B_2/d+2B_1U/d^2+B_0(2U^2/d^3+U/d^2)\right].$$

The complete amplitude differs from its linear interpolant on a cell of width $h$ by at most $e=h^2\sup|f''|/8$, using the integral interpolation remainder. With endpoint amplitudes $u,v$, the intensity differs from the interpolation of the two endpoint intensities by at most $|u-v|^2/4+2\max(|u|,|v|)e+e^2$. Add the four intensities with their spin, speed and magnetic multiplicity weights. If their elastic and excited error bounds are $e_N,e_X$, the ratio deviates from the endpoint-ratio interval by at most $(e_N+r_{\max}e_X)/X_{\min}$. Every stored denominator lower bound is positive. We use 500 subintervals per ten degrees, 176-bit Arb ball arithmetic, and outward-rounded bounds for the given binary input columns. Momentum-space truncation and the physical accuracy of those columns need separate estimates. [Executable proof](enclosure.py) · [Independent angular-harmonic checks](test_enclosure.py)

## An omitted excitation can return in finite time

An independent control admits an exact calculation. Give a hydrogen ground state an ideal plane-wave impulse $U=e^{iqz}$, let it evolve for a time $t$ under $H=p^2/2-1/r$, then give it the inverse impulse and count its return to the ground state. Transfer $q$ equals the momentum change for a detected electron exciting $n=2$ at each of the six settings. This defines a specified preparation of the target. An actual two-electron collision has a distribution of intermediate transfers and delays.

If $p_l$ is the population at target angular momentum $l$ just after the impulse, rotational invariance, the spherical-Bessel addition theorem and the hydrogen ground-state density give

$$\sum_l p_l P_l(x)=\langle 1s|e^{i({\bf q}-{\bf q}')\cdot{\bf r}}|1s\rangle=[1+q^2(1-x)/2]^{-2},\qquad x=\hat q\cdot\hat q'.$$

For $b=q^2/2$, $p_l=-(2l+1)Q'_l(1+1/b)/b^2$, with $Q_l(z)=\tfrac12\int_{-1}^1P_l(x)/(z-x)\,dx$. The recurrence starts from $Q_0=\tfrac12\log[(z+1)/(z-1)]$ and $Q_1=zQ_0-1$. Positivity and $\sum_l p_l=1$ turn a finite partial sum into an enclosure of the *entire* angular remainder. The calculation uses 320-bit balls. [Exact finite calculation](angular_return.py) · [Six transfers and their minimum cutoffs](return.csv)

Write $p=\sum_{l>L}p_l$ and $\chi=U|1s\rangle$. A model that projects out the higher angular momenta after the first kick and discards their return gives return probability at most $(1-p)^2$ at any delay. The central Hamiltonian commutes with the projection. For the full target take out the ground-state phase. Its real return amplitude is at least $1-t^2 M_2/2$, by the spectral inequality $\cos x\ge 1-x^2/2$, where $M_2=\|(H-E_{1s})\chi\|^2=q^2/3+q^4/4$. Here $\langle p_z\rangle=0$ and $\langle p_z^2\rangle=1/3$. For $0\le t\le\sqrt{p/M_2}$ the full return probability therefore exceeds the projected one by at least $p-3p^2/4$.

At the 100 eV, 60° transfer, cutting after $f$ discards 27.386% of the kicked norm squared. The projected and full return probabilities differ by at least 0.2176 throughout the first 0.1373 atomic time units, about 3.32 attoseconds. Keeping through $l=13$ brings the discarded population below 0.001 for this single impulse. The corresponding minimum cutoffs across the six settings are 7, 10, 13, 10, 14 and 19. This shows which information a hard angular cut can lose. Translating this bound into an error on the experimental ratio requires the incident collision packet and the coupling back into the measured outgoing channels. [Earlier finite-packet residual inequality](../derivation.md) · [1990 continuum calculation and angular convergence discussion](https://doi.org/10.1103/PhysRevA.41.5916)

## How accurately must a return law predict the detected amplitudes?

Write the two outgoing vectors as $a$ for elastic scattering and $b$ for the excited states. Their components include the square roots of incident spin weights, outgoing-to-incoming speed ratios and magnetic multiplicities. At one detector setting the predicted ratio is $R=\|a\|^2/\|b\|^2$. To reach an experimental edge $B$, the two new norms must obey $\|a'\|=\sqrt B\,\|b'\|$. The reverse triangle inequality bounds the change in each vector below by the change in its norm. Equality is attained by keeping both vector directions and phases fixed. Orthogonal projection of the two norms onto the line of slope $\sqrt B$ gives the exact minimum relative change,

$$
\min_{R'=B}\frac{\|(a',b')-(a,b)\|}{\|(a,b)\|}
=\frac{|\sqrt R-\sqrt B|}{\sqrt{1+R}\sqrt{1+B}}.
$$

This also applies to an incoherent mixture when each energy and angular response is included as a separate component with its square-root weight. At the 100 eV, 60° central setting the 24-orbital prediction needs at least **0.169%** change in this joint amplitude to enter the three-error band and **1.94%** to reach the central measurement. The 34-orbital prediction needs **0.0860%** to enter. The 36-orbital sensitivity is inside by a distance of **0.1508%** to the nearest edge. An independently derived upper bound smaller than that distance would protect its verdict at this setting. The separate impulse-probability bound measures a different experiment. [All six amplitude distances](targets.csv) · [Executable minimum-distance check](../../../../simulator/test_collision_response.py)

## One finite redistribution of outgoing flux

For a fixed incident energy, total angular momentum and spin, keep the elastic outgoing amplitude $1+S_{11}$. Let $B^2$ be the sum of the outgoing probabilities in $2s$ and $2p$, and $U^2$ the remaining outgoing probability. Multiply the excited amplitudes by a single positive number $g$, and reduce the other outgoing norm to $\sqrt{U^2-(g^2-1)B^2}$. There is an ordinary rotation in the two-dimensional span of the excited and remaining vectors which does exactly this and preserves the column norm. Each vector keeps its internal phases. The angle of rotation depends on that column's independently computed norms. An increase is possible only if $g^2 B^2\le 1-|1+S_{11}|^2$. The computation subtracts the recorded flux defect and $10^{-14}$ before dividing. The resulting conservative capacity for all 904 stored spin columns is **1.05517497**. The limiting sector is 100 eV, total angular momentum 83, singlet. This bound concerns the archived finite solutions. Bounding physical target truncation requires a separate estimate. Computing an asymptotic rotation from the outgoing state supplies a possible scattering column. A local Hamiltonian or reciprocal transition rule for arbitrary incident channels remains to be derived.

Only the retained excited partial waves through $J=112$ change. The elastic amplitude, direct Coulomb term and the analytic completion at higher angular momenta keep their original values. Write $F$ for the original measured-channel amplitude and $D$ for its retained partial-wave contribution before the high-wave completion. The new excited count is
$$
X(g)=\|F+(g-1)D\|^2=A+2(g-1)B_1+(g-1)^2C,
$$
where the norm includes the speed, spin and magnetic weights. Here $B_1=\operatorname{Re}\langle F,D\rangle$. Invert this quadratic separately at the 25 absolute excitation readings and take the median of the positive-slope roots. Equal angular weights avoid a fitted weighting scheme. The same coefficient then applies at 54, 54.4, 100 and 200 eV. The median is an explicit empirical choice. The optical density calibration used by that experiment is an input. The six measured ratios and the comparison curves do not enter the estimator. This is a retrospective test.

For the input envelope, allow each ordinate to range between its two published graphical caps. Monotonicity of the inverse and of an order statistic bounds the median by the medians of the respective lower and upper roots. This deterministic sensitivity permits shared scale shifts and uses no assumption of independent errors or a confidence level for the 25-point box. Intersect with the finite flux capacity, evaluate both endpoints and any interior quadratic vertex, then divide the unchanged elastic intensity by the excitation extrema. Solving each signed ratio band in reverse gives the range **1.01061954–1.05517497** for the intensity factor after the flux constraint. At the central calibration the real photon correlation at 140° changes from 0.16761 to 0.16753. The separate 36-orbital uncalibrated value 0.20677 fails that observation. [Calibration points, signed ratios and all transfers](external-calibration.json) · [Computation](redistribution.py)

A pointwise check uses the earlier 54 eV excitation measurements. To test impossibility, add the recorded flux defect and the $10^{-14}$ allowance to the available norm before taking the minimum over the 54 eV columns. This gives an upper bound of **1.06049154** for the intensity factor even if a separate coefficient is allowed at that energy. On $0\le g\le\sqrt{1.06049154}$ the excitation is a convex quadratic, so its maximum is attained at one of the endpoints. At 20° it reaches at most 0.87072, below the experimental two-error lower edge of 0.900. At 100° its maximum is 0.004712 against a lower edge of 0.004760. The 130° requirement fits inside the interval. These exclusions apply to proportional transfer in every retained angular channel with the same elastic amplitude and Coulomb completion. The absolute data and the nominal ratios use different laboratory calibrations. [Pointwise evidence and calculations](external-calibration.json)
