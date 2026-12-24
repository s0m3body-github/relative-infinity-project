# Can a finite exchange have the standard Lorentz symmetry?

The [original radial material clock](../derivation.md) has two complex directional amplitudes per site. The clock reads the relative phase between nearby internal preparations. A receiver can compare either two laser resonances or the number of phase cycles accumulated between encounters. Here the update grid is stationary in the laboratory. Its time coordinate is the time of the fully open reference clock. The following obstruction applies in flat space before introducing an external potential.

## A bound for every nonnegative schedule in one dimension

A cycle of length $T$ has $n$ equal translations over $cT/n$ each. At step $j$ the exchange rotates the two amplitudes by a fraction $w_j$ of the rest phase $a$, with $w_j\ge0$ and $\sum_j w_j=1$. Set $b=pcT/\hbar$, using the additive generator of spatial translations. Let $X,Z$ denote Pauli matrices. In order of application each factor is

$$U_j=e^{-ibZ/n} e^{-i w_j a X},\qquad \cos\Omega=\tfrac12\operatorname{tr}(U_n\cdots U_1).$$

Use the positive branch through $\Omega(a,0)=a$, $0<a<\pi/2$. Energy is $\hbar\Omega/T$ and packet velocity is $v=c\,\partial_b\Omega$. Determine the inertial mass from kinetic energy by writing $\Omega=a+b^2/(2x)+O(b^4)$ with $x=m_i c^2T/\hbar$. The usual relativistic energy at fixed rest phase requires $x=a$. A single exchange gives $\cos\Omega=\cos a\cos b$, $x=\tan a$. An infinitesimal internal gap at fixed momentum has rate $\partial_a\Omega=\sqrt{1-v^2/c^2}\cos b$. The extra factor is directly testable under the laser assumptions below.

**Distributing the exchange cannot restore exact ordinary boosts in this family.** Let $P_j=\sum_{\ell=1}^j w_\ell$. Differentiate the product twice with respect to $b$ at zero. Each insertion supplies $-iZ/n$. Since $ZXZ=-X$, the rotations between two insertions change sign. Coincident insertions contribute the trace of the unmodified rest rotation. Thus

$$\frac{\sin a}{x}=-\partial_b^2\cos\Omega(a,0)=
\frac1{n^2}\sum_{j,k}\cos\!\left[a(1-2|P_j-P_k|)\right].$$

Group the ordered pairs by cyclic separation $r$. Replacing an arc fraction $d$ by $1-d$ leaves the cosine unchanged. The mean forward arc for a fixed $r$ is $r/n$, since each weight appears in exactly $r$ arcs. The function $\cos[a(1-2d)]$ is strictly concave on $[0,1]$ in this phase range. Jensen's inequality and the elementary cosine sum give

$$\frac{\sin a}{x}\le\frac1n\sum_{r=0}^{n-1}\cos[a(1-2r/n)]
=\frac{\sin a}{n}\cot(a/n),\qquad
\boxed{\frac a x\le\frac a n\cot(a/n)<1}.$$

Equality at the first inequality requires uniform mixing, already from separation one. The gap below one for uniform mixing begins at $a^2/(3n^2)$. This is a finite-cycle obstruction for these generators, weights and additive energy and momentum. It leaves open different generators, a different notion of physical time or a different causal network.

[Boost calculations](boost.py) used 2, 3, 4, 6, 8, 12, 16 and 24 translations, with equal weights, weights proportional to $j$, weights proportional to $2^{1-j}$ and all mixing at the start. Across six rest phases and five rapidities the largest absolute phase error at $b=a\sinh y$ against $a\cosh y$ was 0.0220694 with a single kick and 0.00003570 with 24 equal kicks. The theorem supplies the scope beyond the grid.

## A nonlinear change of variables

The single exchange satisfies $(\sin\Omega)^2-(\cos a\sin b)^2=\sin^2 a$. These variables transform as a conventional two-vector on the chosen branch. A one-particle dispersion test alone would therefore be inconclusive. For context see [Bibeau-Delisle et al.](https://arxiv.org/abs/1310.6760).

Start with two opposite massless modes of energy phase $a$ each and two equal outgoing modes at rest. Apply the same rapidity to all four in the new variables, then invert on the principal branch. At $a=0.1$, $y=1$, the new totals agree to roundoff. Incoming minus outgoing *translation generators* are +0.00222280 in energy phase and +0.00171004 in momentum phase. Ordinary boosting of one rest mode misses its dispersion by −0.000149480 in phase. These are kinematic counterexamples. A proposed change to the conservation law would also have to specify how a local vertex and distant detectors implement it. No scattering probability was assumed.

## Three spatial dimensions

[The directional calculation](axes.py) uses $\alpha_i=X\otimes\sigma_i$, $\beta=Z\otimes I$ and unitary rotations by the components of $\mathbf b$ and by $a$. One update uses the axes in fixed order followed by the mass rotation. The symmetric version uses half angles in order $mxyzzyxm$. The cyclic version uses three such symmetric updates with cyclically permuted axes and one third of the angles. Repeat the subcycle $n$ times, dividing all angles by $n$. Each axis has low-momentum speed $c$. The gate counts differ.

For each of three mass angles and four momentum magnitudes we checked both positive bands in 1,029 directions. These are the signed largest absolute fractional phase errors at $a=0,\ |\mathbf b|=0.4$, measured against the rotationally invariant continuum.

| Order | One subcycle | 128 subcycles | Maximum probability at the positive corner in one subcycle |
| --- | ---: | ---: | ---: |
| Fixed | −0.089737 | −0.00060213 | 0.25 |
| Symmetric | −0.0089594 | −0.000000543 | 0.0625 |
| Cyclic | −0.00099173 | −0.0000000603 | 0.0000610 |

The corner exposes a different defect. The unique path taking every positive spatial shift ends at $(cT,cT,cT)$, at distance $\sqrt3\,cT$. Its internal matrix is the ordered product of positive projectors $(I+\alpha_i)/2$ for the massless case. The largest squared singular value gives the last column. Consecutive distinct axes give a factor of one half in squared norm on the preceding subspace, so repetitions suppress the path while retaining nonzero support at every finite count. All three rules violate a strict light front at the calibrated $c$. A wave packet with a nearly isotropic phase does not certify causal support. Keep the cyclic version as a numerical control.

[Measured consequences](measurements.md) · [A causal alternative](diamond.md) · [Runs and revisions](runs.md)
