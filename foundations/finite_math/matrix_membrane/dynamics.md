# What can Hajduch borrow from matrix theory?

A membrane interaction offers a specific law for transferring energy between neighbours. One auxiliary variable per link reproduces a measured cavity swap and the direction of circulation in a three-qubit loop. An open line of three photonic cavities exposes a consequence hidden in both tests. The central cavity has twice as many neighbors as either end. The simplest rule shifts its frequency by a whole coupling strength, but the measured spectrum allows only a small fraction of that shift in the nearest-neighbor model. The same calculation on a spherical membrane gives an exact resolution requirement for a specified interaction.

The starting point is the positive **trace** of the squared commutator in the bosonic matrix potential. The BFSS conjecture connects supersymmetric matrix quantum mechanics at large rank to eleven-dimensional M-theory in a light-front setting. The finite-rank lightlike compactification fixes a longitudinal momentum sector. For the spherical calculation below we vary the resolution of a normalized shape at fixed scale and coupling. For the laboratory comparison we make a separate physical hypothesis that uses the **matrix inside the trace** to generate an exchange. BFSS does not prescribe that identification for cavities. [BFSS](https://arxiv.org/abs/hep-th/9610043) · [Finite momentum sectors](https://arxiv.org/abs/hep-th/9704080) · [Spherical matrix membranes](https://arxiv.org/abs/hep-th/9711078)

## Which variables can actually exchange an excitation?

Try the positive matrix $K=[A,B]^\dagger[A,B]$ itself as the Schrödinger generator in the observed doublet. For two Hermitian two-by-two matrices $i[A,B]$ is traceless Hermitian. Its eigenvalues are opposite and its square is a multiple of the identity. Any sum of such squares in that same doublet only generates a common phase. In the 25 archived transmon–cavity swap measurements the resulting held-out RMS population error is **0.32515**, with the original detector phase, drift, gain and damping. The ordinary exchange model gives **0.02394**. This rules out this particular identification of generator and coordinates.

Add one auxiliary state to the two observed states. Let $A=\mathrm{diag}(0,0,1)$ and let $B$ have real unit entries connecting the auxiliary to each observed state and its Hermitian conjugates. Direct multiplication gives

$$
K=\begin{pmatrix}1&1&0\\1&1&0\\0&0&2\end{pmatrix}.
$$

With the measured hopping multiplying $K$, the observed block generates the existing exchange exactly. The auxiliary has zero population during the projected evolution. It is a variable in the construction of the coupling, with no demonstrated additional physical level in the cavity. Both hypotheses replay the same 25 pointwise signed residuals against the same standard reference. [Signed replay code](doublet.py) · [Calibration and measured counts](../../../simulator/README.md) · [Valadares et al.](https://doi.org/10.1038/s41467-024-50201-7)

For a graph, put the site-to-auxiliary amplitudes into a matrix $L$, take $A$ as the auxiliary projector and put $L$ and $L^\dagger$ in the off-diagonal blocks of $B$. The physical block of the square is $LL^\dagger$. Give each of the three measured loop links one auxiliary with equal endpoint magnitudes. Two real columns and the column $(e^{i\Phi},0,1)^T$ give a uniform diagonal of two and the usual three hoppings with net phase $\Phi$. Using the apparatus's nominal 2 MHz hopping and applied phases $0,\pm\pi/2$, the projection predicts **all four nonzero-flux directions** at 100 and 200 ns. Its RMS error over all six contrasts is **0.136**. Erasing the relative phase misses all four directions and raises the RMS to **0.680**. The independent Fourier solution of the three-site Hamiltonian gives the same predictions to displayed precision. The test uses the published direction criterion and finite-duration readouts. The project's finite energy registers describe more of the controller. [Measured contrasts and protocol](../../../gravity/quantum_exchange/triangle/README.md) · [Calculation from the three columns](loop.py) · [Roushan et al.](https://doi.org/10.1038/nphys3930)

## What the middle cavity measures

Özbay and colleagues removed rods from a microwave photonic crystal. They recorded the transmitted spectrum with one defect, two equally spaced defects, and three defects in a line. The isolated resonance was 0.908. The two-defect peaks at 0.879 and 0.928 set the common frequency $c=0.9035$ and hopping magnitude $J=0.0245$. All frequencies below use the paper's unit $\omega_0=c_{\rm light}/(2a)$. Only the two-defect readings enter the calibration. The paper gives three decimal places for these peaks and supplies no individual peak uncertainties. [Original Fig. 2 and Table I, pp. 839–840](https://cubukcu.ucsd.edu/Cubukcu_Lab-UCSD/Publications_files/jqe02.pdf) · [Transcribed values](resonances.csv)

For equal endpoint coupling, $LL^\dagger$ adds one diagonal unit for every incident link. Subtract the common end-site frequency. Write $\eta J$ for the extra diagonal at the middle site, with $\eta=1$ for the matrix square and $\eta=0$ for the equal-frequency hopping model. The antisymmetric end mode has no field on the middle site, so its frequency is exactly $c$. The symmetric end mode couples to the center with amplitude $\sqrt2 J$. This gives the outer frequencies $c+\eta J/2\pm J\sqrt{2+\eta^2/4}$.

| Three-cavity frequency | Measured | Equal link square | Equal site frequencies | Equal-site prediction minus measured |
| --- | ---: | ---: | ---: | ---: |
| Lower | 0.869 | 0.87900 | 0.86885 | −0.00015 |
| Middle | 0.904 | 0.90350 | 0.90350 | −0.00050 |
| Upper | 0.938 | 0.95250 | 0.93815 | +0.00015 |

The measured spacings are **0.035 and 0.034**. The equal link square requires their ratio to be **1:2**, or **2:1** if the sign of the frequency scale is reversed. This fails even if the offset and scale are free. For three ordered readings $L,M,H$, either $H-3M+2L$ or $2H-3M+L$ would have to vanish. A maximum error $e$ in each frequency can change either combination by at most $6e$. After allowing half a final printed digit in each reading, at least one frequency still misses by **0.005**. Propagating the printed precision of both calibration peaks and all three scored peaks gives a worst error of **0.00150** for equal-site hopping. The authors also give full electromagnetic simulations and two overlap-based tight-binding calculations, retained as separate columns in the archive. Their next-neighbor calculation gives 0.866, 0.904 and 0.937. [Signed comparison and rounding calculation](spectrum.py)

Within the equal-hopping line, $\eta=(H-2M+L)/J=-2/49$. Allowing every reported peak its full rounding interval gives **$-1/8\leq\eta\leq1/24$**. This is a bound from the reported digits. The experiment gives no statistical confidence interval for $\eta$. End-to-end coupling, nonorthogonal cavity modes and apparatus systematics can also change the spacing. The result rejects an automatic full-strength shift per equal link for this device. It supports keeping transport and local frequency as separately derived terms. Unequal auxiliary amplitudes could change the conclusion about a matrix generator. For example, endpoints of strength $a$ and center incidences of strength $b$ give equal diagonals when $|a|^2=2|b|^2$.

## An exchange law from two endpoint controls

The matrix construction gives a way to keep its successful transport term. Let $a,b$ be the calibrated complex amplitudes at the two ends of one link. For $v=(a,b)^T$ its square contributes $K(a,b)=vv^\dagger$. Define the exchange as the joint change remaining after counting each end acting alone. Since $K(0,0)=0$, it is exactly

$$
K_{\rm ex}(a,b)=K(a,b)-K(a,0)-K(0,b)
=\begin{pmatrix}0&ab^*\\a^*b&0\end{pmatrix}.
$$

This is an additional **physical hypothesis about what counts as exchange**. It has two observable consequences. Switching either endpoint off removes the transfer. Changing the relative phase changes the signed transfer amplitude while preserving both isolated energies. The formula applies to unequal strengths and complex phases, so it composes across an open line or a ring without a geometry-specific subtraction. The experiment still supplies each site's local frequency and the link calibration. For nominally identical defects we use the common frequency from the two-cavity measurement. The three-resonance result tests that choice without fitting any three-cavity value. The construction gives the conventional hopping term, including its phase, from the proposed subtraction. Its physical origin in a given device can be investigated by varying its two endpoint controls separately. [Exact link calculation](loop.py) · [Finite complex-amplitude tests](../../../simulator/test_matrix_membrane.py)

The same distinction predicts a timed population. Prepare only the center of an ideal, lossless three-site line. With hopping energy $E_J$ the equal link square limits the total transfer to the ends to $8/9$, reached first at $E_Jt/h=1/6$. At that time the joint-change rule predicts a center population below $1/90$. The photonic experiment measured frequencies. This timed prediction has a separate mathematical test. [Finite evolution check](../../../simulator/test_matrix_membrane.py)

Every finite Hermitian Hamiltonian becomes positive semidefinite after a scalar shift, and every such positive matrix has a factorization $LL^\dagger$. Fitting unrestricted entries of $L$ would therefore reproduce any finite-dimensional unitary evolution up to a common phase. For a predictive law of Hajduch, the physical coupling element must set the entries, the local frequencies and their responses to strain, separation or drive phase. The three experiments constrain the projected exchange. Its gravitational stress remains undetermined by these measurements. [Independent capacitor and source constraints](../../../gravity/quantum_exchange/coupler/README.md)

In a separate device, the Pellegrino experiment measures the emission lifetime of quantum dots in the central cavity. The exchange rule recovers the nominal coupled-mode prediction and both miss the near-detuned lifetime after calibration on the far lifetime. The open test and the independent spectral calibration needed to resume are recorded in the [emission study](../../../quantum/energy_exchange/cavity_emission/README.md).

## A finite event and a sharp resolution test

Use a sphere of unit radius. At rank $N=2j+1\ge2$ set $U_i=J_i/\sqrt C$ with $C=j(j+1)$, and let the normalized trace be the mean over the representation. Replace the sphere Poisson bracket by $\sqrt C[X,Y]/i$. In dimensionless shape units take the kinetic energy to be half the normalized trace of the squared shape velocities, and the potential to be $\lambda/2$ times the normalized trace of the squared bracket. The positive $\lambda$ sets the clock scale. This is a classical sector with no incoming drive or damping. The code represents the unnormalized spin generators with rational entries in a nonorthonormal basis. Its positive metric has diagonal $1/\binom{N-1}{k}$ for $0\le k<N$. The generators are self-adjoint in this metric, and all square-root normalizations cancel in the trace coefficients.

Two dipole shapes $X=aU_z$, $Y=bU_x$ give a closed evolution at every rank from two upward. The spin double commutators return the respective initial generators. The equations are $\ddot a=-\lambda a b^2$ and $\ddot b=-\lambda b a^2$. Prepare $a=b=A>0$ at rest, start a uniform local reference at release, and read it at the first common crossing of $A/2$. Conservation gives $\dot a^2=\lambda(A^4-a^4)/2$. In units of $1/(A\sqrt\lambda)$ the elapsed time is in **[1.1422042, 1.1426541]** at every rank. The rank error for this readout vanishes exactly. The displayed width is the separate arithmetic uncertainty. Substituting $u=a/A=1-v^2/2$ makes the integrand $2/\sqrt{1+u+u^2+u^3}$ increasing on $0\le v\le1$. Left and right sums with outward rational square-root bounds enclose it. For $P$ panels the unit-scale width is at most $(\sqrt{32/15}-1)/P+2/(16P^2)$. The displayed result uses 1,024 panels. [Finite calculation](membrane.py)

Now prepare the quadrupole $A_2=U_z^2-I/3$ against the dipole $B_1=U_x$. The observable is the dimensionless interaction coefficient $W_N$ multiplying $\lambda q^2s^2/2$ at specified shape amplitudes $q,s$. For the ordinary unit sphere it is $W=4\langle z^2y^2\rangle=4/15$. The finite spin raising elements give

$$
W_N=\frac{1}{2NC^2}\sum_{m=-j}^{j}(2m+1)^2[C-m(m+1)]
=\frac4{15}-\frac{4}{5(N^2-1)} .
$$

The identity follows from the finite power sums $\langle m^2\rangle=C/3$ and $\langle m^4\rangle=C(3C-1)/15$. All the coefficients and the error are rational. **Rank two misses this interaction completely. Rank 29 is the smallest size that guarantees absolute error at most 0.001 for it and every higher rank.** The error is $4/3915$ at rank 28 and $1/1050$ at rank 29. The guarantee concerns an energy coefficient at a fixed radius, normalization and preparation. The [ordering measurement](ordering.md) has a different rank requirement.

The same trace action gives kinetic coefficients $M_A=\langle A_2^2\rangle=W_N/3$ and $M_B=1/3$. For ranks at least three the two initial projected accelerations are $-\lambda(W_N/M_A)qs^2$ and $-\lambda(W_N/M_B)sq^2$. The first is exact at every such rank. The second retains the factor $1-3/(N^2-1)$. Observing only the first would hide a real resolution error in the reciprocal response. The full quadrupole force also contains $U_x^2-U_y^2$, orthogonal to the prepared quadrupole and of squared trace norm $3M_A$. The two initial accelerations therefore determine only instantaneous projections. A claim about the later quadrupole motion would require evolution of the generated shapes and a time-dependent error bound.

These are mathematical certificates for defined readouts and conditional laboratory models. They do not certify the quantum BFSS limit. In particular the matrix entries in its ordinary quantization still have an infinite-dimensional state space at fixed rank. [Relative Infinity measurement criterion](../relative_infinity_research_notes.md) · [Exact tests and measured counterexamples](../../../simulator/test_matrix_membrane.py)

## Reproduction

~~~sh
python3 -S -m foundations.finite_math.matrix_membrane.membrane
python3 -S -m foundations.finite_math.matrix_membrane.doublet --out build/matrix-membrane/cavity.csv
python3 -S -m foundations.finite_math.matrix_membrane.loop
python3 -S -m foundations.finite_math.matrix_membrane.spectrum
python3 -S -m simulator check --case open-cavity-spectrum --json
python3 -S -m unittest simulator.test_matrix_membrane
~~~
