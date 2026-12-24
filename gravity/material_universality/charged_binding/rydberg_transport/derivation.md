# From a measured optical interval to transported material energy

## What the experiment determines without extrapolation

Use the proper time of a clock at rest with the corrected spectrometer. Let $u=\delta\Phi_\odot/c^2$, positive toward aphelion, and $\beta_j=d\ln\nu_j^{\rm proper}/du$. A local frequency ratio gives $b_j=\beta_j-\beta_{\rm Cs}$. Assume the response coefficients are stable across the compared campaigns. For two intervals sharing their middle level, energy addition gives an observable for the entire excitation.

$$
 E_{18}=h(\nu_{12}+\nu_{28}),\qquad
 b_{18}=\frac{\nu_{12}b_{12}+\nu_{28}b_{28}}{\nu_{12}+\nu_{28}} .
$$

The measured frequencies give $E_{18}=13.385961$ eV and $E_{18}/I_1=0.984375144$. The denominator uses the measured ionization frequency and ground hyperfine correction. The two optical experiments start or finish on the prepared $2S,F=1$ level and publish hyperfine-corrected frequencies. The calculation uses their published centroid convention and stable hyperfine reductions. If their applied corrections are fixed numbers in caesium units, the $2S$ shift cancels on adding the two frequency changes. Expressing the resulting derivative per unit excitation energy from the actual $1S,F=1$ state, instead of the $1S$ centroid, multiplies the coefficient by 1.000000110. Independent shifts or distortions of the unresolved upper hyperfine lines would require further information about the readout. [1S–2S measurement](https://doi.org/10.1103/PhysRevLett.110.230801) · [2S preparation and 8D readout](https://arxiv.org/abs/2111.08554) · [Ionization measurement](https://doi.org/10.1103/PhysRevLett.132.113001)

In the weak stationary field, take $N=1+u$ relative to a reference location. If an adiabatically transported preparation has coordinate energy $N E(u)$, conservative work gives $\Delta m_{\rm pass}=c^{-2}\partial_u[NE]_{u=0}$. Its inertial excitation mass is $E(0)/c^2$ under the local mass–energy relation. Compare this with an equal amount of energy stored in caesium clock excitations. The anomalous difference in passive mass per hydrogen-atom mass is

$$
 \frac{\Delta m_{\rm pass}-(1+\beta_{\rm Cs})\,E_{18}/c^2}{m_{\rm H}}
 =\frac{E_{18}}{m_{\rm H}c^2}\,b_{18}.
$$

The ratio on the right is $1.42588\times10^{-8}$ times the measured slope. This is a conservative-work inference for the excitation prepared in the experiment. The 8D state decays during spectroscopy. A direct acceleration experiment would also need a specified free-flight time, survival or decay readout, inertial response and forces on the separated constituents. The active gravitational source of an excited atom is a distinct observable. [Weak-field material derivation](../derivation.md) · [Mass inputs](../constants.py) · [Excitation calculation](records.py)

## Dependence on the acquisition window and apparatus

At the 17 dates let $x_i=\nu_{28}(GM_\odot/{\rm AU}\,c^2)(1-1/r_i)$ with $r_i$ the geometric Earth–Sun distance in AU and frequency in kHz. Fit $y_i=a+Dx_i$ to the already corrected Fig. 2b offsets. The unknown constant $a$ absorbs the frequency origin and all common additive corrections. The nominal covariance is

$$
 V_{ij}=\delta_{ij}s_i^2+\mathbf1_{b_i=b_j}\,t_{b_i}^2 .
$$

Here $s_i$ is the published individual counting error and $t_b$ is 0.32, 0.54 or 0.37 kHz. Independence of the three corrections and the counting errors is an analysis assumption. The authors also assigned uncertainty to field orientation, AC–DC cross-talk, frequency transfer, second-order Doppler shifts, Zeeman effects and other minor corrections. Their aggregate absolute systematic error does not specify a covariance between dates. The daily zero-field estimates, the alternative line model and the free-offset and free-drift fits show the consequences for a seasonal analysis. The 8D–8F near degeneracy makes the field diagnostic particularly relevant. The experiment also measured 12D line distortions under polarization changes. [Primary methods and absolute error budget](https://arxiv.org/abs/2111.08554) · [Same-day power fits, thesis Fig. 6.4](https://api.mountainscholar.org/server/api/core/bitstreams/8032c01c-e33d-4de4-906d-a0f6c015aa91/content)

The estimator is linear in the observed frequencies, $\widehat D=\sum_i l_i y_i$. A bias of unknown sign bounded by $d$ kHz in each setup can change it by at most $d\sum_b|\sum_{i\in b}l_i|$. If frequency and field estimates may be correlated within each setup, the largest variance allowed for these fixed weights is

$$
 \sum_b\left[\sqrt{\sum_{i\in b}l_i^2s_i^2}+
 t_b\left|\sum_{i\in b}l_i\right|\right]^2.
$$

This follows from Cauchy–Schwarz for the covariance between each setup’s statistical frequency estimate and its field correction. The bound assumes independent setups and the published statistical variances. Common systematic errors cancel from contrasts. Completely free offsets remove the between-setup information.

The exact acquisition hour is unpublished. The nominal fit uses local noon. The Earth–Sun range decreases throughout each logged date. To allow every date its own time, define the intercept-projected inverse covariance $P=V^{-1}-V^{-1}{\bf1}({\bf1}^TV^{-1}{\bf1})^{-1}{\bf1}^TV^{-1}$. In its seminorm, let $X=\|x\|_P=1/{\rm SE}(\widehat D)$ and $e=y-\widehat D x$. A per-date design change $\delta$ obeys $\|\delta\|_P\le R=\sqrt{\sum_i(\max|\delta_i|/s_i)^2}$, because $V$ dominates the diagonal statistical covariance. The extrema for each date come from its two local midnight ranges. Orthogonality $\langle x,e\rangle_P=0$ gives

$$
 |\widehat D(x+\delta)-\widehat D(x)|
 \le R\,\|e\|_P/(X-R)^2+|\widehat D|R/(X-R).
$$

This allows arbitrary acquisition-weighted mean times inside each logged day and changes the nominal slope by at most 0.000521. Its statistical standard error lies between 0.01262 and 0.01282. Line-center calibration matters appreciably more in this dataset. [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) · [Archived ranges](data/earth_sun.csv) · [Fit implementation](records.py)

## Which radial interactions the new line can test

Write $w_j=\langle j|W|j\rangle$ for an extra local scalar energy $uW(r)$ that vanishes at separation. Here $r$ is in reduced Bohr radii and $W$ in reduced Hartrees per unit $u$. In first-order point-Coulomb theory the 1S–2S, 2S–6P, 2S–8D and ionization responses relative to caesium are

$$
 O=g+\tfrac83(w_2-w_1),\quad P_6=g+9(w_6-w_2),\quad
 D=g+\tfrac{128}{15}(w_8-w_2),\quad I=g-2w_1.
$$

Here $g$ contains the common gross-scale response minus the caesium response. The orbitals are 6P and 8D even though their different angular momenta are suppressed in the subscripts. Spin-dependent forces, separately anomalous fine structure and a change of the source during a campaign would introduce further parameters.

For the earlier signed profile, $O=P_6=0$ at $g=0$ and its first-order H maser response is zero. Its ionization coefficient per unit amplitude is $7.4333663\times10^{-8}$ and its 8D optical response is $2.9516983\times10^{-7}$. Their ratio $K=3.970876965$ gives a measurable extra binding coefficient $(D-O)/K$ and full threshold $O+(D-O)/K$. The latter is **−0.00457 ± 0.00320** in the nominal calibration. The family predicts $P_6=O$, 1.81 combined standard errors above the earlier observed 6P slope. [Earlier counterexample and origin of the Fermi response](../hydrogen_height/derivation.md) · [Exact calculation](response.py)

For mixtures of exponentials with inverse ranges $q\ge2$ and strengths of a common sign, form $T=(P_6+2D)/3$. This fixed choice gives the new line twice the contribution of the older upper line. It uses no fitted frequency residual. Multiply the four single-exponential radial expectations by the same positive polynomial denominator $\prod_{n=1,2,6,8}(q+2/n)^{2n+1}$ and expand at $q=2+x$. All 36 nonzero coefficients of $P_6-O$ and $T-O$ are positive. Each ratio of the resulting polynomials for $x\ge0$ is an average of the corresponding coefficient ratios with positive weights. This yields

$$
 1.0227010 < (D-O)/(P_6-O) < 1.0482759,\qquad
 0.2603050 < (I-O)/(T-O) < 0.2672606 .
$$

The rounded inequalities enclose the exact endpoints. The same-sign assumption preserves these enclosures when the single exponentials are summed. The zero-amplitude limit is obtained by continuity. For every allowed transfer weight $w$, $(1-w)O+wT$ estimates $I$. Treating the three experiments’ errors as independent gives its variance by squared-weight propagation. The lower Gaussian limit is concave in $w$ and the upper limit convex, so taking the outer endpoints covers this class at nominal 95% for each fixed shape and the stated calibration model. The same argument forecasts $D$ from $O$ and $P_6$ without using the 8D outcomes. [Finite polynomial certificate](response.py) · [Alternate fixed weights and earlier-run controls](data/results.json)

## Arbitrary signs and a finite residual error

There is an exact elimination of both well-penetrating S-state shifts for any radial perturbation.

$$
 I=\tfrac34 O-\tfrac27 P_6+\tfrac{15}{28}D+
       \tfrac{18}{7}w_6-\tfrac{32}{7}w_8 .
$$

Substitution cancels $w_2$ and gives $-2w_1$ with a unit coefficient for $g$. If $|W(r)|\le A e^{-qr}$, the two upper expectations give a residual bounded by $(18\langle e^{-qr}\rangle_{6P}+32\langle e^{-qr}\rangle_{8D})A/7$, or $3.766\times10^{-5}A$ at $q=4$. A smaller certified bound comes from optimizing a different three-clock combination. Let $k(r)$ be the residual linear combination of normalized radial densities for $I-\sum_j\lambda_j b_j$ with $\sum_j\lambda_j=1$. Then

$$
 |\delta I|^2\le A^2\,\frac{2}{q^3}\int_0^\infty k(r)^2 r^2e^{-qr}dr .
$$

The Gram matrix consists of finite rational sums of exponential moments for rational $q$. Minimizing this quadratic expression over the two free weights and enclosing the final square root gives $\lambda=(0.74688286,-0.21582255,0.46893970)$ and radius $7.974767\times10^{-6}A$ at $q=4$. The previous two-clock radius was $2.395696\times10^{-4}A$. This optimization minimizes a provable shape error. The statistical error and this worst-case error have different meanings. [Old two-line bound](../hydrogen_height/response.py) · [New certificate](response.py)

Without an independent norm bound a further counterexample survives. Set $q_j=2(3/2)^j-2$ for $j=2,\ldots,7$ and $W=\sum c_j e^{-q_jr}$. Impose three optical nulls and zero coefficients for both the rational and $\ln(3/2)$ parts of the Fermi response. Signed minors of the resulting $5\times6$ rational matrix give a kernel vector normalized to $\sum |c_j|=1$. Its ionization coefficient is **−1.0400085 × 10⁻¹⁰** per unit amplitude with all five constraints exactly zero. The statement concerns the derivative at the reference potential. [Rational weights and exact responses](data/results.json)

More generally, combine the two complete 1S-to-upper energies for principal numbers $n<m$ with coefficients $-n^2/(m^2-n^2)$ and $m^2/(m^2-n^2)$. Their sum is one and their weighted Coulomb upper binding vanishes. Only the two upper shifts contribute to the remaining ionization error. A circular state has $\ell=n-1$ and radial probability proportional to $r^{2n}e^{-2r/n}$, giving $\langle e^{-qr}\rangle=(1+nq/2)^{-(2n+1)}$. At $n=8,16$ and $q=2$ this gives a two-state error below $4.00\times10^{-17}A$. This is a prospective mathematical certificate. The observed Colorado 8D state has $\ell=2$ and the three released high S states have $\ell=0$. A direct, dated threshold or an independently justified bound on the allowed endpoint interaction is still needed for a general material conclusion. [Circular-state identity and noncircular measured case](response.py)
