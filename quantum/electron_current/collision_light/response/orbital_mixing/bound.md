# Bound on the available second-level excitation

At each measured angle let T be the summed differential cross section and r the independently measured differential ratio 2s/2p. The printed lower limits imply a 2s strength of at least l = T_low r_low/(1+r_low). We require each band simultaneously. The experiment supplies no joint covariance for assigning a probability to that intersection. The independent measured 2p integral requires Qp ≥ 2.55 in Bohr radii squared. [Williams, Table 2](https://doi.org/10.1088/0022-3700/14/7/014) · [Eleven observed intervals](../material_channels/data/orbital-bands.json)

For incident and outgoing momenta ki and k, the angular detector uses the same flux normalization as the original scattering calculation. In a sector of angular momentum J and spin s, its integrated norm weight is π(2J+1) times the spin fraction divided by ki². Let b be the archived outgoing vector across the 2s and 2p waves. The Born completion adds a known offset d inside each archived sector and a fixed angular tail beyond J = 112. The offset equals the projection of the analytic Born detector minus the grid Born amplitude already removed from the outgoing column. Rotating the completed amplitudes leaves their combined squared norm fixed. For an arbitrary unitary rotation U of the bare waves, the triangle inequality gives ‖Ub+d‖ ≤ ‖b‖+‖d‖. We sum these bounds with the norm weights and add the actual fixed tail. [Detector and Parseval integral](../material_channels/n3.py) · [Numerical projections](../material_channels/integrals.py)

For 2s, write the detected spin vector as the sum of Y_J0 times x_J, plus the known tail. The coefficients x include the square roots of the spin and flux weights. Orthonormality gives Qs ≥ Σ‖x_J‖². At each angle i the retained amplitude has norm at least m_i = max(0, √l_i − ‖tail_i‖). The largest retained-tail subtraction in the 11 directions is below 7 × 10⁻¹³ in amplitude units. Even without sector capacity information, a normalized harmonic Gram matrix and its maximum absolute row sum give Qs ≥ 0.0239638. Thus every allowed completion on the stated angular space requires combined supply of at least 2.5739638. [Point evaluations and Gram calculation](supply.py)

The individual sectors provide stronger bounds. Let B_J bound ‖x_J‖. On completed waves its square is the spin-weighted available norm in that sector. On bare waves we allow the entire outgoing norm in each spin to enter 2s and then add the absolute value of the 2s completion offset. For angle weights t_i ≥ 0 and wave weights w_J ≥ 1 define

$$
K_{ik}=\sum_J Y_{J0}(\theta_i)Y_{J0}(\theta_k)/w_J.
$$

At each angle choose a unit vector along its retained spin amplitude. Apply weighted Cauchy–Schwarz to the sum of those projections weighted by t_i. Each scalar product between the unit vectors has absolute value at most one. Hence

$$
Q_s \ge
\frac{(\sum_i t_i m_i)^2}{\sum_{ik}t_i t_k |K_{ik}|}
-\sum_J(w_J-1)B_J^2.
$$

Every admissible choice proves its own inequality. Numerical optimization finds weights giving a large lower bound. The standard-library verifier reads the published weights and recomputes the bound independently of optimization. It never uses a computed minimum of the physical collision amplitudes as a proof of impossibility. [Frozen weights](data/dual_weights.json) · [Witness search](optimize_bound.py) · [Verifier](supply.py)

| Frozen reciprocal collision | Upper supply after a bare rotation | Required with bare sector caps | Supply after a completed rotation | Required with completed sector caps |
| --- | ---: | ---: | ---: | ---: |
| 34 orbitals | 2.55567 | 2.60801 | 2.55236 | 2.61866 |
| 36 orbitals | 2.58916 | 2.60803 | 2.58586 | 2.61870 |

Each upper value is rounded upward and each required value downward. The verifier subtracts 10⁻⁸ from the weighted lower sum. Switching between 144 and 224 projection nodes changes the lower bounds by at most 1.1 × 10⁻⁹. The bare primary deficit exceeds 0.0523 and the bare second-target deficit exceeds 0.0188. The same calculation excludes rotations of the unmodified collision on both targets. The inequality is analytic for the supplied finite amplitudes. The numerical witnesses use floating-point integration. The bounds cover the two specified target spaces, fixed Born tail and rotations preserving each J and spin. A change to the incoming collision changes the sector capacities and calls for recomputation. [All bounds, quadratures and angular cuts](data/supply.json)

The strength scan for the three proposed local contacts uses a different bound. Resolve the real symmetric encounter matrix into eigenvalues λ. The multiplier on the amplitude correction is i g λ/(1−i g λ/2). Its derivative has magnitude at most |λ| for real g. The triangle inequality then bounds the derivative of each detector amplitude norm. We test every strength interval using its center, this norm bound times the interval half-width, and a 10⁻¹⁰ numerical allowance. The ratio is compared by cross multiplication on the two nonnegative amplitude norms. Full-detector values check the compressed spectral calculation at three strengths per setting. The final ambiguous interval for the 34-orbital ground donor disappears at a cell width of 0.00003052. [Enclosure and direct checks](enclosure.py) · [Spectral reduction](spectrum.py)
