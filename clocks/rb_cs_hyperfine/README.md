# Can the Sun change the ratio of two local clocks?

The two clocks use the ground-state hyperfine transitions of ⁸⁷Rb and ¹³³Cs. **A common count of local updates gives exactly zero annual change in their ratio.** A stronger result holds for a finite model of the spin interaction. If the electron responds to each spin-½ constituent of the nucleus through the same local rule, adding those pair energies gives an exact cancellation for any common change of that rule. A coupling to the total spin of the nucleus can give a different answer. The current 5D postulates allow both choices. A direct test excludes the explicit unit-strength cubic coupling to total spin. [Illustrated paper](Hajduch_Rb_Cs_Fountains.pdf) · [Offline data and code](Hajduch_Rb_Cs_Fountains_Data.zip) · [Guéna et al., Fig. 3 and Eq. 4](https://arxiv.org/pdf/1205.4235)

## Observable and fifth-field input

An ideal local comparison counts unwrapped microwave phase cycles of the two transitions between the same two reference events. If n computational updates occur in this interval and the phases gained per update are θ_R and θ_C, the ratio is nθ_R/(nθ_C). At fixed local conditions a common factor on the phase increments also cancels. Whole-cycle counts alone have endpoint rounding errors. Ramsey phase relative to the common local oscillator supplies the fractional-cycle observable. In the experiment the fountains used separate trajectories and different cycle times. The authors applied systematic corrections and compared frequencies in common 864-second windows. The final record includes both earlier alternating or separate fountains and later simultaneous dual operation. [Guéna et al., apparatus and averaging](https://arxiv.org/pdf/1205.4235)

For the conditional matter rules below, let x be the value of a local dimensionless scalar relative to its calibration setting at 1 au. Specify its source rather than assigning an absolute clock reading to an atom. In a weak static isolated solar model let ρ label a shell by its physical radius (circumference divided by 2π), μ = GM☉/c², and use the spherical flux rule p_j − p_{j+1} = μ(1/ρ_j − 1/ρ_{j+1}). With boundary value p_B at an outer shell, summing the finite edges gives p(ρ) = p_B + μ(1/ρ − 1/ρ_B). Subtracting the calibration value p_* leaves x = μ(1/ρ − 1/ρ_*). Subdivision telescopes. A relabeling of the radius retains the same physical shells. Adding a constant to both the field datum and its calibration leaves x unchanged. The calibration is a fixed parameter of the interaction once chosen. It requires no live message from a distant clock.

This scalar reaching the atomic interaction is an added hypothesis. A metric redshift between stationary sites alone does not supply an absolute potential observable inside a freely falling atom. At Earth's orbit the calculation uses a linear solar contribution with other sources fixed. The geocentric geometric range approximates ρ to leading weak-field order. The project has supplied a finite static boundary problem here. A dynamical, many-source fifth-field law and its atomic interaction remain open. [Spherical field assumptions](../../gravity/mutual_fall/README.md) · [JPL Horizons conventions](https://ssd.jpl.nasa.gov/horizons/manual.html)

## How the finite spin rule selects the ratio

Write K = I·J in units of ℏ². At zero bias J = ½, and the two clock levels have eigenvalues k₋ = −(I+1)/2 and k₊ = I/2. In the m_F = 0 product basis K has diagonal −1/4 and off-diagonal (I+½)/2. The eigenvalue difference d = I+½ equals 2 for rubidium and 4 for cesium. For H = C + A K, spectroscopy gives hν = d A. C is the scalar part of the atom's total rest energy. Comparing two local settings gives the exact double ratio

    R₂/R₁ = A_R(2) A_C(1) / [A_R(1) A_C(2)],     R = ν_R/ν_C.

Both baseline energies A_i can be calibrated independently of an annual fit. This calculation uses their cancellation in the double ratio. A constant change of energy origin cancels from each gap. A physical field-dependent scalar energy still affects transport. [Previous clock-state derivation](../../gravity/clock_state_weight/README.md) · [Atomic spin and hyperfine data](https://steck.us/alkalidata/index.html)

### An exact cancellation from pairwise spin interactions

Represent a nuclear spin I by N = 2I spin halves in their symmetric subspace. Use N = 3 or 7. These are finite representations of angular momentum. Actual nuclei have orbital angular momentum and internal structure. Treat the subspace, common coupling within each species, fixed electronic spatial state and isolation of the clock doublet as assumptions. Let T_a = J·t_a for the electron and spin constituent a, so K = ΣT_a. The calibration Hamiltonian is C_i + A_i K. At setting x apply the *same* real spectral rule F_x to each pair and sum its contributions, with F₀(T) = T.

Each pair has just two possible eigenvalues, −3/4 and +1/4. On that pair the exact operator is F_x(T) = a(x) 1 + b(x) T, where b is the triplet value minus the singlet value and a is their average weighted by the 3:1 triplet-to-singlet multiplicity. This follows by evaluating both sides on the two eigenspaces. It holds for arbitrary values of F_x there. Summing gives

    H_i(x) = [C_i + N_i A_i a(x)] 1 + A_i b(x) K_i.
    D_i(x) = A_i b(x) d_i.

Thus R₂/R₁ = 1 for every two settings on the positive, nonvanishing gap branch. This is a substantive condition under which Hajduch agrees with GR for the measured ratio. The internal energies and even both gaps can change. The theorem uses a common pair response in dimensionless spin units. Independent field responses of the spatial matrix elements, nuclear magnetic moments or constituent types would require their own calculation.

### A single rule on the whole nucleus can be distinguished

Now apply the same polynomial across species to the sum K, with H_i(x) = C_i + A_i [K_i + λ x P(K_i)]. This model has the same zero-field spin energies, rotational symmetry and finite Hermitian dynamics. A rule on a sum includes cross terms that are absent when the rule is applied separately to the pairs. The fractional gap slope at x = 0 is λ times the divided difference [P(k₊)−P(k₋)]/d.

| P(K) | Rb slope per λ | Cs slope per λ | Rb minus Cs |
| --- | ---: | ---: | ---: |
| 1 | 0 | 0 | 0 |
| K | 1 | 1 | 0 |
| K² | −1/2 | −1/2 | 0 |
| K³ | 19/16 | 67/16 | −3 |

The roots obey K² = I(I+1)1/4 − K/2. Hence every universal polynomial through degree two in this particular normalized perturbation cancels from the ratio exactly. The cubic is the lowest degree in this family that distinguishes the isotopes. On a *single isotope* the cubic also reduces to a scalar plus a linear exchange term. Its effective coefficient now depends on I. These arguments provide two explicit completions of the same reference clock data and 5D bookkeeping. Their different predictions establish the missing physical input.

For the total-spin cubic the exact fractional ratio change relative to x = 0 is −3λx/[1+(67/16)λx]. An increase in solar depth lowers R for positive λ. With λ = 1, fixed as an illustrative interaction strength independently of the measured amplitude, the predicted semiamplitude is about −4.95 × 10⁻¹⁰ using the authors’ annual potential semiamplitude. The true dated signal differs from a pure cosine because Earth’s orbit is perturbed and eccentric. Separately, at every dated point the difference of the exact rational law from −3x is below 4 × 10⁻¹⁹. The unit-strength example is retrospective. Under the published linearized slope convention the nominal 95% interval for λ is [−7.16, +6.43] × 10⁻⁷. This is a bound on an illustrative interaction. The 5D model supplies no preferred nonzero λ.

A microscopic selection criterion would calculate how the electron density at each nucleus and the nuclear magnetization respond to the field. Guéna et al. give the conventional leading response of this ratio as δ ln R ≈ −0.49 δ ln α + δ ln(g_Rb/g_Cs), from atomic structure and nuclear magnetic moments. The measured annual slope constrains one combination. Those conventional sensitivities and a single calibrated spectrum cannot select a pair or collective fifth-field interaction. [Guéna et al., atomic and nuclear sensitivities](https://arxiv.org/pdf/1205.4235)

### The same rule gives the mechanical work

For either isotope let E_F(x) denote its total local level energy under the specified rule. On a stationary edge the work supplied when transporting the prepared state from site 1 to site 2 is W_F = f₂ E_F(x₂) − f₁ E_F(x₁), with f the redshift relative to a common stationary reference. Work is reversible and telescopes. For the pair law substitute C_i + A_i[N_i a(x)+b(x)k_F]. For a total-spin power n the additional work over the baseline is λ A_i k_Fⁿ(f₂x₂−f₁x₁). The excited-minus-ground work equals f₂ D_i(x₂)−f₁ D_i(x₁) exactly. Rescaling the stationary reference scales all reference energies together. A static comparison of a given species uses the same inertial energy E_F/c² in any conversion to acceleration.

For the cubic on each *pair*, T³ = −3/32 + (7/16)T, giving the additional work coefficient A_i[−3N_i/32 + 7k_F/16]. The coefficient for the total-spin cubic is A_i k_F³. The numerical tables give both divided by the reference gap. They require no adjustable independent mass function in these examples. The unknown constant part C_i enters the baseline work. Adding a new field-dependent identity to the Hamiltonian would change these mechanical predictions while preserving every measured clock ratio. The fountain campaign did not weigh either state. A null ratio alone cannot establish universal free fall.

## What the fountains measured

Guéna et al. fitted the fractional frequency ratio to a cosine with positive phase at the 3 January 2010 perihelion (MJD 55199). Their positive potential is U = GM☉/r, and the input semiamplitude is ΔU/c² ≈ 1.65 × 10⁻¹⁰. The experiment spans about 14 years. Its published annual semiamplitude is **(+0.18 ± 1.71) × 10⁻¹⁶**. Their corresponding differential logarithmic slope is **(+0.11 ± 1.04) × 10⁻⁶**. These are two expressions of the same measurement. The published phase, sign and uncertainty give a nominal 95% amplitude interval of [−3.1716, +3.5316] × 10⁻¹⁶. The illustrative λ = 1 total-spin cubic exceeds the larger absolute endpoint by about 1.4 million in magnitude. This is a ratio to a bound. [Guéna et al., Fig. 3 and Eq. 4](https://arxiv.org/pdf/1205.4235)

| Reanalysis of Fig. 3 | Annual semiamplitude, 10⁻¹⁶ |
| --- | ---: |
| Fixed-phase cosine with intercept, 24 points | +0.21 ± 1.71 |
| Dated Earth–Sun potential with intercept, 24 points | +0.18 ± 1.69 |
| Include a linear drift | +0.70 ± 1.74 |
| Omit all nine points dated in 2010 | −4.92 ± 4.07 |

The extractor reads 24 square centers and the endpoints of their error bars from the original EPS, including an early error bar clipped by the visible frame. The axes are calibrated in days and fractional ratio using labeled ticks. The published result is primary. The reanalysis models the plotted centers as measurements at instantaneous approximate dates with independent total errors. The paper describes averaging windows of typically one month for Fig. 3. Individual observation times, exposure windows and the full cross-date systematic covariance are unavailable from this figure. Mark coordinates and bar lengths are quantized in the drawing. At the fixed phase the fit has χ² = 8.27 for 22 degrees of freedom. We retain the quoted absolute errors. The 2010 omission shows how much that year's coverage contributes. All fits reuse the same campaign.

The second fit uses geometric Earth–Sun ranges at the approximate plotted epochs and the project’s solar GM. Its template is (U/c²−U_*/c²)/(1.65 × 10⁻¹⁰). This tests the influence of orbital shape on the comparison. The primary measured quantities are the fountain comparisons. The ranges supply the astronomical input. [Original figure archive](https://arxiv.org/src/1205.4235v2) · [Horizons API](https://ssd-api.jpl.nasa.gov/doc/horizons.html)

## Data and reproduction

[Digitized observations](fountain_points.csv) give date offset from MJD 55199, fractional ratio offset and one total error in 10⁻¹⁵. [Published numbers](published.csv) give the original signed result and units. [Dated distances](earth_sun.csv) supply the matching geometric ranges in au. [Regression table](fits.csv) includes both annual templates, drift, quadrature and all year omissions. [Waveform](waveform.csv) gives the offset-subtracted observed points, fitted signals and unit-strength total-spin cubic. [Constraints](constraints.csv) use the published uncertainties. [Collective spin and work table](spin_response.csv) and [pair and collective cubic work](pair_work.csv) give exact rational coefficients. [Fountain figure](fountain.svg) uses the data in these tables.

From the project root or extracted release root:

```sh
python3 -m clocks.rb_cs_hyperfine.analysis --output build/rb-cs/results
cmp build/rb-cs/results/fits.csv clocks/rb_cs_hyperfine/fits.csv
python3 -m clocks.rb_cs_hyperfine.draw
typst compile --root . clocks/rb_cs_hyperfine/paper.typ build/rb-cs/paper.pdf
```

The offline theory and fits use Python's standard library and project modules. The optional figure requires Matplotlib. The numerical checks use exact rational arithmetic. Regression templates use the project's finite cosine enclosure with per-date cosine error below 10⁻¹⁴ and a solar template rounded at 10⁻¹⁴. Integer square roots enclose standard errors. The spin verification also applies the cubic pair interaction on all 16 and 256 product-basis components of the two clock eigenvectors. Numerical rounding bounds condition on the stated physical and statistical inputs.

To recover the inputs independently:

```sh
mkdir -p build/rb-cs
curl -fL https://arxiv.org/src/1205.4235v2 -o build/rb-cs/source.tar
tar -xOf build/rb-cs/source.tar Fig3.eps > build/rb-cs/Fig3.eps
python3 -m clocks.rb_cs_hyperfine.extract build/rb-cs/Fig3.eps build/rb-cs/check
python3 -m clocks.rb_cs_hyperfine.ephemeris --output build/rb-cs/check
cmp build/rb-cs/check/fountain_points.csv clocks/rb_cs_hyperfine/fountain_points.csv
cmp build/rb-cs/check/earth_sun.csv clocks/rb_cs_hyperfine/earth_sun.csv
```

The extractor checks the original EPS SHA-256, `2d99ac3700a16b80cc059b71ff48a2468031610ff51ad6d5bc61d2f8df2bb794`, and reads drawing commands as text. The release includes project-generated numeric derivatives and the instructions to reacquire the source.
