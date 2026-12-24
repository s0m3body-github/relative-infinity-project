# From a measured assembly to the recorded force or phase

23 December 2026 · [Observations](README.md) · [Earlier local law](../derivation.md) · [Original protocol](protocol.md) · [Boundary check](boundary.md) · [Closer source](phase_protocol.md)

## Assumptions of the calculation

Use the laboratory rest frame, Cartesian distances in metres and the phase of a motor, a pendulum or the pulse sequence for time. Assume rigid mass distributions, linear response, slow motion and a settled field at each source position. The instruments measure alternating signals, so the static background cancels. Installation and removal are idealized as two settled states. A different experiment would be needed to test settling or incoming waves. These are three weak-field reductions of the same exchange rule. No extrapolation to a strong exterior, a microscopic source, self-force or orbital radiation is used.

A cubic cell receives mass from the surveyed body and exchanges a potential with neighbours. Use the same positive operator L and its first spatial moment as in the [release study](../instrument.md). With a unit impulse at the origin the dimensionless equation and force are

    L U = 4π δ
    Fᵢ(j) = −½ Σ c(d) dᵢ U(j + d).

Here c(d) are the coefficients of −L. Restore G times mass and a factor 1/h for the potential magnitude, 1/h² for acceleration. F is evaluated at the vector from the receiver to the source. Its sign points toward the source. For the atom phase the potential per unit test mass is negative. Multiplication by the rubidium mass and the duration followed by division by ℏ gives the phase in the [archive convention](../../../../../../foundations/five_dimensional_model/clock_and_fall/ring/phase.py).

For wave numbers kᵢ = (l + 1/2)π/n, with l running from 0 to n−1, write pᵢ = 4 sin²(kᵢ/2), Sᵢ = 1 − a pᵢ − b Σⱼ≠ᵢ pⱼ. Then

    λ = Σ pᵢ Sᵢ²
    Û = 4π/λ
    −Im F̂ᵢ = 4π sin(kᵢ) (Sᵢ² − 2a pᵢ Sᵢ − 2b Σⱼ≠ᵢ pⱼ Sⱼ)/λ.

The [field calculation](field.py) uses a cosine transform for the potential and a sine transform along the force component with two cosine transforms transverse to it. Reflection supplies all signs. The half-integer frequencies put alternating images at intervals 2nh. This is a finite-box solution. The small-grid tests apply the original finite shifts to check the source equation and differentiate the potential independently to reproduce the force. The numerical inverse uses no continuum force values.

Both ends of every pair use the same positive normalized cardinal spline. To evaluate the attraction of two finite distributions, assign the first distribution to nodes, convolve with the discrete field and read the result at samples of the second distribution by the adjoint interpolation. The odd kernel changes sign when the ends exchange places. Changing the grid origin or turning the grid relative to the apparatus probes spurious dependence on the mesh. The density assignment weights are positive. Interpolation of a **boundary correction** is a separate numerical operation with signed coefficients.

## Boundary control

Shrinking the pitch at a fixed number of cells brings the images closer. The [first run](laboratory_results.json) retains all 160, 224 and 288 cell half-widths. A linear image force produces no second or third harmonic of the balanced rotor, and a constant gradient does not enter the alternating pendulum reading. This motivated the original inverse-fifth-power extrapolation. Its agreement with a measurement cannot establish its accuracy.

For the [second run](isolated_results.json), let Kₙ be the component of interest at unit pitch and D = Kₙ − Kₙ/₂. Compute

    Kₙ(j) + Σₗ₌₁…ₘ 2^(−p l) D(j/2ˡ),

with p = 2 for the force and p = 1 for the potential. Each summand estimates the change from doubling the current physical box using two calculations at a common, coarser pitch. The [implementation](boundary.py) interpolates only the smooth difference. For the scalar add 2^(−m) D(0) for the constant part of the remaining geometric series. The odd force has zero constant. This is an approximation to free space, since the pitch also changes in estimating the image effect. Testing other box sizes, interpolation orders, orientations, origins and quadratures supplies sensitivity information. The tests give no rigorous enclosure of the infinite-domain solution.

## What each instrument reads

**Hanford.** Use Gauss–Legendre volume nodes for a tungsten cylinder and a mirror with two flats. The rotor centre and axes come from the [published survey transcription](../../../../../../gravity/rotating_source/data/survey.csv). At each shaft angle, accumulate the X component. The h-th harmonic coefficient of one weight is multiplied by the number of weights on its ring if their count divides h and is zero otherwise. The pair contributes at twice the shaft rate and the triple at three times. Fourfold and sixfold holes cancel exactly at both. A different angle origin changes the complex phase, leaving the measured peak unchanged. The reported sine and cosine use the calculation's arbitrary zero. Summing the moments of the forces on both bodies about the same physical origin diagnoses angular error. The net internal torque of an isolated central interaction vanishes pairwise. The motor and suspension are external.

Use the [nine 2019 forces](../../../../../../gravity/rotating_source/data/forces.csv), with the original suspension and torque corrections. For each of the [eight later differences](../../../../../../gravity/rotating_source/data/arm_differences.csv) let P be the measured Y optical response, A the computed X gravitational peak, and A₀ the published normalization. Predict P(1 − A/A₀). The conservative lower bound on the residual standard deviation is the quoted difference error less |1 − A/A₀| times the maximum optical error. Apply twice this bound to the absolute residual. The [independent calculation](../../../../../../gravity/rotating_source/model.py) bounds the Newtonian amplitude by a degree-14 expansion including its tail at each test geometry. Keeping A₀ fixed is essential because it was used to report the data. A change to the actual geometry affects both physical calculations. The old zero-offset reference is the published nominal one. Do not count the two campaigns or the two harmonics as statistically independent calibrations of G.

**Maryland.** The [pendulum path](pendulum.py) uses the surveyed pivot, arm and turning angle with the measured baseline. The quadrature variable v obeys sin(θ/2) = sin(θₘ/2) cos v. Weight time by [1 − sin²(θₘ/2) cos²v]⁻¹ᐟ² and project onto √2 times the cosine of the elapsed phase. Evaluate the field at both ends of each axis, subtract along the axis, divide by the baseline and sum the three cyclic orientations. This is the signal before removing the finite-baseline response. Use the authors' stable channels, gyro correction and complete two-error allowance. Their corrected residual is a second reduction of the same data. The six finite positions matter even if a proof mass is represented by its centre.

The printed diameter is tested against ordinary material densities. For outer radius R and wall t use (4π/3)[ρₚᵦ(R−t)³ + ρₐₗ(R³−(R−t)³)]. Inferring R assumes concentric layers with no cavity or additional load. The mass in the gravitational prediction is always the reported mass. The small eccentricity, detailed mounts and full instrument transfer are outside the reconstruction. A finite cylindrical housing and a spherical volume are sensitivities. The measured baseline sets the location of their centres.

**Stanford.** Convolve the surveyed annular sector with the scalar solution. The beam passes through a narrow tube around the vertical axis. The [calculation](potential.py) stores a potential for the whole tube and reuses it at every arm sample. Far from the mass, double the pitch over successive overlapping tubes. Within each tube blend to the coarser one with a cubic weight across the last quarter of its axial span. Both maps use the same surveyed source and normalized assignment. Vary the overlap, box, time nodes and mass quadrature independently.

Use the old and corrected trajectories, with incoming drift and common output ports respectively. For each time sample difference the two arms and then the two clouds. Keep the narrow phases scaled by 13. For the deflection-subtracted datum subtract within each measured run before pooling. Propagate the same 5 mm placement by differentiating the calculated phase in the vertical and transverse directions. Retain the published bands and the independent full-body placement errors as controls. The common-position diagnostic uses the same two nuisance coordinates across height settings and excludes the derived fourth channel to avoid double counting. The [earlier bounded placement test](../../../../../../foundations/five_dimensional_model/clock_and_fall/ring/timing/README.md) is a separate criterion. No independent detection of a minimum source size follows from these calculations.
