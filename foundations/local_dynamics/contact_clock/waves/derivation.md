# From moving matter to one returning phase

## A specified source, boundary and clock

Prepare a thin, locally uniform sheet in the plane z = 0. Its particle rest mass per unit area in the apparatus chart is Σ. At each source element counterstreams move in pairs with speed b = 3/5 in units of c. Their Lorentz factor is γᵦ = 5/4. The element has eight equally weighted pairs. Four pairs travel on each of two perpendicular axes in the quiet control. At its scheduled local event it changes the counts to (6,2) for time T, then (2,6) for T, then returns to (4,4). Opposite particles can scatter elastically through a right angle. Every switch preserves their total four-momentum. In the sheet interior the only changing stress entries are δTˣˣ = −δTʸʸ. Their divergence vanishes for transverse homogeneity, including at the switch times. The stationary mass, trace and current have identical controls.

Use freely falling test mirrors with initially zero relative velocity and equal empty radar length L = cT. The arms lie at z = 3L parallel to the sheet. No independent incoming shear is supplied, and the port starts quiet. Use continuous light and compare the emission phases of the two returning beams at the same beam-splitter event t = 5T. In the empty apparatus both beams passed the splitter on launch at t = 3T, the arrival of the wave front. Choose the positive signed phase as returning arm 2 minus returning arm 1, equal to ω₀ times the excess round-trip delay of arm 1. The laser clock uses its empty angular frequency ω₀. The quiet apparatus gives zero differential phase. The empty calibration fixes T and ω₀. Subtraction uses the same steady mass in both runs. Its perturbation of an already first-order shear reading enters only at second order in G. The real LIGO instruments have arm cavities, suspension and calibrated readout. The freely falling, single-reflection apparatus defines a mathematical experiment. [LIGO calibration and public strain](https://dcc.ligo.org/LIGO-P1700349/public)

The driven region need only cover a disk of radius 6L. The largest affected footprint on the sheet during this gate has radius at most L + √[(3L + 2L)² − (3L)²] = 5L from the axis. Prepare the transversely uniform sheet over the relevant history, with exterior supplies or stresses completing its edge. Edge changes cannot reach either beam in time. Hold the initial quiet apparatus fixed under the subtraction. This is a finite causal patch of a resolved surface density. The eight pairs specify occupation fractions per resolved source element. A microscopic crystal of isolated point scatterers would need its own transverse density error and support model.

## What the material clock fixes

The earlier two-ended material calibration gives the proper-time pair work F(w) = 2w² − 1 at fixed timelike velocity, with w = Uₛ·Uₚ in the empty radar geometry. It assumes dependence on the relative velocity alone. Divide each source contribution by γᵦ for its proper-time measure. Write q = (Nₓ − Nᵧ)/(Nₓ + Nᵧ). For any transverse unit direction n and any timelike probe speed p greater than zero, summing over the four streams and subtracting the quiet state gives

$$
\frac{\delta\langle F/\gamma_b\rangle}{\gamma_p^2 p^2}
   =\gamma_b b^2 q\,(n_x^2-n_y^2),\qquad
\frac{\Pi}{\Sigma c^2}=\frac{\gamma_b b^2}{2}q .
$$

Here Π is the coefficient of the sheet stress in δTˣˣ = Πδ(z) = −δTʸʸ. Its positive switch value is Π₀ = 9Σc²/80. The scalar term and the term odd in velocity cancel. A coupling that reads only each endpoint’s speed in an external physical rest frame gives zero in this preparation. A common quadratic action for timelike matter and the characteristic of coherent light fixes the optical coefficient from finite timelike queries. An independently coupled photon would require a new measurement. Rotating the source by angle α rotates its two transverse coefficients by 2α. [Two endpoint laws](../recoil/derivation.md#two-moving-ends) · [Exact evaluation at finite speed](emission.py)

## What carries the disturbance

Make a specific propagation assumption. Add the source contributions with a prompt isotropic light-cone kernel normalized on a stationary mass by G/r. Use the retarded solution with quiet incoming boundary. For conserved stress, the bilinear material weight on unit four-velocities is the contraction of 2T:S − tr(T)tr(S) on the two endpoint stresses. In signature +−−− define the weak metric by g = η − H. Variation of a probe action gives +mc²HμνUμUν/2 per unit of proper time. The specified exchange then gives

$$
 H_{\mu\nu}(t,\mathbf x)=\frac{4G}{c^4}\int
 \frac{[T_{\mu\nu}-\tfrac12\eta_{\mu\nu}\,\mathrm{tr}(T)](t-R/c,\mathbf y)}R\,d^3y .
$$

On this source the changed trace, time and longitudinal terms vanish. Integrating a retarded annulus uses ρ dρ/R = dR. The result on either side of the sheet is

$$
 H_{xx}=-H_{yy}=h(z,t)=\frac{8\pi G}{c^3}
              \int^{t-|z|/c}\!\Pi(s)\,ds .
$$

The same kernel occurs in weak GR. The timelike work and stationary experiments fix the directional coupling under their assumptions. They leave the continuation from steady coasting to a time-dependent source open. The earlier conservative pair action used both roots of the null separation. Choosing a causal field and an incoming boundary is additional physics. [Earlier conservative pair calculation](../recoil/derivation.md#two-moving-ends) · [Friedman and Uryū](https://arxiv.org/abs/gr-qc/0510002)

In this transverse sector the action per area has bulk density c²(ḣ² − c²h′²)/(32πG) and sheet term Πh. It reproduces both the wave equation and the jump across the source. Its outgoing energy flux per side has magnitude c³ḣ²/(16πG). Both outward fluxes add to the source work rate Πḣ and carry opposite normal momenta. Between planes spaced cΔt the outgoing strain rate moves exactly one plane per step. The energy emitted in each step equals the change stored in the cells plus the energy leaving through the open end. Cutting and joining any face transmits that same characteristic. The eight-pair temporal switch is exact for every integer number of steps per T. This plane reduction has one sourced polarization. A rotated preparation supplies the second. The calculation specifies the source schedule. A dynamical support paying the radiated work and a general nonlinear matter–field update remain open. [Finite cuts and stored energy](emission.py)

## What the clock reads

Write s = (t − 3T)/T and d = nₓ² − nᵧ². A freely falling clock at rest has unperturbed proper rate in the transverse chart at this order. The null travel time has a fractional perturbation hₙₙ/2 along either leg. The differential fractional delay of two orthogonal arms is d times the mean of h on 0 ≤ s ≤ 2. Thus the phase is 2ω₀T times this differential fractional delay. For the switch the field rises and falls linearly. Its mean is A₀ = 4πGΠ₀T/c³. The aligned, below-45° and above-45° arms give Δφ/(2ω₀TA₀) = 1, +239/28561 and −239/28561. The latter two have first arm (120,119)/169 and (119,120)/169. The code’s dimensional coefficient multiplies 8πGΣT/c in the fractional delay and equals 9d/160.

A second source uses q(s) = f′(s)/4 where f(s) = 140(s/2)³(1−s/2)³ on the two-time gate and zero outside. This preparation deliberately reproduces the earlier prescribed polynomial wave. Its mean is the same A₀. Writing z = s − 1 gives q = −105z(1 − z²)²/32, with maximum magnitude 21/(10√5) < 1 and maximum slope 105/32. If each T has N equal time bins and M pairs per bin, choose the nearest integer to M(1 + q)/2 at the midpoint. The contrast error is at most 105/(64N) + 1/M. Integration over the two-arm gate bounds the normalized phase error by

$$
 |d|\,(|r|+1-r^2)\left(\frac{105}{16N}+\frac4M\right).
$$

This holds at every finer time and population resolution in the same resolved sheet. At N = 80 and M = 128 it already certifies the sign for the two listed ports, including very small nonzero d. The bound shrinks with |d| because the discretization preserves the fixed source axes. An error in the actual instrument angle has a different effect. Light travel and mirror motion also reproduce the reading in a chart with moving mirrors. Integration by parts gives mean(h) = h(1) + [∫₁²(2−s)h′ ds − ∫₀¹s h′ ds]/2. The two terms describe the endpoint and light-path contributions in that chart. [Two-coordinate benchmark](../../../../gravity/vacuum_wave/interferometer.py) · [Calculated phase and error records](results/apparatus.json)

## One physical return

Compare two physical rules at the same marked material transmission port upstream of the free detector region. Prescribe exactly the same incident strain rate x and incident control boundary, empty round-trip time and quiet initial state. One rule passes the incident shear directly. The second permits one local scattering event and one internal characteristic returning after time T. For every time t write

$$
 y(t)=r x(t)+k m(t),\qquad m(t+T)=k x(t)-r m(t),\qquad r^2+k^2=1 .
$$

The two real channels form a symmetric orthogonal scattering matrix. The identity x² + m² = y² + m(t+T)² gives positive stored energy proportional to ∫ₜᵗ⁺ᵀ m(s)² ds and conservation of incident minus transmitted flux. Realize the relation on each directed traveling wave, with its time reverse available at the other port. At constant input and |r| < 1, m = kx/(1+r) gives y = x. Changing the number of cells representing the path preserves its physical time T. Empty calibration never drives this port.

Take the passive port r = −3/5, k = 4/5 and the prompt port r = 1, k = 0. In the two-time gate only one return contributes. The output strain is r h(s) + (1−r²)h(s−1), with h zero before launch. Both benchmark strains are symmetric about s = 1, so the ratio of output to input means is r + (1−r²)/2 = −7/25. With a continuous laser also read the same returning beams at s = 1. Their paths span −1 ≤ s ≤ 1 and the first half lies in the quiet interval. The early prompt reading is d/2 in the full-gate normalization. The stored-port early reading is rd/2. Their ratio gives r. Fix the downstream strain independently and both calculations of the optical readout agree. An upstream drive and an early and late readout can identify the transmission. A time filter common to all astronomical detectors can be absorbed into the unknown wave reaching them. Measuring an absolute sign from a source thus requires an independent dynamic calibration of the source and path. [Local unitary step](port.py) · [Three-detector test](measurement.md)

## Six bits for one reading

For prompt propagation and fixed material axes all possible arm orientations require just C = ½∫₀²(2−s)q(s) ds. It lies in [−1,1]. Multiply C by d and by the fully sustained aligned response (8πG/c³)(Σc²γᵦb²/2)T to recover the differential fractional delay. The switch has C = 1/4. Store the index of the nearest centre of 64 equal bins of [−1,1], assigning endpoints to their containing bins. Every allowed orientation then has an error at most 1/64 in these units. Physical parameters, axes and empty apparatus calibration are side information. The code is the retained source record after processing, independent of how many cells evaluated the integral.

For the converse, throughout the gate let 32 equal opposite pairs occupy either axis, and take all 33 allowed east–west counts. Aligned responses are spaced by 1/16. One answer within 1/64 cannot serve two of them. There are only 32 five-bit words. Six bits are necessary and sufficient for this accuracy with a fixed maximum record length. This tolerance is a stated protocol choice. In the weak regime the same compression follows in GR. It gives no empirical evidence for a smallest cell or a finite universe.

With the delayed port the reading in those units is d[rC + (1−r²)E], where E = ½∫₀¹(1−s)q(s) ds. The quiet source and a source with q = 1/4 then −3/4 have the same prompt reading, exactly zero. The delayed aligned readings are 0 and 1/25. A summary adequate for every orientation in one experiment can thus lose a physically measurable part of the record in a closely related experiment. [Exact code](budget.py) · [Computed witnesses](results/apparatus.json)
