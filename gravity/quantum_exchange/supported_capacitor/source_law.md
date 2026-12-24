# What one calibrated work port fixes

Use a clock at rest with the apparatus to mark both ends of the interval. The coordinates are the membrane displacement relative to its support x, its conjugate momentum p, and the charges and conjugate fluxes (qᵢ, φᵢ) of a gate and a weakly probed microwave mode, i = g,r. The support can recoil. If x = yₘ − yₛ, the reduced mass is μ = mₘmₛ/(mₘ+mₛ). The center of mass adds P²/(2M), independently conserved in the isolated model. Work at fixed P and fixed material inventories. The uniqueness result below concerns internal energy differences in this sector.

## Close the device, supply and switch

Let aᵢ(x) = 1/Cᵢ(x). The device has internal energy

    H_D = p²/(2μ) + U(x) + Σ [φᵢ²/(2Lᵢ) + aᵢ(x)qᵢ²/2].

A finite reservoir has energy H_b = (Q₀ − A(s)q_g)²/(2C_b), fixed charge parameter Q₀ and voltage V_b = (Q₀ − A(s)q_g)/C_b. A reversible variable transformer with ratio A(s) has a moving control coordinate s and mechanical energy H_s = pₛ²/(2I) + W(s). Its gate voltage is u = A V_b. This gives an explicit closed Hamiltonian H_D + H_s + H_b. It idealizes the switch as a lossless coupling, and resolves one relative elastic displacement. Radiation, dissipative electronics, package flexure and distributed fields would require additional degrees of freedom.

The charge current is iᵢ = φᵢ/Lᵢ and the capacitor voltage vᵢ = aᵢqᵢ. The force toward gap closure is Fᵢ = −aᵢ′qᵢ²/2 = Cᵢ′vᵢ²/2. The support feels the opposite force. Their combined electric power is Fᵢ(ẏₘ−ẏₛ). Hamilton's equations give

    Ė_Cᵢ = vᵢ iᵢ − Fᵢ ẋ,     Ė_Lᵢ = (uᵢ−vᵢ)iᵢ,     Ė_mech = Σ Fᵢ ẋ,
    Ḣ_D = u i_g,               Ḣ_s = V_b A′ q_g ṡ,      Ḣ_b = −Ḣ_D−Ḣ_s,

where u_g = u and u_r = 0. A cut enclosing the gate inductance and a fraction β of its capacitance gains u i_g − (1−β)v_g i_g − βF_g ẋ. Putting the rest of the apparatus on the other side gives the opposite signed work for every β. This includes motion of the control while the gate carries charge. At imposed static voltage, eliminate q by minimizing aq²/2 − Vq. The resulting mechanical potential is U − CV²/2. The supply delivers the other part of the work.

### A finite event

For A(s) = s use arithmetic endpoint means (a bar) and secant derivatives [a] = Δa/Δx, with the usual derivative at zero displacement. The product identity gives ΔE_C = v̄ Δq − F̄ Δx exactly with v̄ = ā q̄ and F̄ = −[a] overline(q²)/2. Here v̄ and F̄ denote discrete work coefficients. For the reservoir the identity is ΔH_b = −V̄_b(s̄ Δq_g + q̄_g Δs). Use displacement increments h times the mean velocities and momentum increments h times these discrete forces, including the secants of U and W. Summing the component changes cancels each internal work term. This argument applies to each solution of the implicit step. It gives an energy identity without a general existence or stability claim at large h.

The exact example at h = 1/3 gives device work −245375/8128512, switch work +264250/8128512 and reservoir change −18875/8128512 in consistent example energy units. The sum is zero. The code reconstructs both endpoint momenta from the chosen coordinate increments and their force impulses. Separate checks move three cuts and vary the sign of the switch velocity. [Exact calculation](source.py) · [Rational results](results/source.json)

## Compare two gravitational assumptions

**Boundary agreement.** Let S denote the integrated weak source in energy units. At fixed total rest inventory, both S₁ = S_rest + H_internal and S₂ = S_rest + 2 H_internal are additive under all the cuts above and conserved in the closed apparatus. Their active gravitational mass increments for two stationary compact preparations differing by ΔH are ΔH/c² and 2ΔH/c² under the project's weak monopole interpretation. Redistributing energy inside a single closed preparation leaves each total fixed. With reciprocal coupling add ΦS/c² to the Hamiltonian to first order in a prescribed slowly varying potential. Raising a preparation then tests a passive work difference. At the reference Φ = 0 all the force, current and frequency data in the membrane experiment are identical for both laws. Other gravitational or inertial measurements and universal metric coupling supply additional physics. The earlier isolated linear pair permits even a difference in sign for an internal contrast. [Earlier counterexample](../coupler/README.md) · [Conditions for using the stationary source](../source_constraints.md)

**Calibrated work at one gate.** Assume an intrinsic differentiable device source S_D depending only on the six internal canonical coordinates, conservation and composition when joined to the supply, and a calibrated incoming source b per delivered joule, with no extra source carried by the connector. The supplied voltage can be varied over an interval at the *same* device state. In the finite reservoir model, prepare the switch instantaneously at rest at nonzero ratio and vary Q₀ between preparations. Its instantaneous mechanical work vanishes. The calibrated flux imposes dS_D/dτ = b u i_g for every state and terminal voltage. Calibration means independent information about gravitational source per joule. A voltmeter supplies the electrical units only.

Write D = S_D − bH_D. Its derivative satisfies {D,H_D} + u D_φg = 0. Vary u to obtain D_φg = 0. The coefficient of φ_g then gives D_qg = 0. The coefficient of q_g² gives a_g′ D_p = 0. Assume the gate capacitance responds throughout an open connected displacement range. Thus D_p = 0, and varying p gives D_x = 0. Only the microwave variables remain, satisfying

    (φ_r/L_r) D_qr − a_r(x) q_r D_φr = 0.

Evaluate at two displacements with different a_r. Subtraction forces D_φr = 0 at q_r ≠ 0. The first equation then forces D_qr = 0 at φ_r ≠ 0. Continuity extends the result to both axes. On this state space,

    S_D = constant + b H_D.

This is a common slope for electrical, elastic, kinetic and microwave energy, including the undriven mode. No quadratic source ansatz or independent calibration for the second port was used. Requiring the flux law for a consistent family of arbitrarily short finite steps also gives this derivative condition. A single fixed-duration transition or one bias sweep supplies a weaker premise. The normalization b, frozen material labels and a possible independent center-of-mass response lie outside the result. Choosing b = 1 imports ordinary gravitational normalization.

If C_r is constant the microwave energy H_r is independently conserved and S_D = bH_D + λH_r obeys the same measured gate flux for any λ. Even with a moving plate, a model that averages away the microwave phase and uses H_r = ω(x)I has a conserved action I when its conjugate angle is cyclic. In that approximate model an extra λI (λ in frequency units) is again possible. The uniqueness proof uses the full, unaveraged equations on arbitrary preparations. A mechanical tuning curve cannot establish that strong source law.

**Spatial distribution.** At fixed sites −ℓ, 0 and ℓ, add source energies ηE_C(½,−1,½). They have zero total and zero first moment. Opposite compensating currents through the two internal cuts can carry their changes. In a reciprocal potential Φ(z) = Φ₀ + gz + Γz²/2 their extra weak energy is ηE_C Γℓ²/(2c²). Uniform potential and uniform acceleration both cancel. Thus even a calibrated total leaves tidal response open. This static weak-field example supplies neither a relativistic stress tensor nor a microscopic law for the spatial source. [Symmetric capacitor and central-clock calculation](../tidal_coupler/README.md)

A smooth invertible change of device coordinates maps both candidate sources and all their zero-field predictions one-to-one. It cannot choose between b = 1 and b = 2. A measured event that distinguishes the candidates, or a physical principle relating the source to another calibrated sector, can do that. Which coordinates suffice to predict an electrical or mechanical observation is a different, experimentally accessible question. [Tests of the state variables](variables.md)
