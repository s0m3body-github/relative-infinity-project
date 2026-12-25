# What would earn a change of physical theory?

**Research judgement and analytical candidates, 25 December 2026 UTC.** [The author's account](../../../foundations/five_dimensional_model/five_dimensional_process_model.md) · [Earlier contrary evidence](physics.md) · [What intervention buys](intervention.md)

## A smaller starting point

Take the operational question as primary. Specify the state of a region, the exchange with neighbours, the permitted preparation and intervention, the event the receiver records and the uncertainty on its reading. Two descriptions are equivalent on this domain if, for every allowed experiment with consistently matched initial data, they give the same possible records, or the same distributions for a probabilistic model. Overlapping error boxes at one tolerance are weaker evidence. A failed search over a finite experiment list cannot prove equivalence.

The vector study identifies a real coefficient **within a chosen equation** and a hidden state of that equation. A different equation with the same input–output map would survive it. A common positive multiplier on the entire autonomous evolution, including preparation controls and detectors, disappears on using any monotone local event counter. That symmetry also explains why using an external time schedule that does not share the multiplier changes the experiment. Keep computational capacity and gravitational potential as candidate state variables until an independently calibrated dimensionless reading requires more. Retain the five-dimensional proposal in the record. There is no empirical basis here for calling the wave law a replacement theory of gravity.

## One explicit model of local competition

This is a candidate for a controlled device. It is an assumption about the structure of the phase generator. It does not derive a property of ytterbium from its spectrum.

Consider two identical local contacts, each either available ($a_i=1$) or occupied ($a_i=0$). A counted pump event at a free contact occupies it. An occupied contact rejects another attempt. The occupied state relaxes at rate $\tau^{-1}$ into a local reservoir. Use independent Poisson attempts at rate $r(t)$ per contact, independent decay and initially independent contacts. The drive supplies the stored excitation energy, returned or dissipated at recovery. Availability is replenished locally. It is neither transported nor a conserved global currency. The occupied probability obeys
$$
\dot q=r(1-q)-q/\tau,\qquad q_{\rm steady}=\frac{r\tau}{1+r\tau},\qquad q_{\rm dark}(t)=q_0 e^{-t/\tau}.
$$
The capacity saturates continuously. There is no sharp onset in this model. Calibrate $r$ by counted attempts on a known free contact and $\tau$ by the survival curve after switching off, independently of any frequency fit.

A three-level phase memory has one reference level of zero energy. The first excited state requires both paths available in series, the second just the first path. Define its Hamiltonian for one recorded contact history by
$$
H/h_{\rm P}=\nu_A a_1 a_2 |A\rangle\langle A|+\nu_B a_1 |B\rangle\langle B| .
$$
Here $h_{\rm P}$ is Planck's constant. The integer contact requirements are a specification of the device. Switching this Hamiltonian requires work from the controller. Counting a discarded photon as a missing phase step would require separate evidence. All other transition phases must be differences of these same level phases. This respects the [project's cycle and positivity checks](../../../clocks/state_phases/README.md).

For mean **unwrapped phase increments** at fixed occupation the rates in units of their unloaded values are $(1-q)^2$ and $1-q$. The normalized ratio is $1-q$ when the denominator is nonzero. Its weak-load log shift is $-q+O(q^2)$, with sensitivities 2 and 1 fixed by the topology. A control with both levels using one common contact gives ratio one at every load with a nonzero count. Shared fluctuations change the prediction to $\langle a_1 a_2\rangle/\langle a_1\rangle$ and must be measured independently.

A dark window from $d$ to $d+L$ after the pump gives
$$
I_k=q_0^k\frac{\tau}{k}e^{-kd/\tau}(1-e^{-kL/\tau}),\qquad
\frac{\langle\Delta\phi_A\rangle/\nu_A}{\langle\Delta\phi_B\rangle/\nu_B}-1
=\frac{-I_1+I_2}{L-I_1}.
$$
The shift is negative for partial occupation, vanishes on recovery and reverses the relative ordering when the contact assignments are exchanged. This is a ratio of means over matched windows. For a Ramsey instrument the ensemble coherence instead involves the **mean of the exponential**. For a column probability generator $K$ on the four contact configurations and a diagonal matrix $G_i$ of the corresponding availability products, free evolution gives
$$
C_i(L)={\bf1}^{\mathsf T}\exp[(K-2\pi i\nu_i G_i)L]P(d).
$$
A short interval of length $dt$ multiplies the conditional phase by $1-2\pi i\nu_i G_i dt$ and transfers the contact probabilities by $1+K dt$ to first order. This proves the expression for a constant generator. Measure both its phase and visibility. Inferring optical shifts directly from mean counts can fail.

**Decision.** First test a programmable phase memory against independently counted contact records, dark delays and the shared-contact control. Predict the delay dependence before seeing those data. Conventional switched Hamiltonian dynamics predicts the same signal. This would test the implementation and statistics. It cannot establish a new fundamental resource. For an atomic comparison first identify the physical contact, spectral projectors, pump, recovery and relaxation energy from separate atomic data. There is no supplied mapping from optical transition names to the integer counts. The [single-ion comparison](https://arxiv.org/abs/2301.03433) shows a relevant readout. The [existing drive records](../../../clocks/process_rates/README.md) already give a conventional response in one channel. Keep ordinary light shifts, magnetic fields, heating, servo response, population loss and correlated phase noise as controls. Defer equipment purchases.

## Which field must carry the missing reaction?

An analytical consistency check is available using the [existing dynamical scalar](../reciprocal_geometry.md) at zero imposed background. Let $z=(u,v)$, $\Sigma=\operatorname{diag}(I,-I)$, $S=2\operatorname{Re}(u^\dagger v)$ and $V=e^\phi S+V_4(z)$, where $V_4$ is the homogeneous quartic interaction of the chosen matter model. In the active example it is $-\|u\|^2\|v\|^2-\lambda J_2^2/2$. Replacing the earlier species interaction by this quartic is a **conditional extension**. The blind tests used a prescribed mass. The following identity is a paper check only.

Take $z_t=-\Sigma z_x-i\partial_{z^\dagger}V$ and
$$
\phi_{tt}-c_s^2\phi_{xx}+\Omega^2\phi=-g e^\phi S,\qquad g>0.
$$
Write $K_z=\operatorname{Im}(z^\dagger\Sigma z_x)$. The local densities and fluxes are

| Account | Density | Flux |
|---|---|---|
| Matter energy | $K_z+V$ | $-\operatorname{Im}(z^\dagger\Sigma z_t)$ |
| Field energy | $(\phi_t^2+c_s^2\phi_x^2+\Omega^2\phi^2)/(2g)$ | $-c_s^2\phi_t\phi_x/g$ |
| Matter momentum | $\operatorname{Im}(z^\dagger z_x)$ | $K_z+V_4$ |
| Field momentum | $-\phi_t\phi_x/g$ | $(\phi_t^2+c_s^2\phi_x^2-\Omega^2\phi^2)/(2g)$ |

Differentiate the kinetic term and integrate the spatial derivative by parts locally. The matter energy source is $e^\phi S\phi_t$. For momentum, differentiating $\operatorname{Im}(z^\dagger z_x)$ gives $\partial_x\operatorname{Im}(z^\dagger z_t)+2\operatorname{Im}(z_t^\dagger z_x)$. The last term is $\partial_x V-e^\phi S\phi_x$. Homogeneity gives $-\operatorname{Im}(z^\dagger z_t)-V=K_z+V_4$. The scalar equation times $\phi_t/g$ and $-\phi_x/g$ supplies the opposite energy and momentum sources. Total charges are conserved on a periodic interval or with vanishing boundary flux. A prescribed source, pulse, moving cut or support must carry the corresponding work or traction. These identities cannot close a different numerical experiment by assumption.

The same local interaction controls the phase at a receiver, the force density $-e^\phi S\phi_x$, material characteristics at speeds $\pm1$ and the scalar transport at $\pm c_s$. A characteristic speed is a front speed. Pulse delay depends on the state and dispersion. In a stationary conservative system use one energy reference and require $F_e-F_g=-h_{\rm P}\partial_x\nu$ including support work. In a driven memory account separately for switching work. The action above supplies no new three-dimensional light-bending or binary-radiation prediction. Keep the failed [scalar-only binary calculation](physics.md#3-use-a-binary-as-a-test-of-what-the-field-must-carry) and the [pulsar constraints](https://arxiv.org/abs/1205.1450). No normalization is free to repair a measured decay after static calibration.

## Decision on replacement

Retain a candidate only if it preserves existing calibrated successes, quantifies failures on the same measurements, and predicts a new signed observable from independent inputs with an uncertainty small enough to discriminate it from the calibrated standard. A more economical equivalent formulation can also earn use as a computational representation if it demonstrates a resource saving at matched accuracy. Neither route currently establishes additional physical dimensions. A failure of this scalar or this contact architecture rules out that specification only.
