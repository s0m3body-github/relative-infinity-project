# Dispersion, refinement and the motion of the support

**Protocol fixed before launching the three field studies on 15 December 2026.** The [original score](results.md) remains 59/96, with 37 adverse cases. These are numerical studies in the same quiet periodic cube of side 8 through time 4. Use the same signed electric and clock readings, positions, units, initial conditions, receiver interpolation, linearization and impulse. The [separate receiver study](instruments.md) changes the observation model. None of these simulations adds an empirical test of gravity.

## Which questions the runs answer

| Study | Field solves | Automatic evaluations | Primary comparison |
|---|---:|---:|---|
| [Refinement](../../../../../rip_queue/studies/pulse-refinement.json) | 108 | 6 | Does the original nearest-neighbour update reach the threshold at 768³ for all 96 cells? |
| [Spatial update](../../../../../rip_queue/studies/pulse-spatial.json) | 384 | 13 | How much does changing dispersion help at fixed cell spacing, and which errors remain when the time step is halved? |
| [Moving support](../../../../../rip_queue/studies/pulse-support.json) | 320 | 21 | How does a second neutral displacement change the same clocks, motion and electric records through feedback? |

The [worker](modes.py) retains every signed sample and discrepancy, both alternative errors, early tails, displacement, integrated axial clock difference, work and invariant checks. The [reductions](campaign.py) require the exact panel and parameter sets. Preserve the [original](protocol.md) four accounting thresholds including the separate zero source and dipole checks for the extra displacement. Require every finest run to have all five maximum absolute errors strictly below 1% of their corresponding nonzero continuum peaks, and every panel to pass integrity. The verdict applies to the whole study. Read each numerical rule and time step separately. Speed identification and comparisons with instantaneous predictions are diagnostics. Bad scientific scores finish with a gap.

* **Refinement.** First compare 65 equally spaced signed samples in each of six original channels including the motion, with absolute tolerance 10⁻¹⁰. Use the 64³ and 512³ replays for all three preparations at both speeds with radius 0.5, power 6, frequency 7 and Courant factor 1/4. The 768³ panels cross the full original grid at both Courant factors. A second-order projection from the original worst 1.729% gives about 0.768% at 768³. This is a forecast.
* **Spatial update.** Both resolutions, 256³ and 512³, use the three original preparations, radii, powers, frequencies and speeds. The balanced rule uses Courant factors 1/2 and 1/4. The fourth-order spatial rule uses 1/4 and 1/8. Only 1/4 is common to all rules. The fourth-order rule is unstable at 1/2. For each finest comparison the old column uses the nearest 512³ case with the same physical parameters and Courant factor, except that 1/8 uses 1/4 as the prior. Count lost passes and recovered misses separately. Matching discretization errors between time and space can lower the observed error for one direction and raise it for another.
* **Moving support.** Use 256³ and 512³, fourth-order space, Courant factor 1/4, core frequencies 4 and 8, both original radii, powers and speeds. Match one rigid control with nine freely evolving support settings. For each flexible cell isolate the direct support contribution by deleting the secondary displacement from the continuum calculation with the recorded core history fixed. Also compare with the separately evolved rigid case, allowing both histories to change. The latter comparison uses 65 shared times divided by the full rigid peak. It is a sampled change, potentially below the maximum. The integral change uses the entire record. Keep the 256³ differences for the same settings to assess discretization.

## Local rule and reduced computation

For face spacing $h$, apply a staggered derivative using the nearest difference with coefficient $1+3d$ and the difference across three spacings with coefficient $-d$, both divided by $h$. Use its negative adjoint in the other direction. Apply the same derivative in the projection of the source, both curls, divergence and the scalar gradient pair. Use $d=0$ for the original, $1/32$ for partial compensation and $1/24$ for fourth-order spatial accuracy. A plane wave with component $k$ sees the real multiplier

$$
 K=\frac{2}{h}\sin(kh/2)[1+4d\sin^2(kh/2)] .
$$

The leading derivative error is proportional to $d-1/24$. Choosing 1/32 leaves one quarter of the original leading spatial term. The vacuum stability condition is $\sqrt 3(1+4d)\Delta t/h<1$ at light speed. The time update remains second order.

The Fourier basis only changes how the **same local update** is computed. Cosine transforms of the x faces and y,z nodes give the real polarization profile. The x derivative puts the scalar source in the sine basis. Pair positive and negative frequencies in each direction and retain the zero and Nyquist endpoints once. The normalized even face profile has zero x Nyquist coefficient. In the plane of x and the transverse wave vector let $X,Y$ be the electric coefficients and $-i H$ the orthogonal magnetic coefficient. With $K_\perp^2=K_y^2+K_z^2$ the magnetic kick uses $K_xY-K_\perp X$ and electric drift uses $(K_\perp H-P\dot q,-K_xH)$. The missing polarization is unforced and starts at rest. The mass source and clock field use imaginary coefficients $-i J$ and $-i S$. The scalar kick uses $Jq-|K|^2S$ plus any support contribution. Every mode contributes to the same material force. Average x faces at the receiver with the original half-cell cosine. Physical sums use sign multiplicity divided by volume 512.

The energy check uses the [same staggered invariant](README.md#local-update-and-feedback) via Parseval's identity. Bound the maximum Gauss defect by the sum of absolute mode residuals with the physical weights. Check total source and dipole separately in real space. Local tests compare every recorded sample against three original full-volume runs, including external work in the driven case and negative-impulse symmetry in the new scheme. The [frozen table](original.json) is extracted with `campaign.freeze_archive()` from the 397 verified packets, whose root digest is in [review.py](review.py).

## Additional material assumption

The extra coordinate $u$ has unit effective inertia, starts at rest at zero, and transports neutral matter between two normalized profiles. It adds $J_u u$ with $J_u=-b\partial_x(f_{0.875}-f_1)$ to the scalar source. Both displacements preserve zero net source and zero mass dipole separately. Only the core drives electric polarization. Extend the mechanical potential by

$$
 V_{\rm support}=\tfrac12\Omega^2(u-\eta q)^2 .
$$

The additional forces are $+\eta\Omega^2(u-\eta q)$ on the core and $-\Omega^2(u-\eta q)+\int J_u\phi\,d^3x$ on the support. Include the cross-step spring energy, support kinetic energy and second scalar coupling in the invariant. The continuum clock reference adds the supported kernel at radius 0.875 evaluated on the independent $u$ history. The instantaneous exterior still cancels. Use $\Omega=2,5,9$ and $\eta=-1,0,1$. At zero mechanical coupling the scalar field can still excite the support. Both coordinates describe prepared normal modes. A spatially resolved elastic solid, tensor radiation and the gravitational effect of electric wave energy remain beyond the model.
