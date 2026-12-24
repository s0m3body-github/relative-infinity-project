# Follow neighbouring recoil states through each pulse

[Transfer experiment](protocol.md) · [Earlier camera protocol](../paths.md) · [Bragg Hamiltonian, Eq. 1](https://iopscience.iop.org/article/10.1088/1367-2630/aceb15) · [Reported preparation, pp. 94–99](https://purl.stanford.edu/sr449qv1699)

The earlier two-state model sends the desired atom to its neighbour with probability Q and treats the waiting arm as inert. Here the same finite exchange can move the atom one step up or down from any momentum. During one pulse retain the amplitudes on all steps from −m to m+1 relative to the initial lower class. One step carries momentum ℏK with K = 2k. Use the same rubidium mass, wavelength and expansion frame. For residual velocity v and laser tuned j links above the lower class the diagonal angular frequency at index l is

    D(l) = K v l + K v_recoil l (l−1−2j).

Each adjacent pair exchanges amplitude with a real rate Ω(t)/2. This conventional light and matter Hamiltonian is an instrument assumption shared across gravity models. Its unitarity, kinetic energy and detuning need independent physical support in any proposed deeper rule. Work from the time of the initial splitter in the freely falling frame.

## Freeze the pulse calibration first

Use the reported effective Gaussian FWHM of 300, 30 and 60 µs for selection, splitting and full transfer. The earlier reference has just two states and areas π, π/2 and π. Compare five choices fixed without the camera or gravity targets.

* **area** retains all three areas when allowing the additional states.
* **maximum** maximizes transfer on resonance locally around π for the selector and full pulse. Balance the two intended half-pulse exits at zero velocity.
* **linked** uses the same peak drive for both 30 and 60 µs shots, with the full pulse at its resonant maximum.
* **short** assumes the quoted widths describe two Gaussian optical field amplitudes. Their product is narrower by √2.
* **long** assumes the quoted widths describe the intensity of a single gated beam with a constant partner. Its optical amplitude is wider by √2.

For the last two alternatives repeat the resonant maximum and balance calibration. None of the three width conventions has been determined from an optical waveform here. Reuse the same preparation over all recoil orders. Apply the reported loss scale to every convention as a conditional sensitivity. The scaling assumes equal relative spontaneous loss per additional recoil. No data are used to choose an alternative.

## Count the specified exits

Let a,b,c be the two diagonal half-pulse amplitudes and the reciprocal transition, arranged as ((a,b),(b,c)). Time symmetry and a real Hamiltonian give the same amplitude b in either direction. For a full pulse let Q be the desired transfer probability and Sⱼ the probability of remaining in the other, stationary class while the laser addresses link j. Each intended branch takes n−1 full transfers and waits twice at each link j from 1 through n/2−1. Thus the product of survival probabilities is Q^(n−1) times the square of the product of the Sⱼ. For the one-way pulse calibration the high class instead carries |b|² Q⁴⁴ and the class left behind carries |a|² times the product of S₁ through S₄₄. Account for the 300 µs selector in both. The launch width is unknown. Use all six earlier examples on the common velocity interval ±16 mm/s. Include a second calculation omitting the waiting-arm losses to isolate their effect.

Between pulses keep only the intended histories. Other states leave the detected beam after that pulse. They can return within a pulse. A trajectory that returns after several different pulses, angle errors, intensity inhomogeneity and an atom leaving the camera are separate effects. The [earlier camera study](../README.md) retained additional incoherent counts. No assumptions in this test establish a measured loss law for those trajectories.

In the complete interferometer each branch accumulates the same full-pulse and spectator factors at a given velocity. They divide out of the relative phase. The amplitudes at the slow exit from the two histories are ab and ba, and at the fast exit ac and b². At the second port keep their complex phase, including leakage. Let each signal be its phase average d plus the real part of z exp(iφ). Integrate d and z separately over velocity before forming the fraction in the slow port. Use the total phase average as the count. The extrema p of the slow fraction solve

    (d_slow − p d_total)² = |z_slow − p z_total|².

Use the difference of these extrema as the contrast. It reduces to the quoted sinusoidal contrast for complementary outputs. Report the modulation fraction of the total separately. For timing, apply nkv δT to the same amplitudes and bracket the first exp(−1/2) contrast crossing on a 0.5 µs grid. Preserve the distinction from a fitted Gaussian width. Use the same two-error comparisons and the same calibrated reference curves, including the 30-recoil count failure. No independent printed contrast reference exists.

## Numerical controls

Split each interval into two exact half free steps and the exponential of the real nearest-neighbour hopping matrix at the midpoint. Truncate the Gaussian at six standard deviations and preserve its area. Calibrate on 12 classes at 2,048 time slices first. Compare 8 classes with 1,024 slices to 12 with 2,048, doubling the velocity density at the same time. For the maximum convention separate time and basis errors at the finer velocity grid. Include the two-state limit, a direct constant Hamiltonian test, reversal symmetry, conservation and the integrated detector ratio. Flag changes above 0.001 in normalized count, contrast or one-way area ratio and 0.08 µs in crossing time. Keep changes and signed differences even on a failed check.
