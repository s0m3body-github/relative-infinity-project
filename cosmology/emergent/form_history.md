# Reconstruct the frozen clock history from the mass spectrum

[Author's forecasts](extended_forecast.md) · [Earlier spatial equilibria](spatial_history.md) · [Form factor](moment_response.md)

Regenerate the original scalar history from its pinned source. Only the original source evolves. The clocks used to predict the new readings receive an external mass. For a history with original period 48, expand \(m(t,x)=\sum_j c_j(t)\cos(k_j x)\) about the even centre, including its constant mode. Use the actual mass in this expansion, since the source couples to mass. At central mass \(M\), the bare linear response has the dimensionless argument \(k_j/(\ell M)\). The test frequencies obey
\[
  \omega_i/\cos a_i \simeq M+\sum_{j>0} c_j[\chi_i(0,k_j/(\ell M))-1].
\]
This follows by subtracting the centre value of every mode and scaling x by M. Keep the unscaled unit-mass prediction, the earlier local curvature estimate and the full independent stationary profiles. The full form factor is exact in first variation. Neither its linearization nor evaluation at the instantaneous centre is exact for large variations.

Partition the B-minus-A term at the supplied dimensionless crossing 0.570295894584 at each epoch. Integrate both parts with the same A phase increments and common first-interval normalization, so the two signed contributions add to the predicted reading. A mode can have a negative Fourier coefficient. Its sign in the actual measurement requires both factors. Test the original fixed cycle 38, fixed cycle 136 and original autonomous cycle 14 separately from predicted and observed extrema.

Use the 24, 48 and 96 grids. Read the stored equilibrium frequencies at quarter-unit cadence for factors 1 through 32. For 64 solve anew on length 3072 and evaluate convergence in spectral order and time sampling independently. Preserve the old 64-fold time convention on the slow equilibrium calculation. The dynamic space-time replay has a different protocol.
