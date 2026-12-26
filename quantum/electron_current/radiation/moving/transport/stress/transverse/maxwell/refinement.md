# Why did the left interval miss?

The [first reduction](results.json) missed the 0.01 target by about 0.00242 on the low-transfer side. Both the field extrapolation and grid change there exceeded 0.01. The doubled volume at 64 sites changed the result by less than $10^{-8}$. The flag name alone cannot identify the cause.

Keep the three transfers, coupling, four periods, all field signs, and original criteria. Predict a finite-pitch bias even at zero field. Differentiate the pole directly on the same cyclic momenta as the ring, without extrapolating in field. Use the same filter, hopping contact and flat rest calibration. Compare with the original 32, 64, 96 and doubled-volume 64 readings. Separate the field remainder (spectrum minus finite derivative) from the regulator contribution (finite derivative minus continuum).

* At 96 and 144 sites repeat both parity solves for both channels at amplitudes 0.00025, 0.000125 and 0.0000625. Require the recalculated intervals within $10^{-5}$ of the finite derivative and the 144-site intervals within the **original** 0.01 continuum tolerance. Test positive slopes, exchange within $10^{-9}$, positive margins and isolation, opposite flank signs. Preserve the 96-site residuals.
* At 192, 384, 768 and 1536 sites evaluate only the derivative. Test absolute errors below 0.0001 at 1536. Report the approach to the continuum separately from any spectral run. Include the same calculation with minimal leg coupling at the same transfers as a control. Neither transfer nor coupling will be adjusted to recover a zero.
