# Can both laws pass the survey regardless of spin-up?

[Fixed profile and exact-rate test](protocol.md) · [Earlier optical search](../profile.md) · [Exposure calibration](../../photometry/README.md)

Keep the complete 577 and index-1.5 spectra and assign both laws the inertia coefficients of those profiles. Each optical solution supplies the same physical masses, radii, orbital velocities and inclination to the two laws. Retain all original measurements, plate scales, block uncertainties, velocity penalty, the four early eclipse origins, the additional eight times and the eleven adverse eclipses. Compare both 5- and 7-pixel reductions and both light models under the five archived instrument settings. Preserve the two starts including any solver failure. These are inverse questions after the survey was opened. Compare costs only within the same optical reduction.

Let G be the positive zero-spin prompt magnitude, p the power transmission, f the maximum spin feedback, [L,H] the positive survey interval and C its measured centre. The following five objectives are fixed in advance of the new optical optimizations.

* **shared** asks whether some one common spin-up fraction fits both laws. Require pH ≥ L, G ≤ H and pG/(1−f) ≥ L.
* **all** asks whether both laws stay inside the survey for every independent pair of spin-up fractions between zero and one. Require pG ≥ L and G/(1−f) ≤ H. The zero-spin delayed and fully tracking prompt rates are the extreme magnitudes.
* **materials** requires all spin-ups for the tabulated spectra and the carbon/oxygen alternative below. Use the smaller of the two lower power estimates and adverse inertia caps 0.07 and 0.205. Retain the single hot primary profile in both cases.
* **prompt** and **delayed** separately require G ≤ C ≤ G/(1−f) and pG ≤ C ≤ pG/(1−f). Report the spin-up inferred to hit C and the corresponding rate of the other law at that same geometry and spin. These objectives allow different optical fits between the laws. They test an uncertainty in the inferred orbit which the fixed-geometry theorem does not resolve.

Re-evaluate every unconstrained optimum before fitting. Check the original weighted optical objective, both mass boxes, inclination, both primary-velocity intervals and all selected gates with the same numerical margins as the earlier search. Retain the signed exposure residuals and timing scores at both tracking extremes. For selected intermediate-spin examples use the midpoint of the feasible interval or the inferred central spin. Use 96-bit outward rounding for the rate gates on the returned physical data. Floating-point light predictions, optimization, covariance scores and selection among two local minima remain numerical. Failure to find a point is inconclusive.

## Additional companion model

Use the seven dimensionless frequencies and overlaps in [Fuller & Lai, Table 1, revised version](https://arxiv.org/pdf/1009.3316v4#page=4). The older [version 2](https://arxiv.org/pdf/1009.3316v2#page=4) caption quotes 8,720 K. Version 4 quotes 10,800 K. The seven input pairs are unchanged. This is a material sensitivity at a different mass and temperature. The two inertia endpoints 0.16 and 0.18 come from [Burkart et al., Table 1](https://arxiv.org/pdf/1211.1393#page=3). Treat the tabulated digits as model inputs.

At inertia k, assign each printed mode weight 4π Qⱼ²/(15k). At k=0.18 compute the complex contribution Z of those modes and their total weight W. The full secondary lies within radius 1−W of Z. For smaller k down to 0.16 the centre moves by at most the increase in W and the disc shrinks by that amount. Require W ≤ 1 even at 0.16. Thus the original disc covers every allowed completion. Apply the reverse triangle inequality to the full quarter-amplitude radiation including the prompt and primary contributions. Verify the upper magnitude with the ordinary triangle inequality. This is the [earlier carbon control](../../../../../gravity/compact_binary/strong_fall/moving_shell/stress/delay/structure/overlap/method.md) at the fixed-quarter junction.

No temperature or luminosity inference enters these timing constraints. Keep the original material failure, shared journal failure and simulator parity counts. A low cost measures compatibility with an optical reduction under its existing assumptions. It is not a significance or an independent prediction.
