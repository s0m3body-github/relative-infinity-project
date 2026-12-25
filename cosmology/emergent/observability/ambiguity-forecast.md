# Does the coarse reading itself admit incompatible futures?

**Prospective numerical challenge, 25 December 2026 UTC.** The [joint inference protocol](inference-forecast.md) is already frozen. A post-test error analysis of its particular estimator motivates this different question. Three pairs were chosen analytically, after that analysis. These are designed witnesses, outside the blind score. Their finite-time readings and motions have not been tested. OpenAI Codex contributed to their design.

## Fixed inputs

Use the same vector equation, angle 0.85, upper branch $h=+\sqrt{p(1-p)}$, uniform rotation $b=0.115$ rad, $m=1$ and the same two calibrated contrasts $Z$ at $1/1024,1/512$. The pulse current is identical and can be supplied exactly. Assume independent closed error intervals per final contrast quadrature. Test $10^{-6}$ and $10^{-9}$. No access to other channels. For a fresh copy predict the arm A and B centroids at time 1 under the previously specified changed drive, with $2\times10^{-6}$ absolute error. Arm B applies the same quarter turn to the relative preparation phase. Both arms use a common zero-occupation calibration which cancels from each difference.

| Pair | First $(p,\lambda)$ | Second $(p,\lambda)$ | Reason |
|---|---|---|---|
| State and coupling | $(0.28,0.36)$ | $(0.30,0.36(0.28/0.30)^{3/2})$ | Match the modulus of the initial contrast slope. |
| Coupling alone | $(0.26,0.26)$ | $(0.26,0.272)$ | Isolate uncertainty about the law at identical preparation. |
| State alone | $(0.26,0.19)$ | $(0.268,0.19)$ | Isolate uncertainty within one fixed law. |

## Decisions

Predict the following for **each** pair, retaining each miss. The largest of the four absolute differences of observed quadratures is at most $2\times10^{-6}$ and greater than $2\times10^{-9}$. Arm B absolute centroid separation exceeds $4\times10^{-6}$. Report arm A even if it stays compatible. The state-only arm B case may be near the limit. The decisive result is at least one pair with overlap at coarse precision and incompatible arm B motion. Distinguish the three sources of ambiguity.

Use independent characteristic and Fourier implementations. For each of the four contrast differences compare characteristic propagation at 2048 and 4096 cells per unit with Fourier at 64 and 128 using two and four substeps per observation interval, respectively. For motion use characteristic at 256, 512 and 1024, Fourier at 32 and 64 with two steps per cell. Use half-box 32 for Fourier and all motion, half-box 1 or larger for the local characteristic probe whose cone has radius only 1/512. For each signed difference take four times the largest absolute departure of the fine characteristic value from the preceding characteristic and both Fourier values, plus $2\times10^{-12}$ for a contrast or $2\times10^{-10}$ for a centroid. Require decreasing characteristic motion changes or both below $10^{-10}$. Test overlap using the largest absolute difference plus allowance and exclusion using the largest absolute difference minus its own allowance. Retain unresolved calls. No claim of rigorous continuum enclosure.

If the two boxes intersect, their midpoint is a possible identical record. With two such possible futures the minimax error at that record is half the separation. This argument constrains any decoder that receives only these data. It does not bound a receiver that can intervene differently or read a higher-precision copy.
