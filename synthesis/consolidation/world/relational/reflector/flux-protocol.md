# How much energy does a moving receiver count?

**25 December 2026 · Follow-up after [the first two meshes](mirror-returns.json)**

At g = 16 the coarse mesh fails the stated accuracy requirement. For k = 0.01 the eighth left interval appears closer at the smaller separation, and the product error exceeds 10% at L = 512. Retain the flags and both forecasts. The weak late signals also exposed cancellation when subtracting cumulative records in the [first implementation](initial.json).

## Separate two energy measurements

The instantaneous packet experiment measures arrival energy in the frame **before** impact. The registered pulse measurement integrates the power in the receiver's **changing** rest frame. Keep the latter primary. Add a comparison in the single frame comoving at the start of each window, E/h₀ for lab incident energy E. Keep the same clock centroids, first virtual launch, windows and cuts. For a perfectly reflecting pulse entering an initially quiet receiver of mass M, write dK = |f|² ds. The ideal law h = h₀+2K/M would give

    ∫ dK/h = (M/2) log(1+2E/(M h₀)).

Even with zero transmission the two measures differ at finite recoil. Compare both on the same histories. At the first right contact with k = 0.01, predict that the pre-window reading agrees with 0.01 within 10⁻⁶ relatively, and the instantaneous-frame integral is smaller by between 0.8% and 1.1% for g ≥ 16. The cancellation problem in the compiled implementation is a separate numerical issue.

## Local check

Let U denote oscillator energy and h the exponential of outward rapidity. Write P = (M+U)h and B = (M+U)/h. For an inward emission R and external leak W, all in the launch chart, the two local balances are

    P₁−P₀ = 2(E−W),    B₁−B₀ = −2R.
    R = [B₀ − (M+U₁)² / (P₀+2E−2W)]/2.

Use the independently accumulated fields to test these identities. When the end state is quiet, escaped energy reduces the ideal return even if the body otherwise obeys the correct recoil law. Across successive windows earlier leakage also changes the receiver's speed.

## Refinements

Repeat both launch energies and both lengths at g = 16 on 128 and 256 steps per unit s. Apply the same primary scores. Recheck k = 0.01, L = 128 at g = 0.25 and 1 on those two meshes, using window-local sums for the faintest pulses. For an additional strong-coupling check use k = 0.01, L = 128 and 512 at g = 32 and 64, at 8g and 16g steps per unit s. **Forecast** at L = 512 that doubling g from 16 to 32 to 64 successively decreases the magnitude of the eighth left incident energy error and the maximum product error. At 64 expect all eight returns, below 2% maximum interval error and below 10% maximum product error. Treat these as distinct settings. No change to the original g = 16 decision.

Retain the original normalized numerical tolerances (10⁻⁵ for balance and energy refinement, 10⁻⁴ for clock refinement), and require the new two local balance residuals below 10⁻⁵ of launch energy. Evaluate per-window integrals, rapidity and U at the same boundaries, interpolating the final step. Report the two k = 0.01 faint-signal controls separately even if late readouts are missing. Record the missing compiler on two nodes, keep the old four compiled histories and cross-check the portable calculation. No wider physical or empirical credit follows.
