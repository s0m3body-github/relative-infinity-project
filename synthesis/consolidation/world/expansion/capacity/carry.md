# Can fixed cells evolve from an initial state alone?

The [moment comparison](moments.md) supplies the correctly transported profiles at the time of each read. This harder test supplies each shape only once. Hold the original velocity, centre offsets, scales, clock rule and competing supply laws fixed. The target is the fraction of missed requests at the end of one excursion and again after reversing the imposed motion. An expansion by 25% or contraction by 20% magnifies numerical effects. It would be inappropriate to apply the silicon drift criterion to either excursion.

## Local exchange

Use the original six marginals. Within a cell let r run from −1/2 to 1/2 in units of cell width. Store the integral M and first moment P of demand in r. The reconstructed density in r is M + 12Pr. Cap |P| at M/6 for nonnegativity. Preserve a mean-only control on exactly the same transfers. The rate uses the inner product of the two reconstructions, so each axial cell contributes M₁M₂ + 12P₁P₂ before the physical volume conversion.

Follow the affine flow on a log-scale step. In grid coordinates y, a donor position at scale a moves to

    y′ = (a′/a)^(β−m) (y − X₀a^(δ−m)) + X₀a′^(δ−m).

Measure displacement in cell widths. Send only to the same cell and its two immediate neighbours. For a piece of width w centred at r₀ with destination coordinate Ar+B, the transferred integral is w(M+12Pr₀). Its destination moment is (Ar₀+B) times that integral plus APw³. Add all arriving contributions before limiting. Keep any escaping numerical tail in the edge cell and report the total affected. The initial density, the velocity inputs and the local state suffice. The analytic final shape is withheld until scoring.

Run both step sizes, with a nominal displacement limit of 0.60 and half that step. Keep all five resolutions and both grid phases. Reuse unchanged states for the finer step when there is no transport. For each of the 111 initial motion and profile combinations, carry both supplies on each trajectory. Reverse immediately from the evolved state. A time-symmetric prescribed path returns its exact density. Diffusion, limiting and discretization may leave a spurious residual.

Flag marginal mass error above 10⁻¹¹, travel above 0.75 cell, a request probability above one, nonfinite output or a stationary return error above 10⁻¹². Keep all wrong signs for exact endpoint changes greater than 10⁻¹² in magnitude. Record drift on the controls separately. Compare the maximum endpoint and return errors for both representations without tuning the profile or switching schemes after reading the data. A small endpoint error alone cannot validate a clock derivative at the current expansion rate.
