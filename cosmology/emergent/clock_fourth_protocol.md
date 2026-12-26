# Fourth-order test on the bare Thirring branch

The previous [moment tests](moment_forecast.md), [direction trials](extended_forecast.md)
and [charge shift](turning_forecast.md) are fixed comparisons. The supplied independent
check reports about 39.025 from temporal sidebands. It provides no source code or
quadrature nodes. All checks of these numbers are retrospective. Here the new
question is whether the inequalities hold **throughout** the open positive-frequency
branch, including pairs arbitrarily near the maximum of K and near the endpoints.

1. Compute the single-clock temporal fourth coefficient T from the zero-frequency
   constrained equations by projection, with no fitted frequency or slope. Test
   the polylogarithm expression by direct log integration and against both lengths
   of the archived Taylor solve. Preserve all four angle pairs, both fourth
   coefficients and the mixed term, with absolute tolerance 2e−8 on the old solve.
2. Enclose the implicit second angle by strict signs, keeping 1.29877495384 and
   1.30 as separate controls. For second minus first, test 0 < ΔJ < A = ΔT
   at fixed first angle 0.60, using Arb at two precisions. Test strict decrease of
   J/K and (T−J)/K by bounding the signed derivative numerators after removing
   positive denominators on the open interval. Keep inconclusive boxes and any
   pointwise counterexample. These sufficient tests could fail even if all pairs
   satisfy the inequalities. No sampled plot can establish a strict sign everywhere.
3. Independently solve the original complex sidebands with two finite cutoffs and
   tolerances. Compare each clock on the diagonal, the two signed tangent values,
   the adjacent slopes, the ordinary and 1.30 controls and the uniform-drive
   extrapolation from 0.02 to 0.06 and at half scale. Keep imaginary leakage and
   the two resolutions. Compare to the original rounded prescription on identical
   inputs. A nonzero off-direction contrast tests the limits of the cancellation.
4. Check the static crossing, profile transform and rate derivative independently.
   Use the same gradient range 64 for all force gaps. Include an unmatched partner
   beyond the matched one. Compare with the archived stationary response. The
   force gap can grow even for a partner with unequal K.

The apparatus is the ideal central phase derivative at fixed individual charge.
There is no physical decoder, free launch, matter feedback, fitted background,
measurement or change of dynamical law. The older pulse convention is unchanged.
