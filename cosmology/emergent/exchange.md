# Which momentum is missing in the reciprocal gradient test?

[Direct motion and impulse](universal.md) · [Initial results](force_results.json)

Keep the exact incident gradient, both signs, 24-unit exposure, shapes, original charge, all three grids and measured records. Decompose the lived response of the field into φ = f + h. Here f is a passive evolution with the identical initial data but no matter source, and h starts at zero with zero velocity. Use the same scalar stencil and the same frequency Ω for both. The driven field alone satisfies

    h_tt − c_s² h_xx + Ω²h = −κ S,
    S = 2 Re(u* v) − η|u|²|v|².

On the periodic domain define P_h = −∫ h_t h_x dx / κ. Differentiating and integrating by parts, the gradient, time derivative and potential terms integrate to zero, leaving dP_h/dt = ∫ S h_x dx. The matter impulse is −∫∫ S(f_x+h_x) dx dt. Therefore

    Δ(P_matter + P_h) = −∫∫ S f_x dx dt.

This identity uses the full emitted field, including radiation that has separated from the object. It does not assert that a local detector follows P_matter + P_h. Separately test the momentum of the entire perturbation including interference with the incident scalar, and retain the original matter-only result. Keep the same initial normalization throughout. This comparison need not make the energy or charge centroids follow the same path.

Run η = 0 and 1 over susceptibilities 0.05, 0.125, 0.25, 0.5 and 1. Include the signed and intermediate η trials at 0.5. Compare the 0.60 and 0.85 sectors in separate runs with the same incident field. Measure the sign-odd responses, the incident impulse, the scalar recoil, the deviation of the instantaneous source from its frozen prediction at the body centre, the energy and amount centroid changes. Keep both slopes. Test whether the charge difference vanishes as susceptibility weakens. Reject failure to reproduce the earlier matter response to 10⁻⁹ at the common input. For closure report the raw residual and its final change with resolution. The analytic identity is independent of the numerical result.
