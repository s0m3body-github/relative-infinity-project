# Can an equilibrium cancellation survive periodic driving?

## Boundary correction after the first run

The original order-144 primary static solve had a far-end t component exceeding 100 despite a centre slope matching within 10⁻¹². The conserved flux satisfies (A t − B r)′ = −ν²(A α + B β). A is exponentially small at the seam, so the charge integral alone gives poor control of t there. Impose t(H) = 0 independently. Add an auxiliary constant times A to t′ in each sector. Integrating the flux equation and using fixed charge shows that this multiplier times ∫A² must vanish. Verify both multipliers, preserve the original failure in a test and compare the entire static phase profile to (r,t) = −ω_b (A,B). Keep the first reduction separate.

## Drive

Preserve the two-sector stationary backgrounds at the forecast and inferred loads, the passive zero-feedback control and the original load 0.5. Vary one matter coupling at a time by 1% in both the source and reversal coefficient as a sensitivity control. All material clocks here are ideal centre phase measurements. The drive is an independent imposed offset in the matter Hamiltonian. This linear experiment supplies work and assumes neither global cosmological evolution nor a free incoming density.

In each rotating sector write \(W=(u+v)/2=A+\alpha+i\chi\) and \(Z=(u-v)/(2i)=B+\beta+i\zeta\). Let \(r=\dot\chi,\ t=\dot\zeta,\ D=A^2+B^2,\ m=1+k h\) and \(F=k(1+\delta h)\) for a unit complex drive with time factor \(\exp(-i\nu t_{\rm lab})\). The charged, even mode has

    α' = −2AB α − (m+ω+D+2B²) β + t − BF
    β' = (ω−m+D+2A²) α + 2AB β − r − AF
    r' = ν² β − 2AB r + (−m−ω−D+2A²)t
    t' = −ν² α − (m−ω−D+2B²)r + 2AB t .

The scalar perturbation solves \((s^2\partial_x^2+\nu^2-\Omega^2)\delta h=\kappa\sum 4k(A\alpha-B\beta)\). Use the same half-ring integral collocation as the stationary solver. Enforce odd β and t at zero, odd β at the far end and zero total charge variation. Monitor the omitted endpoint value of t independently. The centre susceptibility is \(-r(0)/[\omega A(0)]\). This choice avoids a divergent phase amplitude in the static limit. Compare with the direct static derivative sector by sector.

Use a closed periodic scalar first. Away from undamped resonances a real steady susceptibility here has no absorptive phase lag. An independent open control replaces only the perturbation boundary by the outgoing condition (evanescence below Ω). It keeps the original equilibrium. Report complex amplitude, relative phase, width response, a density deformation measure, the outgoing mean scalar power per squared drive amplitude at both ends and the effect of spatial order. The closed ring has zero net boundary loss. Omit the singular threshold itself. The steady driven solution does not include transients following switch-off. Use the pulse comparison for those. Treat the response near poles and any failure of angular or spatial convergence as unresolved.
