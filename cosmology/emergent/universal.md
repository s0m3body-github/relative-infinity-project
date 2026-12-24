# Does the same coupling select equal clocks and equal fall?

[Previous autonomous experiment](protocol.md) · [Earlier prescribed load](../../synthesis/consolidation/returns/pattern/fall.py)

The proposed test holds the incident field fixed when exchanging one test body for another. Use a single pattern at rest on a periodic interval of length 128. Its charge is 4a for a = 0.35, 0.60, 0.85 or π/6. Put no second body on the other port pair. Use either sign of the earlier gradients 0.0012 and 0.0003. At launch φ is linear for |x| ≤ 32 and tapers linearly to zero at the boundary, with zero field velocity. Keep the centre value at zero. Stop after 24 model units. All three grids use the same physical time and extent.

## Predictions before transport

Write m = 1+φ, g = 1+ηφ, c = 1 and α = ag. At fixed charge the frozen rest mass is M = 4m sin α / g, and its phase frequency is ω = m cos α. Two derivatives are relevant.

    C_M = ∂φ ln M = 1/m + (η/g)(α cot α − 1)
    C_ω = ∂φ ln ω = 1/m − (η/g) α tan α

The clock contrast requested in the question is C_ω,1 − C_ω,2. Our earlier records count the second clock over the first and have the opposite log sign. In the positive branch α tan α rises and α cot α falls strictly with α. For unequal positive charges, within this family either equality forces the derivative of ln(g/c) to vanish. The two violations have different magnitudes. At φ = 0 their ratio is fixed by the charges, independently of nonzero η. This compares local slopes and does not prove a finite-time universality principle.

For a narrow body with action −∫M(φ)√(1−V²) dt, the rest acceleration is −C_M ∂xφ. Independently of this point approximation the wave equations imply for one sector

    S = 2 Re(u* v) − η|u|²|v|²
    dP/dt = −∫ S ∂xφ dx,    dE/dt = ∫ S π dx
    dX/dt = P/E + ∫ (x−X)Sπ dx / E

where X is the energy centroid. The last identity assumes negligible boundary flux. It includes a dipole of local work that can move X without accelerating the conserved amount. For a uniform linear gradient at release, ∫ S dx = ∂φ M on the initial rest family. Thus dP/dt divided by the launch energy is a particularly clean prediction. It is not necessarily the acceleration of a charge centroid. Monitor both over the evolution.

## Direct tests

Keep three backgrounds. The fixed control holds the initial gradient externally. The passive scalar propagates the same incident gradient for every species with zero feedback. The reciprocal scalar uses κ = 0.5 Ω² and includes the response of the test object. An external or passive background has a work source outside the matter. Charge-dependent changes in the reciprocal field are part of the prediction. Sample η = −1, 0, 0.25, 0.5 and 1 without fitting. No new calibrations of atoms, clock transitions or gravity are made.

For an incident slope s the passive central gradient is s cos(Ωt) in the continuum before the distant corner arrives. The fixed case uses cos = 1. Divide the negative odd part of ΔP/E₀ by s times the integral of this weight. Divide signed displacements by s times its integral against T−t. Also reconstruct impulse, energy and centroid motion from the distributed fields with composite Simpson quadrature at spacing 1/4 and 1/2. Keep the local scalar force and the work term separately. Test the residual even in the weak field. Compare all meshes, both gradient magnitudes and both signs. The strongest comparison uses the 0.60 and 0.85 clocks of the original experiment. Preserve the 0.35 broad profile and π/6 control.

Flag charge drift above 10⁻⁹ and a normalized launch-force discrepancy above 10⁻⁵. Report finite-time deviations without fitting the response to them. A numerical effect smaller than four times the last resolution change is unresolved. The assigned gradients, scalar coupling, shape and charges are model inputs. No translation to a physical Eötvös parameter follows automatically.
