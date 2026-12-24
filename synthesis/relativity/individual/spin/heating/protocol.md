# Can the two J0651 stars accept the spin-up energy?

Keep [the fixed-quarter comparison](../protocol.md), original survey and the four early eclipse origins. These are retrospective tests. A full mode transfer changes only the amplitude calculation. Use the same instantaneous circular orbit, star masses, radii, inclination and inertia coefficients 0.2. The prompt reference is unchanged. No pressure, alternative velocity or eclipse calibration is rescored.

## First check the existing fits

Take all 120 archived fits from the [optical profile search](../profile.md). Keep both starts, all instrument settings and the fit which reached its iteration limit. Verify the input hashes and re-evaluate all three gates without optimizing again. Compute the complex contribution of every tabulated stellar mode at the fitted physical state with outward arithmetic and compare to the direct floating-point sum. Score each archived physical state under both the original single return and the mixture. The goals are the same common-spin survey fit, existence of an identical rate anywhere inside the survey after separate spin fits and equality at the central value. Retain the eight later and eleven adverse arrivals. A lost witness can establish sensitivity to the material model. It cannot exclude a better fit.

## What a temperature can measure

A positive torque N on star i takes power ΩN from the orbit. Rigid rotation receives ΩᵢN. The difference is heat under the assumption of immediate dissipation. Use constant Iᵢ = k Mᵢ Rᵢ² and sᵢ = Ω̇ᵢ/Ω̇ between zero and one, so N = Iᵢ sᵢ Ω̇. The lag ℓᵢ = 1−Ωᵢ/Ω is distinct from sᵢ. Assume prograde, subsynchronous rotation. The [archived orbital factor](../../../../../gravity/compact_binary/j0651/README.md#stellar-inputs-and-tides) tracks angular momentum. The fraction going into rotational kinetic energy is reduced by the lag. See [Burkart et al., §5.2 and §9.1](https://arxiv.org/pdf/1211.1393#page=6) and [Piro](https://arxiv.org/abs/1108.3110).

Assume all tidal heat is radiated promptly and allow the entire bolometric luminosity to come from tides. With Ω = 2π/P, Ω̇ = 2π|Ṗ|/P² and spherical emitting area 4πRᵢ², the necessary condition is

$$
s_i\ell_i \le C_i=\frac{\sigma T_i^4 P^3}{\pi k M_i |\dot P|}.
$$

The radii cancel only with the same radius convention in the moment of inertia and area. Thermal storage, differential rotation, other torques and a different area or inertia rule require separate assumptions. Intrinsic cooling and irradiation can reduce the available luminosity. Define a sensitivity factor η as the fraction of immediate tidal production that must emerge now. At η = 1/2 or 0, replace the left side by ηsᵢℓᵢ. At zero the temperature gives no limit. Neither thermal power nor the spin rate alone establishes spin-up.

## Data and scope

[Hermes et al., pp. 3–4](https://arxiv.org/pdf/1208.5051#page=3) adopt 16,530 ± 200 K for the primary. Companion light fractions 3.7 ± 0.2% in g and 4.6 ± 0.6% in r lead to an inferred 8,700 ± 500 K at 0.5 solar masses through a cooling model. Carry the quoted centres, one and two printed errors. Transferring that temperature to the allowed mass and radius range is an assumption. Its shared light-curve origin forbids counting it as an independent likelihood. Retain both the [Brown mass ranges](https://arxiv.org/pdf/1604.04269#page=13) and older wide calibration. The [Stefan–Boltzmann constant and G](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) and [nominal solar mass parameter](https://arxiv.org/pdf/1510.07674#page=3) motivate the rounded SI brackets [5.670374419,5.670374420] × 10⁻⁸ and [1.988,1.989] × 10³⁰ kg for one solar mass. Freeze the original solar time, dimensionless stellar inputs and period for the orbital calculation.

The central rate and slowest permissible survey decay set conditional heat budgets. Do not treat them as independent predictions. A necessary condition that uses only the slow edge applies to any rate anywhere in the band. Keep the two stars' tracking fractions equal in the primary comparison. Separately test how the condition changes if each may spin up independently. The equality tests allow different nuisance assignments under GR and the delayed model. Comparisons at a single common spin work remain separate.
