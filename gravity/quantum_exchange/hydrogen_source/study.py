"""Print the hydrogen stress and lifetime comparisons from the project root."""

from . import atom, records
from simulator.evidence import hydrogen_radiative_lifetimes


def main():
    print("Signed contributions to the gravitational transition amplitude")
    print(
        "line       kinetic/total   binding/total   intensity at field weight -9 / standard"
    )
    for n, m in [(3, 1), (3, 2), (4, 1), (4, 2), (4, 3)]:
        stress = atom.transition_stress(n, m)
        kinetic = stress.kinetic / stress.quadrupole
        binding = stress.binding / stress.quadrupole
        print(
            f"{n}d -> {m}s   {str(kinetic):>10}   {str(binding):>13}   {(kinetic - 9*binding)**2}"
        )
    print()
    print(
        "line       mass gap (kg)   photon E2 rate (/s)   conditional graviton rate (/s)"
    )
    for n, m in [(3, 1), (3, 2)]:
        gravity, electric = atom.quadrupole_rates(n, m)
        print(
            f"{n}d -> {m}s   {float(atom.mass_gap(n,m)):.7e}   {float(electric):17.6f}   {float(gravity):.7e}"
        )
    print()
    print("Beam-foil state lifetimes (ns), residual = prediction minus observation")
    report = hydrogen_radiative_lifetimes()
    print(
        "campaign and state          observed   quoted   current   length   residual / quoted"
    )
    for point in report["comparison"]["points"]:
        error = point["observed_se"]
        pull = point["hajduch_minus_observed"] / error
        print(
            f"{point['setting']:<26} {point['observed']:8.3f} {error:8.3f}"
            f" {point['hajduch']:9.4f} {point['standard']:8.4f} {pull:+8.3f}"
        )
    fit = records.common_scale(records.read_lifetimes())
    print()
    print("Common lifetime multiplier, all twelve means at two quoted errors")
    print(f"Lower bound {float(fit.lower):.8f}, upper bound {float(fit.upper):.8f}")
    print(
        f"Smallest error multiple for overlap {float(fit.min_errors):.8f}"
        f" ({fit.lower_setting} and {fit.upper_setting})"
    )


if __name__ == "__main__":
    main()
