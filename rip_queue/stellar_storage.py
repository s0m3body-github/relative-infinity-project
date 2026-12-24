"""Two white-dwarf clocks with a frequency-dependent shared storage fraction."""

from math import pi
import sys
from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap.eclipse import (
    clocks,
)
from .science import evidence, verdict


def stored_share(law, ceiling, q, radii, times):
    """Average two complementary single-relaxation power responses at frequency 2n."""
    if law == "constant":
        return ceiling
    if law not in ("slow", "fast"):
        raise ValueError("Unknown storage law")
    weights = (q / (1 + q), 1 / (1 + q))
    total = 0.0
    for radius, time, ratio, weight in zip(
        radii, times, (q, 1 / q), weights, strict=True
    ):
        z2 = 4 * (1 + ratio) * radius**3 * time**2
        total += weight * (1 if law == "slow" else z2) / (1 + z2)
    return ceiling * total


def experiment(law, limit, profile, shard):
    _, _, period, journal, _ = clocks.J0651.reduction("journal")
    fit, interval, _ = clocks.survey_record.timing_measurement()
    observed = fit["scan"][0][0]
    stars = ("secondary", "secondary") if profile == "equal" else clocks.orbits.ECLIPSE
    times = tuple(clocks.orbits.load(name)[3] for name in stars)

    # The same sequence evaluates every law and calibration. These are geometry probes.
    def radical_inverse(index, base):
        value, weight = 0.0, 1.0
        while index:
            index, digit = divmod(index, base)
            weight /= base
            value += weight * digit
        return value

    points = [
        tuple(radical_inverse(i, base) for base in (2, 3, 5, 7))
        for i in range(256 * shard + 1, 256 * (shard + 1) + 1)
    ]

    def share(m1, m2, radii):
        ceiling = (
            float(clocks.impedance.delayed_share(m1, m2))
            if limit == "junction"
            else float(limit)
        )
        return stored_share(law, ceiling, m2 / m1, radii, times)

    def evaluate(masses, radii, spin):
        m1, m2 = masses
        axis = (clocks.material.SOLAR_TIME * (m1 + m2) * (period / (2 * pi)) ** 2) ** (
            1 / 3
        ) / clocks.material.SOLAR_RADIUS
        beta = share(m1, m2, tuple(r / axis for r in radii))
        value = clocks.survey_point(
            period, masses, radii, spin, beta, "spectrum", stars
        )
        return [
            beta,
            value["rate"],
            value["reference"],
            value["rate"] - observed,
            value["reference"] - observed,
        ]

    probes = {}
    controls = {}
    for label, inputs in (("original", clocks.BROAD), ("brown", clocks.BROWN)):
        data = []
        for point in points:
            params = [
                float(v + 2 * sd * (2 * u - 1))
                for (v, sd), u in zip(inputs, point, strict=True)
            ]
            data.append(
                [*params, *[evaluate(params[:2], params[2:], spin) for spin in (0, 1)]]
            )
        probes[label] = data
        params = [v for v, _ in inputs]
        controls[label] = [evaluate(params[:2], params[2:], spin) for spin in (0, 1)]
    linked = clocks.orbits.old.prior.optical_orbit(period, 0.262, 1)
    controls["linked"] = [
        evaluate(linked["masses"], linked["radii"], s) for s in (0, 1)
    ]
    journal_controls = {}
    for name, results in controls.items():
        journal_controls[name] = [
            [
                clocks.J0651.evaluate(journal, r * 1e-12, 0)["joint_square"]
                for r in v[1:3]
            ]
            for v in results
        ]

    q, r1, r2 = map(float, (clocks.Q, clocks.R1, clocks.R2))
    beta = share(1, q, (r1, r2))
    tr = clocks.transfer(q, r1, r2, beta, "spectrum", stars)
    gravity = {
        str(tide): [clocks.point_gravity(p, tide) for p in (tr["power"], 1)]
        for tide in (0, 0.1)
    }
    evidence(
        "stellar-storage",
        dict(
            law=law,
            maximum=limit,
            profile=stars,
            sequence_shard=shard,
            j0651=dict(
                period_s=period,
                observed=observed,
                interval=interval,
                rate_units="1e-12 s/s",
                columns=["m1", "m2", "r1", "r2", "zero_spin", "synchronous"],
                readout=[
                    "stored_share",
                    "candidate",
                    "prompt",
                    "candidate_minus_observed",
                    "prompt_minus_observed",
                ],
                probes=probes,
                central_and_linked=controls,
                journal_chi2_candidate_prompt=journal_controls,
                journal_threshold=clocks.J0651.evaluate(journal, 0, 0)["threshold"],
            ),
            j1539=dict(
                q=q,
                fractional_radii=[r1, r2],
                share=beta,
                observed=7.75,
                observed_sd=0.06,
                transfer=tr,
                log_g_candidate_prompt_by_tidal_fraction=gravity,
            ),
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    experiment(*sys.argv[1:4], int(sys.argv[4]))
