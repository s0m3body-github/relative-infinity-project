"""Feed the printed 54.4 eV low partial waves through the same finite detector."""

if __name__ == "__main__":
    from simulator.job_budget import enter

    enter(exclusive=True)

from math import cos, pi, radians, sqrt
from ... import angular, generate, readout
from .. import benchmark
from ..separated_pair import material
from ..spectral_target import reduce
from . import model

ENERGY = 54.4


def angular_bands(run, scheme, labels, first, last, theta, table):
    """Triangle inequality on each complex amplitude, followed by positive spin sums."""
    amps = readout.amplitudes(run, ENERGY, theta)
    out = {k: [0.0, 0.0] for k in benchmark.LABELS}
    for (name, l, m), (speed, spins) in zip(
        (("1s", 0, 0), ("2s", 0, 0), ("2p", 1, 0), ("2p", 1, 1)), amps, strict=True
    ):
        for spin, z in enumerate(spins):
            width = 0.0
            if name in labels:
                for (j, s, orb, k), row in table.items():
                    if s == spin and first <= j <= last and orb == name and k >= m:
                        _, rounding = benchmark.published(row, scheme)
                        width += (
                            2
                            * pi
                            * sqrt(pi * (2 * j + 1))
                            * rounding
                            * abs(angular.cg(l, m, k, -m, j))
                            * abs(angular.harmonic(k, -m, cos(radians(theta))))
                        )
            weight = speed * readout.SPIN_WEIGHTS[spin] * (2 if m else 1)
            out[name][0] += weight * max(0, abs(z) - width) ** 2
            out[name][1] += weight * (abs(z) + width) ** 2
    s, p = out["2s"], out["2p"]
    if p[0] <= 0:
        raise ArithmeticError(
            "Unbounded ratio after printed precision is carried through"
        )
    out["sum"] = [s[0] + p[0], s[1] + p[1]]
    out["split"] = [s[0] / p[1], s[1] / p[0]]
    return out


def calculate(count):
    field = model.FIELDS["channel"]
    cfg, direct, data = reduce.load(count, 40, ENERGY, field.source(count, ENERGY))
    ss = field.sectors(count, direct, data)
    fit = model.load_fit(field)
    blocks, _ = material.outgoing(ss, direct, fit["primary"]["strength"], model.SCALE)
    low = reduce.low_columns(data, direct, cfg, blocks)
    return substitutions(count, low)


def substitutions(count, low, angles=(10, 100)):
    table = benchmark.entries(model.DATA / "bray1992-table2.csv")
    trials = [(0, j, benchmark.LABELS) for j in range(5)]
    trials += [(j, j, benchmark.LABELS) for j in range(1, 5)] + [
        (0, 4, (a,)) for a in benchmark.LABELS
    ]
    original = {theta: readout.intensities(low, ENERGY, theta) for theta in angles}
    out = []
    for scheme in ("70", "80"):
        for first, last, labels in trials:
            hybrid = benchmark.replace_low(
                low, scheme, labels, last, energy=ENERGY, first=first, table=table
            )
            angles = {}
            for theta in original:
                mid = readout.intensities(hybrid, ENERGY, theta)
                bands = angular_bands(hybrid, scheme, labels, first, last, theta, table)
                values = {
                    "1s": mid["elastic"],
                    "2s": mid["two_s"],
                    "2p": mid["two_p"],
                    "sum": mid["excitation"],
                    "split": mid["two_s"] / mid["two_p"],
                }
                if any(
                    not lo - 2e-14 <= values[k] <= hi + 2e-14
                    for k, (lo, hi) in bands.items()
                ):
                    raise ArithmeticError(
                        "Published rounding does not enclose the central readout"
                    )
                angles[theta] = dict(values=values, rounding=bands)
            out.append(
                dict(
                    published_channels=scheme,
                    first_J=first,
                    last_J=last,
                    orbitals=list(labels),
                    angles=angles,
                )
            )
    return dict(energy_eV=ENERGY, target=count, original=original, trials=out)


if __name__ == "__main__":
    generate.save_json(
        model.DATA / "matrix-diagnostic.json", {n: calculate(n) for n in (34, 36)}
    )
