"""Transfer a constant isotropic acceleration gradient from Mars to Saturn."""

import csv
from fractions import Fraction as F
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from simulator.comparison import Reading, Score, paired_report
from simulator.local import pi_interval

HERE = Path(__file__).parent
SOURCES = ("https://arxiv.org/abs/1306.5534", "https://arxiv.org/abs/1108.5546")


def rows():
    with (HERE / "elements.csv").open(newline="") as stream:
        orbits = {r["planet"]: r for r in csv.DictReader(stream)}
    with (HERE / "precession.csv").open(newline="") as stream:
        return [r | orbits[r["planet"]] for r in csv.DictReader(stream)]


def projection(row):
    """Positive s^-2 per mas/century. An inward linear gradient makes a retrograde drift."""
    e = F(row["eccentricity"])
    motion = F(row["longitude_deg_per_century"]) - F(row["perihelion_deg_per_century"])
    if not 0 <= e < 1 or motion <= 0:
        raise ValueError("The projection needs a bound, prograde nominal orbit")
    root_lo, root_hi = root_bounds(1 - e * e, 10**40)
    pi_lo, pi_hi = pi_interval(120)
    century = 36525 * 86400
    scale = 2 * motion / (3 * 180**2 * 3600000 * century**2)
    return scale * pi_lo**2 / root_hi, scale * pi_hi**2 / root_lo


def calculations():
    control, *targets = rows()
    p0, p1 = projection(control)
    centre = F(control["perihelion_mas_per_century"])
    spread = F(control["half_width_mas_per_century"])
    for r in targets:
        q0, q1 = projection(r)
        ratio = (p0 / q1 + p1 / q0) / 2
        y, e = (
            F(r[key])
            for key in ("perihelion_mas_per_century", "half_width_mas_per_century")
        )
        endpoints = [-(y + sign * e) * q for sign in (-1, 1) for q in (q0, q1)]
        yield dict(
            ephemeris=r["ephemeris"],
            convention=r["uncertainty_convention"],
            observed=float(y),
            published_half_width=float(e),
            transferred=float(ratio * centre),
            propagated_control_sd=float(ratio * spread),
            reference=0.0,
            finite_minus_observed=float(ratio * centre - y),
            reference_minus_observed=float(-y),
            finite_minus_reference=float(ratio * centre),
            gradient_low_s2=float(min(endpoints)),
            gradient_high_s2=float(max(endpoints)),
        )


def report():
    data = list(calculations())
    obs = [
        Reading(
            r["ephemeris"] + " Saturn",
            r["observed"],
            r["published_half_width"] if r["ephemeris"] == "EPM2011" else None,
        )
        for r in data
    ]

    def score(key):
        y = [r[key] for r in data]
        return Score(
            y,
            all(
                abs(v - r["observed"]) <= r["published_half_width"]
                for v, r in zip(y, data, strict=True)
            ),
            dict(
                mars_control_sd=(
                    data[0]["propagated_control_sd"] if key == "transferred" else 0
                ),
                inpop_compatibility_half_width=data[1]["published_half_width"],
            ),
        )

    return paired_report(
        "saturn-linear-tide",
        " ".join(SOURCES),
        "Each central prediction inside the EPM estimated error range and the INPOP 5 percent postfit interval, tested separately.",
        "Published relativistic ephemeris baseline, zero supplementary perihelion drift",
        "mas/century",
        obs,
        score("transferred"),
        score("reference"),
        family="Planetary ephemerides",
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    path = parser.parse_args().out
    path.parent.mkdir(parents=True, exist_ok=True)
    data = list(calculations())
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=data[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
