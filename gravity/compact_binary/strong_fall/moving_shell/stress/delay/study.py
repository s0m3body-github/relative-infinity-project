"""Reproduce the delay bounds, actual clock transfers, and finite resolution certificate."""

import argparse
import json
from fractions import Fraction as F
from functools import cache
from math import cos, fsum, pi
from pathlib import Path

from .. import records as binary
from ...kick import radiation
from . import fraction, hot_star, material, records, response, survey_record


def equal_power(law, days, m1, m2):
    if law == "prompt":
        return 1.0
    t = (
        records.crossing(days, m1 + m2)
        if law == "crossing"
        else records.calibration()["seconds"]
    )
    return sum(response.transmission("0", float(days) * binary.DAY, t)) / 2


def other_clocks():
    result = {}
    ecl = records.eclipses
    _, _, p, jcal, _ = ecl.reduction("journal")
    _, late = ecl.extended_calibration(p)
    for law in ("prompt", "crossing", "calibrated", "material"):
        if law == "material":
            # Use the independent optical radius of the J1738 companion.
            def ps(m, q, r):
                taps = material.contacts(
                    m, m * q, r * material.SOLAR_RADIUS, 12000 / records.geometry.C
                )
                return (
                    sum(material.power("0", float(radiation.DAYS) * binary.DAY, taps))
                    / 2
                )

            s = ps(0.181, 8.1, 0.037)
            x, t = material.eclipse_orbit(p, (0.26, 0.50, 0.0371, 0.0142), 0)
            j = material.j0348_report()["nominal"]["decay_fs"]
            ds = material.contacts(
                1.34, 1.25, 12000 / records.geometry.C, 12000 / records.geometry.C
            )
            d = (
                sum(
                    material.power(
                        str(binary.AXES[3]), float(binary.AXES[2]) * binary.DAY, ds
                    )
                )
                / 2
            )
        else:
            s = equal_power(law, radiation.DAYS, 0.181, 0.181 * 8.1)
            t = equal_power(law, p / binary.DAY, 0.26, 0.50)
            x = t * ecl.material_decay(p)
            j = equal_power(law, binary.PDAYS, 0.172, 0.172 * 11.70) * binary.material(
                binary.PDAYS, ".172", "11.70"
            )
            a, b, days, e, tilt = binary.AXES
            sep = float(a + b) / cos(float(tilt) * pi / 180)
            delay = dict(
                prompt=0.0,
                crossing=2 * sep,
                calibrated=records.calibration()["seconds"],
            )[law]
            d = sum(response.transmission(str(e), float(days) * binary.DAY, delay)) / 2
        result[law] = dict(
            j0348_original_fs=j,
            j0737_fraction=d,
            j1738_fs=s * binary.material(radiation.DAYS, ".181", "8.1"),
            j1738_fraction=s,
            j0651_fraction=t,
            j0651_late_square=ecl.evaluate(late, x, t * ecl.MASS_PDOT_SD)[
                "joint_square"
            ],
            j0651_journal_square=ecl.evaluate(jcal, x, t * ecl.MASS_PDOT_SD)[
                "joint_square"
            ],
        )
    return result


def short_prediction(name):
    (p, _), (e, _), _, _ = records.orbit(name)
    delay = records.delay_inputs(name, "crossing")[0]
    ws, missing = response.weights(str(e))
    omega = 2 * pi / (p * 86400)
    # Truncate the quadratic approximation too. The unassigned *true* loss is at most missing.
    n2 = fsum(w * n * n for n, w in enumerate(ws, 1))
    n4 = fsum(w * n**4 for n, w in enumerate(ws, 1))
    forecast = 1 - (omega * delay) ** 2 * n2 / 4
    radius = (omega * delay) ** 4 * n4 / 48 + missing + 2e-15
    full = sum(response.transmission(str(e), p * 86400, delay)) / 2
    return dict(
        lines=len(ws),
        unassigned=missing,
        second_moment=n2,
        approximation=forecast,
        full=full,
        error_bound=radius,
        rate_error_bound_fs=abs(records.radiation_inputs(name)["central"]) * radius,
    )


@cache
def delay_constraints():
    # Deliberately round observational requirements outwards. These weaker
    # inequalities need hold whenever the full measurement criteria hold.
    targets = {
        "j0348": ("0", ".968"),
        "j0737": (".9887", "1"),
        "b1913": (".994", "1"),
        "j1757": (".99", "1"),
    }
    names = {}

    def add(name, p, dp, e, de):
        w, _ = response.weights(str(e), str(de))
        names[name] = (
            F(str(p)) * 86400,
            F(str(dp)) * 86400,
            *map(F, targets[name]),
            sorted(enumerate(map(F, w), 1), key=lambda x: -x[1]),
        )

    add("j0348", binary.PDAYS, F(".000000000018"), ".00001", ".00001")
    add(
        "j0737",
        binary.AXES[2],
        2 * binary.AXIS_SD[2],
        binary.AXES[3],
        2 * binary.AXIS_SD[3],
    )
    for name in ("b1913", "j1757"):
        (p, dp), (e, de), _, _ = records.orbit(name)
        add(name, p, 2 * dp, e, 2 * de)
    return names


def allowed_window(a, b, system):
    p, dp, lo, hi, ws = system
    start, stop = F(a) / (p + dp), F(b) / (p - dp)
    transmitted = lost = F(0)
    for n, w in ws:
        if n * (stop - start) >= 1:
            continue
        limits = hot_star.sin2_on(response.I(n * start, n * stop))
        lost += w * limits.low
        transmitted += w * (1 - limits.high)
        if lost > 1 - lo or transmitted > hi:
            return False
    return True


def cover(duration_days, systems):
    intervals = [(0.0, duration_days * 86400.0)]
    survivors = []
    rejected = 0
    while intervals:
        a, b = intervals.pop()
        if not all(allowed_window(a, b, delay_constraints()[s]) for s in systems):
            rejected += 1
        elif b - a <= 4:
            if survivors and survivors[-1][1] == a:
                survivors[-1][1] = b
            else:
                survivors.append([a, b])
        else:
            c = (a + b) / 2
            intervals.extend(((c, b), (a, c)))
    return dict(
        days=duration_days,
        systems=systems,
        unresolved_intervals_s=survivors,
        rejected_boxes=rejected,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    r = dict(
        frequency_bound=records.frequency_bound(),
        calibration=records.calibration(),
        internal_source_size=records.source_size(),
        clocks=other_clocks(),
        shared_fraction=fraction.compatibility(),
        one_moment={n: short_prediction(n) for n in ("b1913", "j1757")},
        equal_contact_search=cover(30, ("j0348", "j0737", "b1913", "j1757")),
        experiments=[
            fn()
            for fn in (
                records.b1913_crossing,
                records.b1913_calibrated,
                records.j1757_crossing,
                records.j1757_calibrated,
                material.j0348_report,
                material.j0651_report,
                hot_star.gravity_report,
            )
        ],
    )
    weaker = fraction.compatibility(
        beta=(0.115, 0.125),
        j_mass=0.166,
        j_ratio=11.44,
        hot_radius=0.139,
        eclipse_star=(0.335, 0.558, 0.0377, 0.0142, 1),
    )
    score = survey_record.report()
    weaker["interval_tests"]["j0651_ztf"] = fraction.inside(
        [v * 1e12 for v in weaker["j0651_late_pdot"]], score["bootstrap"]
    )
    r["post_survey_feasibility_example"] = weaker
    r["reserved_survey"] = score
    (args.out / "study.json").write_text(
        json.dumps(r, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
