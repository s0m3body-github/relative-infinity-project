"""Use each exterior across Solar, S2, Sagittarius A* and M87 records."""

import sys
import numpy as np
from itertools import product
from gravity.spherical_collapse.exchange import shadow, contacts
from gravity.compact_binary.strong_fall.moving_shell import m87
from gravity.solar_deflection import records
from gravity.orbits.s2_redshift.centre import field, dynamics as d
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import closure

LAWS = (*closure.LAWS, "alternating")
CASES = closure.joint.CASES
FINE = 336


def levels(law):
    return (*closure.LEVELS, FINE) if law == "alternating" else (FINE,)


def static():
    m = m87.report()
    profiles = m["published_angular_curves"]
    late = m["late_ring_check"]
    out = {}
    for law in LAWS:
        z = field.controls(law)
        z["stars"] = records.star_report(z["gamma"])["comparison"]["points"]
        excess = z["shadow"][0]["excess"]
        z["sgr"] = all(k["inside"] for k in z["shadow"])
        z["m87_profiles"] = {}
        for name in ("combined", "2017", "2018"):
            quant = profiles[name]["fractional_excess_quantiles"]
            z["m87_profiles"][name] = dict(
                signed=excess - quant[3],
                inside=quant[0] <= excess <= quant[-1],
                quantiles=quant,
            )
        z["m87"] = z["m87_profiles"]["combined"]["inside"]
        z["m87_late"] = [
            dict(
                date=x["date"],
                method=x["reduction"],
                observed=x["diameter_uas"],
                spread=x["reported_spread_uas"],
                signed=late["stellar_scale_uas"]
                * late["adopted_emission_factor"]
                * (1 + excess)
                - x["diameter_uas"],
            )
            for x in late["dates"]
        ]
        z["m87_one_percent_sensitivity"] = profiles["combined"][
            "interval95_with_one_percent_arbitrary_mass"
        ]
        out[law] = z
    return out


def predict(law, case, n):
    if n not in levels(law):
        raise ValueError("Wrong quadrature")
    z = closure.forecast(law, case, n, 0, 100)
    # First-order delay convention as in the paired stellar runs.
    if law == "alternating":
        from gravity.orbits.s2_redshift import joint

        a = joint.configuration(case)
        x = np.asarray(z["state"]["orbit"])
        t = a.dates
        z["matched_gr_max"] = [
            float(np.max(abs(p - q)))
            for p, q in zip(d.traces(law, x, t, 2e-12), d.traces("gr", x, t, 2e-12))
        ]
    return z


def join(packets):
    expected = {
        (law, case, n) for law, case in product(LAWS, CASES) for n in levels(law)
    }
    results = {}
    for p, f in packets:
        a = f["common.json"]
        key = (a["law"], a["case"], a["n"])
        if (
            key not in expected
            or any(a[k] != v for k, v in p.items())
            or a["theta"] != a["state"]["theta"]
            or a["offset"] != 0
            or a["screen"] != 100
        ):
            raise ValueError("Mismatched exterior")
        expected.remove(key)
        compact = {k: v for k, v in a.items() if k != "scores"}
        compact["tables"] = {
            k: {i: v for i, v in row.items() if i != "triangles"}
            for k, row in a["scores"].items()
        }
        results["/".join(map(str, key))] = compact
    if expected:
        raise ValueError("Missing transfer")
    alt = shadow.critical_curve(contacts.ALTERNATING)[-1]
    grouped = shadow.critical_curve(contacts.GROUPED)[-1]
    return dict(
        exteriors=static(),
        paired=results,
        contact_intervals=dict(
            alternating=[float(alt.low), float(alt.high)],
            grouped=[float(grouped.low), float(grouped.high)],
        ),
        primary=closure.r.HOLD,
    )


def main(action, *args):
    if action == "read":
        evidence("common", predict(*args[:2], int(args[2])))
    elif action == "score":
        packets, hashes = parents("grsr-common")
        evidence("exteriors", dict(join(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
