"""A separate published sheet-conductance control for the drive material."""

import json
from fractions import Fraction as Q
from math import pi

from simulator.comparison import Reading, Score, paired_report

from .material import INPUT, sheet

Z0 = Q("376.730313412")  # ohms, CODATA 2022


def report():
    t, dt = map(Q, (INPUT["sheet_transmission"], INPUT["reported_absolute_accuracy"]))
    estimate = float(sheet(t).absorbed * 10**6 / Z0)
    optical_range = [float(sheet(ti).absorbed * 10**6 / Z0) for ti in (t + dt, t - dt)]
    reference = pi * (1.602176634e-19) ** 2 / (2 * 6.62607015e-34) * 1e6
    observed, quoted = 61.0, 6.0

    def score(p):
        return Score(
            [p], abs(p - observed) <= quoted, {"residual_microS": p - observed}
        )

    r = paired_report(
        "graphene-drive-conductance",
        "https://doi.org/10.1103/PhysRevLett.101.196405",
        "Predicted sheet conductance within the quoted 6 microsiemens of the independent Mak et al. plateau.",
        "Interband sheet conductance pi e²/(2h)",
        "microsiemens",
        [
            Reading(
                "Substrate-corrected three-sample conductance plateau at 0.5–1.2 eV",
                observed,
                quoted,
            )
        ],
        score(estimate),
        score(reference),
        family="Graphene electrodynamics",
    )
    r.update(
        calibration_source=INPUT["optics_source"],
        calibrated_conductance_range_microS=optical_range,
        transfer_assumption="A common approximately real conductivity across the visible and near-infrared preparations. This measures the optical material response.",
    )
    return r


if __name__ == "__main__":
    case = report()
    print(json.dumps({"preparation": "ideal", "cases": [case]}, indent=2, allow_nan=False))
    raise SystemExit(int(case["status"] != "PASS"))
