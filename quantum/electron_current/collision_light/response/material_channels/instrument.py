"""Check the nominal angular alignment, symmetric aperture examples and angular integration."""

import json
from math import acos, degrees, pi
from scipy.special import roots_legendre
from . import model, n3, measurements


def run():
    out = {}
    for n in (34, 36):
        checks = {}
        for kind in ("raw", "uniform", "coulomb"):
            g = measurements.calibration(n, kind)
            o = measurements.observations()
            by_angle = {
                x: n3.detector(n, kind, g, x) for x in (28, 29, 29.5, 30, 30.5, 31, 32)
            }
            sizes = {}
            for width in (0.5, 1, 2):
                nodes, weights = roots_legendre(12)
                vals = [n3.detector(n, kind, g, 30 + width * x)["3p"] for x in nodes]
                sizes[width] = sum(a * b for a, b in zip(weights, vals)) / 2
            total = n3.totals(n, kind, g)
            check_direct = {}
            if n == 34 and kind == "coulomb":
                x, w = roots_legendre(160)
                rows = [n3.detector(n, kind, g, degrees(acos(t))) for t in x]
                check_direct = {
                    a: 2 * pi * sum(k * r[a] for k, r in zip(w, rows)) - total[a]
                    for a in ("2s", "2p", "3s", "3p", "3d")
                }
            checks[kind] = {
                "30_deg_3p": {a: v["3p"] for a, v in by_angle.items()},
                "flat_symmetric_half_width_deg": sizes,
                "direct_160_node_integral_minus_projected": check_direct,
                "112_vs_96_waves_max_abs": max(
                    abs(
                        n3.detector(n, kind, g, r["angle_deg"], 96)[r["orbital"]]
                        - n3.detector(n, kind, g, r["angle_deg"])[r["orbital"]]
                    )
                    for r in o
                ),
            }
        out[n] = checks
    return out


if __name__ == "__main__":
    (model.DATA / "instrument.json").write_text(json.dumps(run(), indent=2) + "\n")
