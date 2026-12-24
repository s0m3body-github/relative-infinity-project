"""Upper bounds on the 20 degree 2p yield with arbitrary low angular waves."""

from fractions import Fraction

import numpy as np

from . import approach_laws as laws
from . import return_bounds
from .data import sha

# Positive integer weights on the original Williams rows. Row 16 locates the
# 20 degree 2p detector only. Its direct absolute scale never enters the proofs.
SHORT = (
    (5, "upper", 17343),
    (6, "lower", 14088),
    (15, "lower", 113),
    (16, "test", 8302),
    (19, "upper", 11418),
    (34, "upper", 19368),
    (48, "upper", 6284),
    (52, "lower", 41197),
    (54, "lower", 15274),
    (61, "upper", 1105),
    (62, "lower", 6253),
    (63, "lower", 5503),
    (64, "upper", 5440),
    (65, "upper", 2604),
)
SHAPE = (
    (6, "upper", 130),
    (8, "lower", 10),
    (16, "test", 129),
    (19, "upper", 155),
    (40, "upper", 247),
    (48, "upper", 105),
    (52, "lower", 515),
    (61, "upper", 2),
    (62, "upper", 10),
    (63, "lower", 34),
    (64, "lower", 94),
    (67, "upper", 7),
)
# Rows 69 and 70 are necessary bounds derived from the normalized 2p
# readings and the Williams integral. They add no independent observations.
THROUGH_THREE = (
    (8, "upper", 88191),
    (15, "lower", 35),
    (19, "upper", 94266),
    (40, "upper", 148894),
    (48, "upper", 40164),
    (52, "lower", 324088),
    (54, "lower", 323858),
    (61, "upper", 349),
    (62, "lower", 1059),
    (64, "upper", 5328),
    (65, "lower", 10391),
    (66, "lower", 78437),
    (67, "upper", 2452),
    (16, "test", 58378),
    (69, "upper", 126616),
    (70, "lower", 70436),
)


def certificate(weights, last, limit, tolerance, last_j=2):
    return {
        "last_j": last_j,
        "first": 20,
        "last": last,
        "limit": limit,
        "amplitude_error": tolerance,
        "terms": [{"row": i, "side": s, "weight": w} for i, s, w in weights],
    }


def measured(rows, channel, angle):
    (r,) = [r for r in rows if r["angle"] == angle and r["channel"] == channel]
    if not (r["priority"] and 0 < r["lower"] <= r["reference"] <= r["upper"]):
        raise ValueError("Expected a positive calibrated reference pass")
    return {
        k: Fraction(str(round(r[k], 12)))
        for k in ("lower", "observed", "upper", "reference")
    }


def product_bands(rows):
    integral = measured(rows, "integral", None)
    for angle in (60, 80):
        h = measured(rows, "p_over_Q", angle)
        products = {k: float(integral[k] * h[k]) for k in h}
        yield {
            "angle": angle,
            "channel": "two_p",
            "panel": "derived h times Q",
            "bars": 1,
            "reference": products.pop("reference"),
            "data": products,
        }


def requirements(rows):
    def endpoint(channel, angle, side):
        return measured(rows, channel, angle)[side]

    h = endpoint("p_over_Q", 20, "lower")
    return (
        h * endpoint("integral", None, "lower"),
        h * endpoint("two_p", 60, "lower") / endpoint("p_over_Q", 60, "upper"),
    )


def verify(detector, williams, rows):
    if len(williams) != 69:
        raise ValueError("Expected the original Williams panel")
    record = dict(detector, rows=williams, sectors=[])
    cuts = [
        certificate(SHORT, 90, 1.02, 1.0e-6),
        certificate(SHAPE, 120, 0.97, 1.0e-5),
    ]
    checks = [
        return_bounds.verify_bound(record, cut, test=(20, "two_p"), required=required)
        for cut, required in zip(cuts, requirements(rows), strict=True)
    ]
    record["rows"] = [*williams, *product_bands(rows)]
    checks.append(
        return_bounds.verify_bound(
            record,
            certificate(THROUGH_THREE, 120, 1.052, 1.0e-7, last_j=3),
            test=(20, "two_p"),
            required=requirements(rows)[0],
        )
    )
    return checks


def replay(folder, interior):
    results = {}
    for n in (34, 36, 12):
        for j in laws.SECTORS:
            name = laws.approach.name(n, 54.4, j)
            if sha(folder / name) != interior["inputs"][name]:
                raise ValueError(f"Different packet {name}")
        packets = laws.load(folder, n, 54.4)
        det = laws.Detector(n, 54.4, packets)
        rows = [
            {
                k: r[k]
                for k in ("angle", "channel", "panel", "data", "bars", "reference")
            }
            for r in det.det.rows
        ]
        if n == 34:
            williams = rows
        elif rows != williams:
            raise ValueError("Different Williams data")
        for law, fit in interior["calibrations"].items():
            rule = law if law != "bare" else laws.RULES[0]
            z, defect = laws.changes(packets, rule, [fit["strength"]])
            amps = det.amplitudes(z)[0]
            detector = {
                "angles": det.det.angles,
                "speed": det.det.speed.tolist(),
                "energy": 54.4,
                "base": np.stack([amps.real, amps.imag], axis=-1).tolist(),
            }
            independent = return_bounds.Detector(dict(detector, sectors=[]), rows)
            y = independent.predict("spin-matrix", np.zeros(11))[0]
            y0 = interior["beams"][f"{n}-54.4"]["scores"][law]["prediction"][: len(y)]
            np.testing.assert_allclose(y, y0, atol=1.0e-9, rtol=0)
            results[f"{n}-{law}"] = {
                "detector": detector,
                "detector_error": float(max(abs(y - y0))),
                "flux_defect": defect,
                "allowances": verify(detector, rows, interior["measurements"]["54.4"]),
            }
    return williams, results
