"""Can one energy-independent intensity gain repair the absolute 2p supply and the measured quench yields?"""

import json
from ..angular_exchange import primary
from ..material_channels import measurements, n3
from . import quench
from .contact import DATA


def intersection(limits):
    return [max(v[0] for v in limits), min(v[1] for v in limits)]


def result(count):
    kind = "mixed"
    strength = measurements.calibration(count, kind)
    qp = n3.totals(count, kind, strength)["2p"]
    direction = n3.detector(count, kind, strength, 100)
    total = direction["2p"] + direction["2s"]
    observed = next(q for q in primary.points("summed") if q.angle == 100)
    summed = [(observed.observed + s * observed.two_sd) / total for s in (-1, 1)]
    p = [x / qp for x in (2.55, 3.03)]
    bounds = []
    wide = []
    per_energy = []
    for q, r in zip(
        quench.observations(), quench.predictions(count, kind, strength), strict=True
    ):
        low, high = 2 * q["low"] - q["observed"], 2 * q["high"] - q["observed"]
        pad = 3 * q["extraction"]
        prediction = r["quench"]
        interval = [low / prediction, high / prediction]
        outer = [(low - pad) / prediction, (high + pad) / prediction]
        bounds.append(interval)
        wide.append(outer)
        per_energy.append(dict(energy=q["energy"], interval=interval, outer=outer))
    heat = intersection(bounds)
    outer = intersection(wide)
    return dict(
        p_integral=p,
        angular_sum=summed,
        quench=heat,
        quench_pixel_outer=outer,
        per_energy=per_energy,
        relative_p_to_quench_minimum=p[0] / heat[1],
        relative_p_to_quench_pixel_minimum=p[0] / outer[1],
    )


if __name__ == "__main__":
    (DATA / "gain.json").write_text(
        json.dumps({n: result(n) for n in (34, 36)}, indent=2, allow_nan=False) + "\n"
    )
