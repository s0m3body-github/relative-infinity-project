"""Audit the completed signal replay, including the branch with zero exchange."""
from itertools import product
import math
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from . import integer as m

PARENT = "a40167d12ffb483686f55ccdd42c4e2f"
METRICS = ("signal_error", "abs_flux", "broken", "rewind", "power_bias", "coherent_bias")


def freeze(n, bits):
    # Every width <= h. The ramp has slope <=16. For all m <= 4,
    # t |Q(L)| <= 8 h^(3/2) + h delta/2, s |Q(R)| <= 2 h (sqrt(h)+delta/2).
    # If both round away, induction gives unchanged messages on every ray.
    h, delta = 1.75/n, 2.**(-bits)
    p = h*(8*math.sqrt(h)+delta/2)
    q = 2*h*(math.sqrt(h)+delta/2)
    return dict(max_first=p, max_second=q, half_step=delta/2,
                certified=max(p, q) < delta/2)


def review(data):
    keys = [f"{n}/{layout}/{d}" for n, layout, d in product(m.SIZES, m.LAYOUTS, m.OFFSETS)]
    if (set(data.get("rows", {})) != set(keys) or data["rules"] != list(m.RULES)
            or data["bits"] != list(m.BITS) or data["modes"] != m.MODES.tolist()
            or data["samples"] != m.REPS*len(m.SHARDS)
            or len(data["inputs"]) != len(keys)*len(m.SHARDS)):
        raise ValueError("unexpected study")
    rows = data["rows"]
    summary, cases = {}, {}
    for n in m.SIZES:
        group = [k for k in keys if k.startswith(f"{n}/")]
        outputs = {}
        for metric in METRICS:
            means = np.array([rows[k][metric]["mean"] for k in group])
            se = np.array([rows[k][metric]["se"] for k in group])
            if not np.isfinite(means).all() or not np.isfinite(se).all():
                raise ValueError("missing moments")
            worst = abs(means).max(axis=(0, 3))
            np.testing.assert_array_equal(worst, data["worst_by_resolution"][str(n)][metric])
            if metric == "rewind" and np.any(worst[2:] != 0):
                raise ValueError("failed inverse")
            if metric == "signal_error":
                outputs["rms"] = np.sqrt(worst).tolist()
                outputs["largest_per_mode"] = means.max(axis=0).tolist()
            if n == 512:
                cases[metric] = {}
                for j, rule in enumerate(m.RULES[1:], 1):
                    records = []
                    for i, bits in enumerate(m.BITS):
                        a = abs(means[:, j, i])
                        g, mode = np.unravel_index(a.argmax(), a.shape)
                        row = rows[group[g]]
                        record = dict(mesh=group[g], mode=float(m.MODES[mode]),
                                      mean=float(means[g, j, i, mode]), se=float(se[g, j, i, mode]))
                        if metric in ("power_bias", "coherent_bias"):
                            cols = row[metric.split("_")[0]]["mean"]
                            record.update(reference=cols[0][i][mode], measured_model=cols[j][i][mode])
                        records.append(record)
                    cases[metric][rule] = records
        summary[str(n)] = outputs
    frozen = rows["512/free/5"]
    if any(max(frozen[k]["mean"][2][0]) != 0 for k in ("abs_flux", "rewind", "broken")):
        raise ValueError("inspect inactive rule")
    example = {name:[dict(mean=r["mean"][j][i][1], se=r["se"][j][i][1])
                     for j, i in ((0, 0), (2, 0), (2, 5), (3, 5))]
               for name, r in frozen.items()}
    return dict(bits=data["bits"], rules=data["rules"], samples=data["samples"],
                certificate=freeze(512, 8), summary=summary, extrema=cases,
                example=example, parents_checked=len(data["inputs"]))


if __name__ == "__main__":
    from rip_queue.parallel_reductions import parents
    from . import test_integer_audit
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_integer_audit)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise ValueError("audit tests")
    packets, hashes = parents("capacity-integer-score")
    if set(hashes) != {PARENT}:
        raise ValueError("wrong evaluation")
    evidence("audit", dict(review(packets[0][1]["readings.json"]), inputs=hashes))
    verdict("diagnostic")
