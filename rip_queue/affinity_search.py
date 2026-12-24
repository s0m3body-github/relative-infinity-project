"""Independently constrained laws for angular and spin-sensitive radial transfer."""

import sys
from .matrix_search import COUPLING_CONTROLS, search
from .matrix_cross_target import robust, summary, ROBUST
from .matrix_transfer import freeze, forecast
from .parallel_reductions import parents
from .science import evidence, verdict


def run(stage, args):
    if stage == "fit":
        model, e, family, b = args
        pk, hs = parents("hydrogen-matrix-detector")
        ((p, f),) = pk
        d = f["matrix-detector.json"]
        if (d["model"], d["energy"]) != (model, float(e)):
            raise ValueError("Incorrect calibration")
        out = search(d, family, int(b))
    elif stage == "joint":
        family, b = args
        pk, hs = parents(
            ("hydrogen-affinity-freeze", "hydrogen-matrix-detector"),
            revision_group=lambda p: "action" in p,
        )
        ds = [f["matrix-detector.json"] for p, f in pk if "action" not in p]
        seeds = [f["affinity-freeze.json"] for p, f in pk if "action" in p]
        if {s["model"] for s in seeds} != ROBUST | {"12"} or any(
            s["energy"] != 54.4 for s in seeds
        ):
            raise ValueError("Wrong witness seeds")
        out = robust(ds, seeds, family, int(b))
    elif stage == "freeze":
        model, e = args
        name = "joint" if model == "joint" else "fit"
        pk, hs = parents("hydrogen-affinity-" + name)
        out = freeze(
            [f["affinity-" + name + ".json"] for _, f in pk],
            model,
            float(e),
            COUPLING_CONTROLS,
        )
    elif stage == "transfer":
        source, model, e = args
        pk, hs = parents(
            ("hydrogen-affinity-freeze", "hydrogen-matrix-detector"),
            revision_group=lambda p: "action" in p,
        )
        fs = {k: v for _, f in pk for k, v in f.items()}
        d = fs["matrix-detector.json"]
        if (model, float(e)) != (d["model"], d["energy"]):
            raise ValueError("Wrong detector")
        cal = ("34", 100.0) if source == "calibration" else (source, 54.4)
        out = dict(
            source=source, **forecast(d, fs["affinity-freeze.json"], calibration=cal)
        )
    else:
        (source,) = args
        pk, hs = parents("hydrogen-affinity-transfer")
        out = dict(
            source=source,
            results=summary([f["affinity-transfer.json"] for _, f in pk], source),
        )
    evidence("affinity-" + stage, dict(inputs=hs, **out))
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1], sys.argv[2:])
