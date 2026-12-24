"""Freeze the lowest tested passing strength cap and transfer its four coefficients."""

import sys
from .matrix_strength import CAPS
from .matrix_transfer import forecast
from .matrix_cross_target import summary
from .parallel_reductions import parents
from .science import evidence, verdict


if __name__ == "__main__":
    action, source, *args = sys.argv[1:]
    if action == "freeze":
        pk, hs = parents("hydrogen-matrix-strength")
        ds = [f["matrix-strength.json"] for _, f in pk]
        if {d["cap"] for d in ds} != set(CAPS) or any(
            d["source"] != source for d in ds
        ):
            raise ValueError("Missing cap inputs")
        passing = [d for d in ds if d["best"] <= 1]
        chosen = (
            min(passing, key=lambda d: d["cap"])
            if passing
            else min(ds, key=lambda d: d["best"])
        )
        out = dict(
            model=source,
            energy=54.4,
            angular_witness=bool(passing),
            selected_cap=chosen["cap"],
            best={
                "spin-exchange": dict(
                    strengths=chosen["parameters"], score=chosen["best"]
                )
            },
        )
    elif action == "forecast":
        model, e = args
        pk, hs = parents(
            ("hydrogen-strength-freeze", "hydrogen-matrix-detector"),
            revision_group=lambda p: "action" in p,
        )
        fs = {k: v for _, f in pk for k, v in f.items()}
        d = fs["matrix-detector.json"]
        cal = fs["strength-freeze.json"]
        if (d["model"], d["energy"]) != (model, float(e)):
            raise ValueError("Wrong incident beam")
        out = dict(
            source=source,
            selected_cap=cal["selected_cap"],
            angular_witness=cal["angular_witness"],
            **forecast(d, cal, calibration=(source, 54.4)),
        )
    else:
        pk, hs = parents("hydrogen-strength-forecast")
        out = dict(
            source=source,
            results=summary([f["strength-forecast.json"] for _, f in pk], source),
        )
    evidence("strength-" + action, dict(inputs=hs, **out))
    verdict("diagnostic")
