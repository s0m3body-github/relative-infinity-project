"""Measured ion clocks. Recompute the analytic limit separately from the legacy finite grid."""
from math import isclose

from .catalogue import ROOT, read
from .contracts import Beam, Measurement
from .models import comoving, laboratory
from .observation import lifetime, score
from .references import time_dilation
from .solvers import gauss, simpson
from .validation import compare


def compare_model(name, runs, target, saved):
    methods = {}
    for method, forecast in runs.items():
        result = score(target, forecast)
        linear = target.stat + target.systematic + forecast.linear_error
        if forecast.numerical_error and abs(2*linear-abs(result.signed)) <= forecast.numerical_error:
            raise ArithmeticError("Unresolved linear control")
        values = dict(predicted=forecast.value, signed=result.signed, scale=result.scale)
        if (result.passed != saved["pass"] or (abs(result.signed) <= 2*linear) != saved["linear"]
                or not all(isclose(v, saved[k], rel_tol=1e-9, abs_tol=1e-7) for k, v in values.items())):
            raise ValueError(f"Changed ring comparison for {name} via {method}")
        methods[method] = dict(**values, margin=result.margin, allowance=forecast.numerical_error,
                               linear_margin=2*linear-abs(result.signed))
    return dict(verdict="PASS" if saved["pass"] else "GAP", methods=methods)


def clocks(catalogue, study):
    spec, audit = study.spec, study.record["audit"]
    data = read(ROOT/spec["inputs"][0])
    rows = []
    for ion, saved in zip(data["ions"], audit["clocks"], strict=True):
        target = Measurement(*ion["lab"])
        for label, (rest, error) in ion["theory"].items():
            beam = Beam(*ion["gamma"], rest, error)
            predictions = {name: {solver.__name__: lifetime(beam, law, solver)
                                  for solver in (simpson, gauss)}
                           for name, law in (("comoving", comoving), ("laboratory", laboratory))}
            predictions["standard"] = {"time_dilation": time_dilation(beam)}
            models = {k: compare_model(k, v, target, saved[label]["models"][k])
                      for k, v in predictions.items()}
            rows.append(dict(setting=ion["name"] + "/" + label, unit=ion["unit"],
                             measured=target.value, models=models))
    if (len(rows) != 3 or audit["unresolved"] != [6, 0] or audit["count"] != 108
            or audit["refinement"] > 1e-9):
        raise ValueError("Changed angular refinement or missing hard-mode controls")
    return dict(rows=rows, observations=len(data["ions"]), archived_unresolved=audit["unresolved"],
                comparison=compare(catalogue, study, rows, "laboratory", "comoving"))
