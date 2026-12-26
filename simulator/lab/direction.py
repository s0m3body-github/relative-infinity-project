"""Fresh angular and lifetime decisions for a controlled replacement of one emission law."""
from math import sqrt

from .contracts import Beam, Measurement
from .models import comoving, laboratory, uniform_lab
from .observation import hemispheres, lifetime, score
from .references import time_dilation
from .solvers import gauss, simpson

LAWS = {"comoving": comoving, "uniform": uniform_lab, "laboratory": laboratory}


def measured(target, prediction):
    result = score(target, prediction)
    linear = 2*(target.stat + target.systematic + prediction.linear_error) - abs(result.signed)
    if prediction.numerical_error and abs(linear) <= prediction.numerical_error:
        raise ArithmeticError("Unresolved linear decision")
    return dict(predicted=prediction.value, signed=result.signed, scale=result.scale,
                margin=result.margin, linear_margin=linear, numerical=prediction.numerical_error,
                verdict="PASS" if result.passed else "GAP")


def angular(gamma, integrate):
    beta = sqrt(1-gamma**-2)
    records = {}
    for key in ("comoving", "uniform"):
        emission = LAWS[key](gamma)
        pos, neg = [hemispheres(emission, integrate, sign) for sign in (1, -1)]
        pooled = (pos["positive"]+neg["positive"])/2
        expected = (1+beta)/2 if key == "comoving" else .5
        errors = [abs(pos["positive"]-expected), abs(neg["negative"]-expected),
                  abs(neg["positive"]-pos["negative"]), abs(pooled-.5)]
        if max(errors) > 1e-9:
            raise ArithmeticError(f"Unresolved orientation control {key}")
        records[key] = dict(forward_beam=pos, reversed_beam=neg, pooled=pooled)
    distance = abs(records["comoving"]["forward_beam"]["positive"]
                   - records["uniform"]["forward_beam"]["positive"])
    return dict(gamma=gamma, fractions=records, distance=distance,
                separated_017=distance > .34, separated_018=distance > .36)


def trial(ion, calibration, solver):
    integrate = {"gauss": gauss, "simpson": simpson}[solver]
    if ion is None:
        return dict(direction=angular(1., integrate), settings=[], flags=[])
    target = Measurement(*ion["lab"])
    direction = angular(ion["gamma"][0], integrate)
    flags = []
    if not direction["separated_017"] or direction["separated_018"]:
        flags.append("angular resolution")
    settings = []
    # Keep the additional published spectroscopy control separate from the three
    # primary and alternate tabulated inputs. Only the rest calibration is reused.
    eq = calibration["Eq10"]
    for key, rest in {**ion["theory"], "Eq10": [eq["rest"], eq["error"]]}.items():
        beam = Beam(*ion["gamma"], *rest)
        predictions = {k: lifetime(beam, law, integrate) for k, law in LAWS.items()}
        predictions["standard"] = time_dilation(beam)
        models = {k: measured(target, p) for k, p in predictions.items()}
        for name, result in models.items():
            prior = calibration[key]["models"]["comoving" if name == "uniform" else name]
            if (prior["pass"] != (result["verdict"] == "PASS")
                    or prior["linear"] != (result["linear_margin"] >= 0)
                    or any(abs(result[k]-prior[k]) >= 1e-7 for k in ("predicted", "signed", "scale"))):
                flags.append(f"{key} {name} transfer")
        a, b = models["comoving"], models["uniform"]
        if max(abs(a[k]-b[k]) for k in ("predicted", "margin", "linear_margin")) >= 1e-7:
            flags.append(key+" lifetime disagreement")
        if key == "19" and abs(a["predicted"]-566.01483748) >= 1e-7:
            flags.append("hydrogen-like lifetime")
        if key in ("19", "14") and models["laboratory"]["verdict"] != "GAP":
            flags.append("lost adverse laboratory vertex")
        settings.append(dict(setting=ion["name"]+"/"+key, unit=ion["unit"], models=models))
    return dict(direction=direction, settings=settings, flags=flags)


def audit(rows):
    flags, comparison = [], {}
    for label in ("rest", "hydrogen", "lithium"):
        x, y = [rows[label+"-"+m] for m in ("gauss", "simpson")]
        error = 0.
        for law in ("uniform", "comoving"):
            for key in ("forward_beam", "reversed_beam"):
                a, b = [v["direction"]["fractions"][law][key] for v in (x, y)]
                error = max(error, abs(a["rate"]/b["rate"]-1), abs(a["positive"]-b["positive"]),
                            abs(a["negative"]-b["negative"]))
        if error > 1e-9:
            flags.append(label+" solvers")
        if label == "rest" and x["direction"]["distance"] > 1e-9:
            flags.append("rest")
        comparison[label] = dict(discrepancy=error, separation=x["direction"]["distance"],
                                 positive={k: v["forward_beam"]["positive"]
                                           for k, v in x["direction"]["fractions"].items()})
    return dict(flags=flags, comparisons=comparison, observations=2,
                calibrations=sum(len(rows[k+"-gauss"]["settings"]) for k in ("hydrogen", "lithium")))
