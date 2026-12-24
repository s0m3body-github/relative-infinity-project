"""Evaluate the frozen public calibration with only the local material function replaced."""
import csv
import json
import math
from pathlib import Path
import shutil

from repo.publication import run_clock
from . import laws

BASE = run_clock.HERE/"clock_case"


def forecast(name):
    if name in laws.REUSE:
        grid = json.loads((BASE/"results/grid.json").read_text())
        record = grid[laws.REUSE[name]]
        origin = "clock-ruler/"+laws.REUSE[name]
    else:
        root = run_clock.assemble()
        folder = root/"gravity/orbits/clock_case"
        shutil.copyfile(Path(laws.__file__),folder/"support.py")
        # Operate only on a temporary copy. Keep the fit, star, control
        # calibrations, accuracy guard and archived error distributions intact.
        src = (folder/"stellar.py").read_text()
        old = "from .optics import field, summary"
        if src.count(old)!=1:
            raise ValueError("the clock comparison interface changed")
        replacement = """from . import support

def field(clock,ruler,u):
    if ruler != 'derived':
        raise ValueError(ruler)
    if np.ndim(u)==0:
        return support.field(clock,float(u))
    return np.array([support.field(clock,float(v)) for v in u]).T

def summary(clock,ruler):
    u,impact = support.critical(clock)
    return dict(clock=clock,ruler=ruler,impact=impact,critical_u=u)
"""
        (folder/"linked.py").write_text(src.replace(old,replacement))
        record = json.loads(run_clock.launch("gravity.orbits.clock_case.linked",name,"derived",cwd=root))
        origin = "new early fit"
    u,impact = laws.critical(name)
    difference = laws.direct_error(name)
    if difference>2e-12 or abs(record["impact"]-impact)>2e-12 or abs(record["critical_u"]-u)>2e-12:
        raise ArithmeticError("ray disagreement")
    delta = impact/(3*math.sqrt(3))-1
    priors = {}
    with (BASE/"data/sgra.csv").open() as stream:
        for r in csv.DictReader(stream):
            lo,hi = float(r["credible68_low"]),float(r["credible68_high"])
            priors[r["prior"]] = dict(within68=lo<=delta<=hi,shift=delta-float(r["delta"]),
                                     low=lo,high=hi,near_rounding=min(abs(delta-hi),abs(delta-lo))<=.005)
    variants = {}
    with (BASE/"data/shadow_variants.csv").open() as stream:
        for r in csv.DictReader(stream):
            key = "/".join(r[k] for k in ("reconstruction","prior","emission_calibration"))
            dx = delta-float(r["mean"])
            variants[key] = dict(shift=dx,within68=-float(r["minus68"])<=dx<=float(r["plus68"]))
    if len(variants)!=22 or set(priors)!={"Keck","VLTI"}:
        raise ValueError("missing image controls")
    if name in laws.REUSE and (record["default"]!={k:v["within68"] for k,v in priors.items()} or
                               record["alternates"]!={k:v["within68"] for k,v in variants.items()}):
        raise ValueError("changed image control")
    return dict(name=name,origin=origin,record=record,direct_error=difference,
                shadow_delta=delta,priors=priors,variants=variants,
                beta=1.,gamma=1.,mercury_signed_beta=2.7e-5,mercury_within_two=True)
