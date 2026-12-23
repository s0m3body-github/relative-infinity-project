"""Small independent reading replay, installed as simulator.replay_world."""
import argparse
from fractions import Fraction as F
import json
from math import isclose, sqrt
from pathlib import Path

from simulator.world import Frame, Orbit


def predictions(preparations):
    # This function gets no observed signals, pass limits or reference values.
    out = {}
    for key,p in preparations["orbits"].items():
        orbit = Orbit(*p["masses_s"],p["period_s"],p["eccentricity"])
        out[key] = orbit.rate()*p["units"]+p["external_correction"]
    h = preparations["lift"]
    R = F(h["radius_m"])
    mass = F(h["gravity"])*R**2/299792458**2
    def at(r):
        x = mass/r
        u = x
        for _ in range(4):
            u = x*Frame(u).rod
        return Frame(u)
    out["raised-clock"] = 1.e17*at(R+F(h["height_m"])).shift_from(at(R))
    # Locate the minimum of the impact parameter using only the ray speed.
    lo,hi = .01,1.99
    def impact(u):
        return 1/(u*Frame(u).speed)
    for _ in range(96):
        a,b = (2*lo+hi)/3,(lo+2*hi)/3
        if impact(a)<impact(b):
            hi = b
        else:
            lo = a
    out["sgr-a-shadow-size"] = impact((lo+hi)/2)/(3*sqrt(3))-1
    return out


def replay(inputs):
    forecast = predictions(inputs["preparations"])
    if forecast.keys()!=inputs["checks"].keys():
        raise ValueError("incomplete set of readings")
    rows = []
    for case,y in forecast.items():
        v = inputs["checks"][case]
        if not isclose(y,v["expected"],rel_tol=1.e-11,abs_tol=1.e-12):
            raise ArithmeticError("changed prediction for "+case)
        for label,obs,standard in v["observations"]:
            rows.append(dict(case=case,setting=label,unit=v["unit"],prediction=y,
                        observed=obs,residual=y-obs,reference=standard,reference_residual=standard-obs))
    return rows


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json",action="store_true")
    args = parser.parse_args()
    readings = replay(json.loads(Path(__file__).with_name("world_inputs.json").read_bytes()))
    if args.json:
        print(json.dumps(readings,indent=2,allow_nan=False))
    else:
        print("Signed residuals are prediction minus observation. Range decisions are in scores.json.")
        print(f'{"Case":<27} {"Prediction":>13} {"Observed":>13} {"Residual":>13} {"GR residual":>13}')
        for v in readings:
            print(f'{v["case"]:<27} {v["prediction"]:13.7g} {v["observed"]:13.7g} '
                  f'{v["residual"]:13.7g} {v["reference_residual"]:13.7g}  {v["unit"]}  {v["setting"]}')
