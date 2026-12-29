"""Identify the independent rates, exhibit exact aliases and contest the lifetime law."""
from fractions import Fraction as F
from itertools import product

from .batch import plain, submit, tests
from .rates import LIVE, EVENT, HALF, alias, infer, mixture, observation, reports, calibration

ONE = F(1)
BASE = (F(3, 4), F(7, 8), F(4, 5), F(499, 500))
WORLDS = [BASE, (ONE,)*4, (F(1, 8), F(1, 4), HALF, F(1, 8))]
WORLDS += list(product((F(1, 4), HALF, ONE), (HALF, F(7, 8)),
                       (HALF, ONE), (F(4, 5), ONE)))
PARTS = [s+str(i) for s in "ra" for i in range(len(WORLDS))]+["z"+str(i) for i in range(4)]


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.diagnosis.test_rates")
    index = int(k[1:])
    flags = []
    if k.startswith("z"):
        v = list(BASE)
        v[index] = F(0)
        other = list(v)
        replace = 0 if index != 0 else 1
        other[replace] = HALF
        for bit in ("J", "D", "C", "M"):
            x, y = reports(v, bit), reports(other, bit)
            if x != y or infer(bit, x)["values"] is not None:
                flags.append(bit)
        return plain(dict(flags=flags, point=v, alternate=other))
    world = WORLDS[index]
    a, d, r, u = world
    if k.startswith("a"):
        z = alias(world)
        h = z["distance"]
        if h <= 0 or h != z["parity"]["D"] or h != 16*z["parity"]["J"]:
            flags.append("contrast")
        if h != max(z["parity"].values()) or z["parity"]["C"] != 0:
            flags.append("cut")
        if h != (F(49, 64)**4)*a*d*d*(r*u)**4*F(3, 32):
            flags.append("magnitude")
        return plain(dict(flags=flags, world=world, **z))
    data = {}
    for bit in ("C", "J", "D", "M", "MJ"):
        obs = reports(world, bit)
        if obs != reports(world, bit, True):
            flags.append("preset")
        z = infer(bit, obs)
        if z["store"] != u*u:
            flags.append("store")
        if bit == "C":
            if z["values"] is not None:
                flags.append("gate")
            continue
        if not z["valid"] or z["values"] != (a, d, r*r, u*u):
            flags.append(["inverse", bit])
        pos, neg = observation(world, (0, 3), bit)
        if z["third"] != (pos-neg)/(pos+neg):
            flags.append("withheld")
        wrong = mixture(world, bit)
        contrast = calibration(bit)[1]
        if wrong["residual"] != contrast**2*a*(r*u)**2*d**3/24:
            flags.append("deviation")
        data[bit] = dict(reports=obs, challenge=wrong)
    return plain(dict(flags=flags, world=world, data=data, live=EVENT*LIVE**4))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for i in (0, 1, 2):
        x = rows["a"+str(i)]
        report[i] = {k: float(F(x[k])) for k in ("accuracy", "distance", "extra_per_birth")}
        report[i]["best"] = [s for s, w in x["parity"].items() if w == x["distance"]]
    adverse = {bit: [i for i in range(len(WORLDS))
                     if not rows["r"+str(i)]["data"][bit]["challenge"]["valid"]]
               for bit in ("J", "D", "M", "MJ")}
    return dict(flags=flags, tests=rows["tests"]["tests"], settings=len(PARTS),
                examples=report, infeasible=adverse)


if __name__ == "__main__":
    submit("faultrates", PARTS, ["access-plan.md", "rates-plan.md", "parity-plan.md",
                                "copy.py", "route.py", "rates.py", "test_rates.py"], evaluate, review)
