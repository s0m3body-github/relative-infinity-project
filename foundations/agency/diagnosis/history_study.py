"""Look for a difference between information and a correct protective action."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .history import history, posterior_change
from ..calibration.reset import HALF, readings

SENSORS = {"f": "full", "j": "hit", "l": "life", "n": "mute"}
RELIABILITY = (F(0), HALF, F(4, 5), F(19, 20), F(499, 500), F(1))
PRIORS = (HALF, F(2, 5), F(3, 5), F(4999, 10000), F(5001, 10000))
CASES = {s+str(i)+str(j): (sensor, u, p)
         for s, sensor in SENSORS.items() for i, u in enumerate(RELIABILITY)
         for j, p in enumerate(PRIORS) if j == 0 or (0 < u < 1 and s != "n")}
PARTS = list(CASES)


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.diagnosis.test_history")
    mode, u, p = CASES[k]
    flags = []
    data = {}
    change = posterior_change(mode, u) if p == HALF else None
    if p == HALF and (change > 0) != (0 < u < 1 and mode != "mute"):
        flags.append("probability")
    scale = sum(abs(a-b) for _, (a, b, _) in readings(mode))/(2*F(1792))
    for slots in range(3, 7):
        row = history(mode, u, p, slots)
        if not (row["adaptive"] >= row["fixed"] >= row["edges"] >= max(p, 1-p)):
            flags.append(["order", slots])
        if p == HALF:
            cut = HALF + (u**2-u**(2*(slots-1)))*scale**2/8
            if row["edges"] != cut or (slots == 3 and row["adaptive"] != cut):
                flags.append(["edges", slots])
        data[slots] = row
    return plain(dict(flags=flags, mode=mode, u=u, prior=p, change=change, data=data))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for h in "3456":
        eq = [k for k in PARTS if k.endswith("0")]
        diff = [k for k in PARTS if k not in eq]
        def gain(k, col):
            v = rows[k]["data"][h]
            return F(v["adaptive"])-F(v[col])
        report[h] = dict(equal_priors=sum(gain(k, "edges") > 0 for k in eq),
                         unequal_priors=sum(gain(k, "edges") > 0 for k in diff),
                         vs_fixed=sum(gain(k, "fixed") > 0 for k in PARTS),
                         strict=[k for k in eq if gain(k, "edges") > 0],
                         unequal_example=next((k for k in diff if gain(k, "edges") > 0), None),
                         feedback_example=next((k for k in PARTS if gain(k, "fixed") > 0), None),
                         reference={z: float(F(rows["f40"]["data"][h][z]))
                                    for z in ("edges", "fixed", "adaptive", "setup", "lift")})
    return dict(flags=flags, tests=rows["tests"]["tests"], settings=len(PARTS),
                summary=report, risk_drop=float(F(rows["f40"]["change"])))


if __name__ == "__main__":
    submit("faultpath", PARTS, ["access-plan.md", "route.py", "history.py",
                               "test_history.py"], evaluate, review)
