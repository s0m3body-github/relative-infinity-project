"""Frozen comparisons with and without a use for the fault diagnosis."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .route import experiment, check_values, fidelity
from ..calibration.reset import B, HALF
from ..reliance.channel import CORRECT, EVENT

MODES = {"f": "full", "j": "hit", "l": "life", "n": "mute"}
U = (F(0), HALF, F(4, 5), F(19, 20), F(99, 100), F(997, 1000),
     F(499, 500), F(999, 1000), F(1))
PRIORS = (F(0), F(1, 4), F(49, 100), F(4999, 10000), F(5001, 10000),
          F(51, 100), F(3, 4), F(1))
CASES = {s+str(i): (m, u, 18, HALF) for s, m in MODES.items() for i, u in enumerate(U)}
CASES.update({"p"+str(i): ("full", U[6], 18, p) for i, p in enumerate(PRIORS)})
CASES.update({s+str(h): ("full", u, h, HALF) for s, u in zip("abc", (U[2], U[4], U[6]))
              for h in range(13, 23) if h != 18})
PARTS = list(CASES)


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.diagnosis.test_route",
                     "foundations.agency.calibration.test_lag")
    mode, u, h, p = CASES[k]
    x = experiment(mode, u, h, p)
    flags = []
    orig = x["bare"]
    if orig["near"] != orig["adapt"] or orig["near"] < CORRECT*B**(h+3):
        flags.append("timing")
    if x["fault_accuracy"][0] != max(p, 1-p) or x["fault_accuracy"][0] > x["fault_accuracy"][1]:
        flags.append("cause")
    r, z = x["sleeve"], x["release"]
    good = max(p, 1-p)
    blind = CORRECT*good + (1-good)*fidelity(u, "I", "E")
    x["skip"] = x.pop("no_test")*blind
    if r["near"] != orig["near"]*blind/CORRECT:
        flags.append("adjacent")
    if z["adapt"] < r["adapt"] or z["far"] != r["far"]:
        flags.append("opportunity")
    for item in (r, z):
        if item["adapt"] < max(item["blind"], item["fixed"]):
            flags.append("feedback")
        if (p in (0, 1) or mode == "mute" or u in (0, 1)) and item["adapt"] != item["blind"]:
            flags.append("no information")
    if k == "f6":
        for release, result in ((False, r), (True, z)):
            if result["adapt"] != check_values(h, u, p, mode, release):
                flags.append("excess")
    for section in ("bare", "sleeve", "release"):
        row = x[section]
        row["birth"] = EVENT*row["adapt"]
        if k not in ("f6", "f2", "p0", "p7"):
            del row["program"], row["replay"]
    return plain(dict(flags=flags, mode=mode, u=u, h=h, prior=p, **x))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    flag_cases = {}
    for key in ("sleeve", "release"):
        values = {k: rows[k][key] for k in PARTS}
        flag_cases[key] = {field: [k for k, r in values.items() if F(r["adapt"]) > F(r[field])]
                           for field in ("fixed", "blind")}
        flag_cases[key]["skip"] = [k for k, r in values.items() if F(r["adapt"]) > F(rows[k]["skip"])]
    result = {}
    for label in ("bare", "sleeve", "release"):
        x = rows["f6"][label]
        v = F(x["adapt"])
        result[label] = dict(idle=x["idle"], value=float(v), per_birth=float(EVENT*v),
                             excess={k: float(v-F(x[k])) for k in ("near", "far", "blind") if k in x})
    if not (F(rows["f6"]["sleeve"]["adapt"]) > F(rows["f6"]["sleeve"]["fixed"])):
        flags.append("registered timing")
    return dict(flags=flags, tests=rows["tests"]["tests"], settings=len(PARTS),
                strict=flag_cases, reference=result)


if __name__ == "__main__":
    submit("faulttime", PARTS, ["route.py", "test_route.py", "../calibration/test_lag.py"],
           evaluate, review)
