"""Necessary numerical inequalities for the convexity proof, using dilation.json."""
from fractions import Fraction as Q
import json
from pathlib import Path
from edges import exp_lower, trig


def ensure(ok, text):
    if not ok:
        raise ArithmeticError(text)


def constants(data):
    ensure(data["verified"] and not data["flags"] and data["scale"] == 10**8, "certificate")
    for group in ("fine","coarse"):
        row = data[group]
        ensure(row["shift_hi"] < 7*data["scale"] and row["shift_lo"] > 0, "offset range")
        ensure(row["aligned_hi"] < 32*data["scale"], "central cost")
    # Visibility encloses .238 < a < .251 and |h| < .085.
    low, high = Q(".23"), Q(".26")
    ensure(trig(Q(".238"),1,3) > low and Q(".251")*Q("1.004") < high, "kappa")
    def lower_tanh(t):
        e = exp_lower(2*t)
        return (e-1)/(e+1)
    ensure(lower_tanh(22*low) > Q(100,101), "coth")
    ensure(lower_tanh(4*low) > Q(1,2) and lower_tanh(28*low) > Q(".99"), "tails")
    ensure(2*low*(Q("1.01")-Q(".5")-Q(".99")) < -Q(1,9), "peak")
    ensure(2*high*(Q("2.01")+Q(11,9)) < 2, "slope difference")
    floor = Q(1,6*23*25**2)
    result = {}
    for group in ("fine","coarse"):
        shift = Q(data[group]["shift_lo"],data["scale"])
        excess = floor*shift**2/32
        result[group] = dict(shift=str(shift), excess=str(excess), lower=float(2+excess))
    return dict(curvature=str(floor), bounds=result)


if __name__ == "__main__":
    data = json.loads((Path(__file__).parent/"data/dilation.json").read_text())
    print(json.dumps(constants(data),indent=2))
