"""Recompute the rays by direct minimization. Uses neither the field routine nor SciPy."""
import csv
from decimal import Decimal as D, localcontext
import json
from pathlib import Path

HERE = Path(__file__).parent
LOADS = {"one": (1,), "two": (1,1), "four": (1,1,1,1), "unequal": (3,1)}


def impact(clock, ruler):
    def objective(x):
        if clock == "checks":
            rate = (1-x/2)**2
        elif clock == "limit":
            rate = (-x).exp()
        else:
            blocks = LOADS[clock]
            rate = D(1)
            for block in blocks:
                rate *= (2*sum(blocks)-x*block)/(2*sum(blocks)+x*block)
        scale = (1+x/2)**2 if ruler == "harmonic" else 1/rate
        return scale/(x*rate)

    # All tested objectives decrease and then increase. Neither endpoint is sampled.
    left, right = D(0), D(1)
    for _ in range(125):
        a, b = (2*left+right)/3, (left+2*right)/3
        if objective(a) < objective(b):
            right = b
        else:
            left = a
    return objective((left+right)/2)


def compare():
    with localcontext() as ctx:
        ctx.prec = 60
        grid = json.loads((HERE / "results/grid.json").read_text(), parse_float=D)
        rays = {(c,r): impact(c,r) for c in [*LOADS, "limit", "checks"]
                for r in ("harmonic", "inverse")}
        baseline = 3*D(3).sqrt()
        for key, exact in [(("one","harmonic"),baseline), (("limit","inverse"),2*D(1).exp()),
                           (("one","inverse"),(11+5*D(5).sqrt())/4)]:
            if abs(rays[key]-exact) > D("1e-38"):
                raise ValueError(key)
        with (HERE / "data/sgra.csv").open() as f:
            priors = {row["prior"]:(D(row["credible68_low"]),D(row["credible68_high"]))
                      for row in csv.DictReader(f)}
        result = {}
        for (c,r), b in rays.items():
            key = c+"/"+r
            if abs(b-grid[key]["impact"]) > D("2e-13"):
                raise ValueError(key)
            if c != "checks" and not rays["limit",r] <= b <= rays["one",r]:
                raise ValueError("outside family bounds")
            delta = D(0) if (c,r) == ("one","harmonic") else b/baseline-1
            # Table 2 prints both location and error to 0.01. Allow 0.005 on each.
            eps = D("0.01")
            def status(lo, hi):
                if lo+eps <= delta <= hi-eps:
                    return "inside"
                if delta < lo-eps or delta > hi+eps:
                    return "outside"
                return "rounding-sensitive"
            result[key] = {"excess":str(delta), "critical":str(b),
                           "rounding":{k:status(*v) for k,v in priors.items()}}
        if set(result) != set(grid):
            raise ValueError("grid has extra entries")
        return result


if __name__ == "__main__":
    print(json.dumps(compare(),indent=2))
