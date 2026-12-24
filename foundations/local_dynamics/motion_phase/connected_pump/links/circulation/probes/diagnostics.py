"""Read a fixed subset of completed trials while long transfer jobs continue."""
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import compare, environment

if __name__=="__main__":
    packets, hashes = parents(("contact-map-first","contact-map-controls","contact-predict",
                               "contact-predict-check"), lambda p:"level" if "arm" in p and "drive" in p else "map")
    grid, hold = {}, {}
    for p, files in packets:
        if "map.json" in files:
            row = files["map.json"]
            if row["ms"]!="2.5" or any(row[k]!=p[k] for k in p):
                raise ValueError("unmatched drive")
            grid.setdefault(row["level"],{})[row["arm"]] = row["last"]
        else:
            row = files["return.json"]
            if row["drive"]!="5" or row["arm"]!="store" or row["cycles"]!=2 or row["wait"]!=0:
                raise ValueError("unregistered prediction")
            hold[row["level"]] = {m: environment.measured("5",row[m]["image"])
                                  for m in compare.METHODS}
    if set(hold)!={"small","nominal","half"} or set(grid)!={"coarse","middle","time","tight","fine"}:
        raise ValueError("incomplete subset")
    checks = {}
    for label, rows in grid.items():
        checks[label] = {}
        for arm in ("pre","post"):
            for m in compare.METHODS:
                y = rows[arm][m]
                checks[label][arm+"-"+m] = dict(
                    shift={k:rows[arm+"Shift"][m][k]-y[k] for k in compare.KEYS},
                    mirror={k:rows[arm+"Mirror"][m][k]+(-1 if k.startswith("band") else 1)*y[k]
                            for k in compare.KEYS},
                    reverse={k:rows[arm+"Back"][m][k] for k in compare.KEYS})
    evidence("checks",dict(controls=checks,reserved=hold,inputs=hashes))
    verdict("diagnostic")
