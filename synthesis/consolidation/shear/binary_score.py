"""What still works when the same shear affects emission and rotation?"""
from itertools import product
import json
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from .summarize import collect
from . import binary as b

SOURCE = Path(__file__).with_name("receivers.json")


def evaluate():
    archive = b.archive()
    rows,hashes = collect("shear-pulsars",b.GRID,lambda r:r["inputs"]==archive)
    receivers = json.loads(SOURCE.read_text())
    lo,hi = receivers["earth"]["s"]
    if receivers["flags"]:
        raise ArithmeticError("unresolved receiver calibration")
    def matches(ppm,bands):
        return any(a<=ppm<=d for a,d in bands)
    # Intersect only at observed station-delay grid points, without filling holes.
    observed = [i for i in range(-2424,2425,12) if lo<=1+i*1.e-6<=hi and
                matches(round(1+i*1.e-6,6),receivers["fine"]["linked"])]
    if not observed or 0 not in observed:
        raise ArithmeticError("missing unit coefficient")
    flags,summary,selected = [],{},{}
    for name in b.GRID["name"]:
        series = [rows[name,a,n] for a,n in product(b.GRID["axis"],b.GRID["layers"])]
        best = series[-1]
        issues = []
        if max(z["accuracy"]["error"] for z in series)>2.e-8 or max(z["accuracy"]["work"] for z in series)>1.e-9:
            issues.append("table or work")
        if abs(series[2]["central"]/best["central"]-1)>2.e-6:
            issues.append("unresolved inertia")
        for branch in b.BRANCHES:
            all_runs = [row["results"][branch] for row in series]
            if any(row["legacy"]!=row["prior"] for row in all_runs):
                issues.append(branch+" prior sensitivity")
            for mode in b.MODES:
                if all_runs[2][mode]["screens"]!=all_runs[-1][mode]["screens"]:
                    issues.append(branch+"/"+mode+" mesh")
        if issues:
            flags.append([name,issues])
        summary[name] = dict(issues=issues,central=best["central"],results=best["results"])
        if name in b.x.t.D["frozen_before_transfer"]:
            projection = {}
            for law in b.BRANCHES:
                r = best["results"][law]
                projection[law] = {}
                for mode in b.MODES:
                    d = r[mode]
                    masked = {}
                    for kind,rule in (("primary","every"),("robust","every"),("extra","any"),
                                      ("iterative","nominal")):
                        allowed = d["screens"][kind][rule]
                        masked[kind] = b.segments(observed,[matches(i,allowed) for i in observed])
                    projection[law][mode] = dict(shared_ppm=masked,unmasked=d["screens"],
                                                 unit=d["unit"],signed=d["signed"])
            selected[name] = projection
    return dict(inputs=hashes,archive=archive,flags=flags,rows=summary,selected=selected,
                receivers=sha(SOURCE),ppm=b.PPM,measured_grid=observed)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
