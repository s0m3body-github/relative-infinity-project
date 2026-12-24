"""Keep signed deficits before and after the independent charge correction."""
from itertools import product
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from . import pairing as p


def evaluate():
    source = p.archive()
    rows,hashes = collect("recurring-pairing-run",p.GRID,lambda r:r["inputs"]==source
                          and [a["t"] for a in r["samples"]]==[400,800,1200,1600])
    groups,flags = {},[]
    for sep,phase,law in product(p.GRID["separation"],p.GRID["phase"],p.GRID["law"]):
        tag = "/".join((sep,phase,law))
        grid = [rows[sep,phase,law,n] for n in p.GRID["resolution"]]
        for r in grid:
            errors = {k:max(abs(t["total"][k]-v) for t in r["samples"])
                      for k,v in r["initial"].items()}
            if (max(errors["Q"],errors["P"])>1.e-7 or errors["E"]>.001
                    or max(t["symmetry"] for t in r["samples"])>1.e-7):
                flags.append([tag,r["parameters"]["resolution"],errors])
        summary = []
        for t,old in zip(grid[-1]["samples"],grid[-2]["samples"],strict=True):
            right = t["right"].get("20",{})
            left = t["left"].get("20",{})
            mid = old["right"].get("20",{})
            narrow = t["right"].get("12",{})
            wide = t["right"].get("32",{})
            rec = dict(t=t["t"],right=right,isolated=right.get("isolated_from_origin",False))
            if "D" in left and "D" in right:
                rec["mirror_charge_error"] = abs(complex(*left["D"])+complex(*right["D"]))
            for name in ("raw_mass_error","held_mass_error","instant_mass_error",
                         "held_overlap","negative_fraction","ratio_change","Q","held_rms","centre"):
                if name in right:
                    rec[name] = {k:right[name]-v[name] for k,v in
                                 (("mesh",mid),("minus12",narrow),("minus32",wide)) if name in v}
            if "held_mass_error" in right:
                rec["reduction"] = abs(right["raw_mass_error"])-abs(right["held_mass_error"])
            summary.append(rec)
        groups[tag] = dict(series=summary,grid=grid)
    return dict(inputs=hashes,flags=flags,groups=groups)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
