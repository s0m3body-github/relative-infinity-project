"""Preserve aperture, calibration and discretization sensitivity along every spectral ray."""
from itertools import product
import numpy as np
from rip_queue.science import evidence,verdict
from ...shear.summarize import collect
from . import projection as p


def wrapped(a):
    return float(np.angle(np.exp(1j*a)))


def evaluate():
    source = p.archive()
    rows,hashes = collect("recurring-projection-run",p.GRID,lambda r:r["inputs"]==source)
    groups,flags = {},[]
    for phase,law in product(p.GRID["phase"],p.GRID["law"]):
        grid = [rows[phase,law,n] for n in p.GRID["resolution"]]
        last = grid[-1]
        tag = law+"/"+phase
        errors = {k:max(abs(v[k]) for v in last["control"].values()) for k in ("Q","E","P","K")}
        if max(errors["Q"],errors["P"])>1.e-7 or errors["E"]>.001 or (law=="0" and errors["K"]>.002):
            flags.append([tag,"conservation"])
        paths = {}
        for direction,m in last["modes"].items():
            track = last["path"][direction]
            earlier = grid[-2]["path"][direction][-1]["wide"]
            end = track[-1]["wide"]
            small = track[-1]["narrow"]
            intervals = [z["wide"] for z in track]
            paths[direction] = dict(prediction=m,window=track,
                flight=(end["centre"]-intervals[0]["centre"])/1200.,
                width_slope=(end["rms"]-intervals[0]["rms"])/1200.,
                phase_change=[wrapped(z["phase"]-intervals[0]["phase"]) for z in intervals],
                mass_error=None if end["mass"] is None else end["mass"]-m["mass"],
                amount_error=end["Q"]-m["Q"],projection_change=end["projected_Q"]-intervals[0]["projected_Q"],
                mesh={k:end[k]-earlier[k] for k in ("overlap","projected_Q","centre","Q")},
                phase_mesh=wrapped(end["phase"]-earlier["phase"]),
                aperture={k:end[k]-small[k] for k in ("overlap","projected_Q","Q")})
        groups[tag] = dict(paths=paths,errors=errors,grid=grid)
    return dict(inputs=hashes,archive=source,groups=groups,flags=flags)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
