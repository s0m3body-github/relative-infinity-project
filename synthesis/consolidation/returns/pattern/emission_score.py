"""Infer a velocity and a clock from outputs only, then compare to direct readings."""
from itertools import product
import numpy as np
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from . import emission as e


def evaluate():
    source = e.archive()
    rows,hashes = collect("recurring-emission-run",e.GRID,lambda r:r["inputs"]==source)
    groups,flags = {},[]
    for key in product(*list(e.GRID.values())[:4]):
        d,a,s,k = key
        label = "/".join(key)
        grid = [rows[key+(h,)] for h in e.GRID["resolution"]]
        last = grid[-1]
        issues = []
        if last["norm_error"]>1.e-8 or last["end"]["edge"]>1.e-9:
            issues.append("norm or boundary")
        if max(abs(last[j]) for j in ("energy_change","momentum_change"))>.0005:
            issues.append("energy or momentum")
        output = dict(grid=grid,issues=issues)
        rest = rows[d,a,"0",k,e.GRID["resolution"][-1]]["far"]
        near,far,mid = last["near"],last["far"],grid[-2]["far"]
        if any(v is None for v in (near,far,mid,rest)):
            issues.append("no reading")
        else:
            local = last["centre"]
            output.update(velocity_error=far["velocity"]-local["velocity"],
                rate_error=far["rate"]-local["rate"],mesh=far["rate"]-mid["rate"],
                distance=far["rate"]-near["rate"],relative=far["product"]/rest["product"]-1.,
                phase_residual=far["residual"])
            if abs(output["mesh"])>.001:
                issues.append("mesh")
            if abs(output["distance"])>.001:
                issues.append("distance")
            if far["residual"]>.02:
                issues.append("phase curvature")
            if abs(output["rate_error"])>.002 or abs(output["velocity_error"])>.002:
                issues.append("centre disagreement")
            if not s.startswith("push"):
                b = float(s)
                g = np.hypot(1.,b)
                ref = float(np.cos(float(a)*(1+2*e.m.fraction(d)*b*b)))
                output["ideal"] = dict(right=ref*float(g+b),left=ref*float(g-b),
                    product=ref,rate=ref/float(g),velocity=float(b/g))
                error = max(abs(far[side]["rate"]-output["ideal"][side]) for side in ("left","right"))
                output["ideal_difference"] = error
                if error>.002:
                    issues.append("coasting prediction")
        if issues:
            flags.append([label,issues])
        groups[label] = output
    return dict(inputs=hashes,archive=source,groups=groups,flags=flags)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
