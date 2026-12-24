"""Equal initial integrals, different shapes. Preserve frequency drift and escaped energy."""
from itertools import product
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from . import identity as i


def brief(r):
    a,b = r["first"],r["late"]
    local,far,near = b["local"],b["far"],b["near"]
    return dict(local=local["rate"],drift=local["rate"]-a["local"]["rate"],phase=local["residual"],
        observed=far and far["rate"],receiver_phase=far and far["residual"],
        disagreement=None if far is None else far["rate"]-local["rate"],
        range_change=None if far is None or near is None else far["rate"]-near["rate"],
        inside=b["core"]["inside"],overlap=b["core"]["shape"],slope=b["core"]["rate"],
        retained=b["energy12"],outer=b["total"]["energy"]-b["energy12"],
        aperture=b["energy24"]-b["energy12"],emitted=r["emitted"])


def evaluate():
    source = i.archive()
    rows,hashes = collect("recurring-identity-run",i.GRID,lambda r:r["inputs"]==source)
    groups,flags = {},[]
    for shape,k in product(i.SHAPES,i.GRID["coupling"]):
        label = shape+"/"+k
        grid = [rows[shape,k,h] for h in i.GRID["resolution"]]
        last = grid[-1]
        bill = last["initial"]
        if "/equal" in shape and not shape.startswith("linear"):
            if max(abs(bill["energy"]-i.energy(1.4,0.)),abs(bill["norm"]-i.Q),abs(bill["momentum"]))>1.e-8:
                raise ArithmeticError("different initial integrals "+label)
        result = brief(last)
        mid = brief(grid[-2])
        step = {key:result[key]-mid[key] for key in result if None not in (result[key],mid[key])}
        tests = dict(conservation=last["norm_error"]<1.e-8 and last["edge"]<1.e-9 and
                  max(abs(last["energy_change"]),abs(last["momentum_change"]))<.0005,
            local=result["inside"]>.45*i.Q and (result["overlap"] or 0.)>.98 and
                  result["phase"]<.1 and abs(result["drift"])<.01 and
                  result["slope"] is not None and abs(result["local"]-result["slope"])<.01,
            read=result["range_change"] is not None and abs(result["range_change"])<.002 and
                 result["receiver_phase"]<.1 and abs(result["disagreement"])<.002,
            mesh=abs(step["local"])<.001 and abs(step["inside"])<.01 and
                 abs(step["retained"])<.01 and abs(step.get("observed",1.))<.001)
        fails = [key for key,ok in tests.items() if not ok]
        if fails:
            flags.append([label,fails])
        groups[label] = dict(grid=grid,fine=result,step=step,issues=fails)
    comparisons = {}
    for d,k in product(i.m.D,i.GRID["coupling"]):
        left,right = [groups[d+"/equal"+w+"/"+k] for w in ("1.4","2.8")]
        measures = {}
        for tag in ("local","observed","inside","retained"):
            if any(tag not in r["step"] for r in (left,right)):
                continue
            change = right["fine"][tag]-left["fine"][tag]
            mesh = sum(abs(r["step"][tag]) for r in (left,right))
            # Conservative sensitivity to successive time windows and detector aperture.
            if tag in ("local","observed"):
                sensitivity = sum(abs(r["fine"]["drift"]) for r in (left,right))
            elif tag=="retained":
                sensitivity = sum(abs(r["fine"]["aperture"]) for r in (left,right))
            else:
                sensitivity = sum(abs(r["grid"][-1]["late"]["norm24"]-r["fine"]["inside"]) for r in (left,right))
            measures[tag] = dict(change=change,mesh=mesh,sensitivity=sensitivity,
                resolved=not left["issues"] and not right["issues"] and abs(change)>5*mesh+sensitivity)
        comparisons[d+"/"+k] = measures
    return dict(inputs=hashes,archive=source,groups=groups,flags=flags,comparisons=comparisons)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
