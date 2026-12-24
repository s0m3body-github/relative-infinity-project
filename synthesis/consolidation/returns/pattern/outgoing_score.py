"""Grade persistent peaks and separately retain failures, mixed and unresolved profiles."""
import sys
import numpy as np
from rip_queue.science import evidence,verdict
from ...shear.summarize import collect
from . import outgoing as o


def track(grid,side,law):
    slices = [[frame["tracks"][side] for frame in r["frames"]] for r in grid]
    late = slices[-1][1:]
    fine = late[-1]
    result = dict(final=fine,history=[[None if z is None else
        [z["centre"],z["width"],z["large"]["Q"],z.get("velocity"),z.get("rate")] for z in v]
        for v in slices],issues=[])
    issues = result["issues"]
    if any(z is None or "rest_rate" not in z for z in late+slices[-2][1:]):
        issues.append("incomplete track")
        return result
    def series(k):
        return np.array([z[k] for z in late])
    def slope(a):
        return float(np.polyfit([400.,600.,800.],a,1)[0])
    pos = series("centre")
    trajectory = slope(pos)
    q = np.array([z["large"]["Q"] for z in late])
    width = series("width")
    result.update(flight_velocity=trajectory,spreading=slope(width),relative_width_change=float(np.ptp(width)/np.mean(width)),
                  retained_change=float(np.ptp(q)),terminal_ratio=float(width[-1]/width[0]))
    def test(name,ok):
        if not ok:
            issues.append(name)
    test("position",max(abs(series("velocity")-trajectory))<.012 and max(series("position_residual"))<1.)
    test("direction",max(abs(pos))<3. if side=="centre" else
         min(abs(pos))>25. and (trajectory if side=="right" else -trajectory)>.01)
    test("width",result["relative_width_change"]<.18 and max(width)<25.)
    test("amount",min(q)>.16 and np.ptp(q)<.1*np.mean(q))
    test("aperture",all(abs(z["large"]["Q"]-z["small"]["Q"])<.12*z["large"]["Q"] and
         abs(z["large"]["E"]-z["small"]["E"])<.12*abs(z["large"]["E"]) for z in late))
    test("phase",max(series("phase_residual"))<.1 and min(series("min_signal"))>.02 and np.ptp(series("rest_rate"))<.012)
    test("transport",all(z["mass"] is not None and abs(z["speed_EP"]-trajectory)<.02 for z in late))
    test("mesh",all(abs(v["centre"]-w["centre"])<.15*w["width"] and
        abs(v["large"]["Q"]-w["large"]["Q"])<.025 and abs(v["rest_rate"]-w["rest_rate"])<.003 and
        abs(v["velocity"]-w["velocity"])<.004 for v,w in zip(slices[-2][1:],late,strict=True)))
    if law!="linear":
        test("profile",all(z.get("overlap",0.)>.985 and abs(z["template_fraction"]-1)<.06 for z in late))
        test("frequency",all("predicted_rate" in z and abs(z["rest_rate"]-z["predicted_rate"])<.01 for z in late))
        test("mass",all(z["mass"] is not None and "predicted_mass" in z and
                abs(z["mass"]/z["predicted_mass"]-1)<.035 for z in late))
    return result


def evaluate(separation):
    source = o.archive()
    rows,hashes = collect("recurring-outgoing-run",dict(o.GRID,separation=[separation]),
        lambda r:r["inputs"]==source and [v["t"] for v in r["frames"]]==[200,400,600,800])
    output,flags = {},[]
    for law in o.LAWS:
        for j in o.PHASES:
            tag = law+"/"+j
            grid = [rows[separation,j,law,n] for n in o.GRID["resolution"]]
            ref = rows[separation,"0",law,"64"]["initial"]
            fine = grid[-1]
            if max(abs(x-ref[k]) for k,x in fine["initial"].items())>1.e-8:
                raise ArithmeticError("different initial density integrals "+tag)
            errors = {k:max(abs(v["integrals"][k]-x) for v in fine["frames"])
                      for k,x in fine["initial"].items()}
            risk = []
            if max(errors["Q"],errors["P"])>1.e-7 or errors["E"]>.001:
                risk.append("conservation")
            if max(max(v["edge"],v["symmetry"]) for v in fine["frames"])>1.e-7:
                risk.append("symmetry or edge")
            if law=="0" and errors["K"]>.002:
                risk.append("higher integral")
            if risk:
                flags.append([tag,risk])
            tracks = {side:track(grid,side,law) for side in o.TRACKS}
            keep = [side for side,r in tracks.items() if not r["issues"] and not risk]
            if "centre" in keep and len(keep)>1 and any(z and abs(z[0])<40
                  for z in tracks["right"]["history"][-1][1:]):
                keep = []
                risk.append("overlapping windows")
            output[tag] = dict(tracks=tracks,candidates=keep,issues=risk,errors=errors,
                               central=[r["fraction"] for r in fine["frames"]],
                               maxima=[r["strongest"][:3] for r in fine["frames"]])
    return dict(inputs=hashes,archive=source,separation=separation,groups=output,flags=flags)


if __name__=="__main__":
    evidence("summary",evaluate(sys.argv[1]))
    verdict("diagnostic")
