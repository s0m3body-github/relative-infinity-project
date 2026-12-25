"""Read the reference itself at a fixed external time, with its mode action locked."""
from itertools import combinations
from math import cos, pi, radians, sqrt
from pathlib import Path
import numpy as np
from scipy.special import ellipk

from simulator import observer_register as law
from simulator.observation import project, World
from ..reflector.batch import run, tests
from . import alignment, decision, phase

HERE = Path(__file__).parent
FILES = phase.FILES+[HERE/f for f in ("phase.py","alignment.py","motion-protocol.md",
                                      "motion-push.json","test_motion.py","observer-alignment.json")]
MODES = ("nominal","off","low","high","random")
OPTIMAL = 163.9615157
MIDPOINT = 164.1905359
PARTS = {f"{kind}-{n}":(kind,n) for kind in ("flight","angle")
         for n in range(19 if kind=="flight" else 18)}


def flight(g):
    if g==1:
        raise ValueError("asymptotic orbit")
    if g<1:
        t = 2*ellipk(g)/pi
        sign = -1.
    else:
        t = 2*ellipk(1/g)/(pi*sqrt(g))
        sign = 1.
    return dict(duration=t,p=sign,x=sign*(8.5-t))


def support():
    boxes = []
    for n in range(18):
        low,high = alignment.direct(n,4,True)
        a,b = pi*(1-high),pi*(1-low)
        if a<=1<=b:
            raise ArithmeticError("threshold in preparation interval")
        points = [flight(g) for g in (a,b)]
        boxes.append(dict(generator=[a,b],position=sorted(z["x"] for z in points),
                          max_duration=max(z["duration"] for z in points),
                          time_ceiling=1/sqrt(min(abs(1-a),abs(1-b)))))
    return boxes


@law.njit
def monitor(x,p,m,z,links,blank,ref,size,e0,p0):
    de,dp,dr,db = 0.,0.,0.,0.
    # From B+2 through B+15.5, including the complete spatial interaction.
    for _ in range(27*size//2):
        law.advance(x,p,m,z,links,1./size)
        de = max(de,abs(law.energy(x,p,m,z,links)-e0)/e0)
        dp = max(dp,abs(np.sum(p)-p0))
        dr = max(dr,abs(abs(z[ref,0])**2+abs(z[ref,1])**2-1.))
        db = max(db,abs(abs(z[blank,0])**2+abs(z[blank,1])**2-1.))
    return de,dp,dr,db


def path(n,mode,size):
    state,events,ref,_ = phase.prepare([n],4,mode)
    t,w,action = events[0]
    x,p,m,z,links = state
    z[ref] *= -1j
    _,energy,momentum,de,dp = decision.evolve(*state,np.array([t+2]),size,False)
    e,p_error,dr,db = monitor(*state,w,ref,size,energy,momentum)
    if not np.isfinite(np.r_[x,p,z.ravel(),de,dp,e,p_error,dr,db]).all():
        raise ValueError("nonfinite orbit")
    post = World.from_arrays(*state)
    reference = post.bodies[ref]
    xout = reference.x-8.
    norm = phase.read(project(post,ref))
    g = 0. if mode=="off" else pi*cos(action*pi/9-radians(4))
    predicted = flight(g)
    return dict(size=size,g=g,x=xout,p=reference.p,energy=norm,blank_p=p[w],blank_x=x[w]-8.,
                out_modes=decision.amplitudes(reference.modes[:2]),initial_energy=energy,
                initial_momentum=momentum,energy_error=max(e,de),momentum_error=max(p_error,dp),
                ref_change=dr,blank_change=db,expected=predicted,
                analytic_error=max(abs(xout-predicted["x"]),abs(reference.p-predicted["p"])),
                separated=bool(abs(x[w]-x[ref])>1. and (x[w]-x[ref])*(p[w]-p[ref])>0.))


def trajectory(n,mode):
    data,checks = [],[]
    for size in (128,256,512,1024,2048,4096):
        result = path(n,mode,size)
        data.append(result)
        if size==128:
            continue
        flags = []
        change = max(abs(result[k]-data[-2][k]) for k in ("x","p"))
        for k,tol in (("energy_error",1.e-5),("momentum_error",1.e-8),
                      ("ref_change",1.e-8),("blank_change",1.e-8),("analytic_error",1.e-4)):
            if max(result[k],data[-2][k])>=tol:
                flags.append(k)
        if change>=1.e-4:
            flags.append("refinement")
        if not result["separated"]:
            flags.append("late")
        checks.append(dict(size=size,change=change,flags=flags))
        if not flags:
            break
    return dict(data=data,checks=checks,flags=checks[-1]["flags"])


def calibration(n):
    controls = {"gap":[OPTIMAL],"inside":[MIDPOINT-.77,MIDPOINT+.77],
                "outside":[MIDPOINT-.78,MIDPOINT+.78]}
    output,flags = {},[]
    for key,angles in controls.items():
        measured = []
        for alpha in angles:
            for mode in ("low","high"):
                r = phase.compare([n],alpha,mode)
                errors = r["maxima"]
                if (errors["ideal_error"]>=1.e-8 or errors["energy_error"]>=1.e-5
                        or errors["momentum_error"]>=1.e-8 or errors["change"]>=1.e-4):
                    flags.append([key,alpha,mode])
                measured.append(dict(alpha=alpha,mode=mode,energy=r["fine"]["shots"][0]["energy"],
                                     errors=errors))
        l,h = alignment.arc(n,OPTIMAL if key=="gap" else MIDPOINT,True,
                            {"gap":0.,"inside":.77,"outside":.78}[key])
        bounds = [1-cos(radians(u)) for u in (l,h)]
        if any(not bounds[0]-1.e-8<=item["energy"]<=bounds[1]+1.e-8 for item in measured):
            flags.append(key+" interval")
        output[key] = dict(bounds=bounds,measured=measured)
    return dict(controls=output,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_motion")
    kind,n = PARTS[part]
    if kind=="angle":
        return calibration(n)
    data = {mode:trajectory(n,mode) for mode in MODES}
    return dict(data=data,flags=[mode for mode in MODES if data[mode]["flags"]])


def margin(bounds):
    gap,i,j = min((max(bounds[i][0],bounds[j][0])-min(bounds[i][1],bounds[j][1]),i,j)
                  for i,j in combinations(range(len(bounds)),2))
    return dict(gap=gap,pair=[i,j])


def review(rows):
    flags = []
    boxes = support()
    pos = margin([b["position"] for b in boxes])
    floor = pi*.024234*min(1/(4*(1+pi)**1.5),1/(2*pi**1.5))
    if (pos["gap"]<=.001 or floor<=.001 or max(b["time_ceiling"] for b in boxes)>=8):
        flags.append("position support")
    directions,first_failures,all_rows = [],{},[]
    for n in range(19):
        for mode,item in rows[f"flight-{n}"]["data"].items():
            end = item["data"][-1]
            all_rows.append(end)
            if item["checks"][0]["flags"]:
                first_failures[f"{n}-{mode}"] = item["checks"][0]["flags"]
            if mode=="nominal":
                directions.append([end["x"],end["p"],end["energy"]])
            if mode=="off":
                if abs(end["x"]+7.5)>=1.e-8:
                    flags.append([n,"disconnected"])
            elif n<18:
                l,h = boxes[n]["position"]
                if not l-1.e-4<=end["x"]<=h+1.e-4:
                    flags.append([n,mode,"position"])
    if (directions[0][1]<=0 or directions[9][1]>=0
            or abs(directions[0][0]-directions[-1][0])>=1.e-4):
        flags.append("direction")
    angles = {}
    for key in ("gap","inside","outside"):
        cases = [rows[f"angle-{n}"]["controls"][key] for n in range(18)]
        calculated = margin([c["bounds"] for c in cases])
        raw = [[x["energy"] for x in c["measured"]] for c in cases]
        actual = margin([(min(y),max(y)) for y in raw])
        angles[key] = dict(continuous=calculated,endpoints=actual)
        for result in (calculated,actual):
            if (result["gap"]>.02)!=(key!="outside"):
                flags.append("angle "+key)
            if key=="gap" and abs(result["gap"]-.026012356)>1.e-7:
                flags.append("energy optimum")
    return dict(boxes=boxes,position=pos,conservative=floor,directions=directions,
                calibrated=angles,first_failures=first_failures,
                maxima={k:max(z[k] for z in all_rows) for k in
                        ("energy_error","momentum_error","analytic_error","ref_change","blank_change","size")},
                flags=flags)


if __name__=="__main__":
    run("observer-motion",(*PARTS,"tests"),FILES,evaluate,review)
