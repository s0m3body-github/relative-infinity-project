"""Evaluate histories at external cuts. No outcome is used by the world solver."""
from math import cos, sin, pi
from pathlib import Path
import numpy as np
from ..reflector.batch import run, tests
from . import isolated_world as world
from . import isolation_bounds as calc
from . import isolation_ode as ode
from .isolated_world import O, B, R, S, C, T

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("isolated_world.py", "isolation_ode.py",
         "test_isolated_world.py", "alignment.py", "isolation_bounds.py",
         "isolation-protocol.md", "isolation-push.json", "register-protocol.md")]
FILES.append("simulator/observer_register.py")
CONTROLS = ("jitter","translate","wait","nosource","nocollector","noexportread",
            "notarget","dark","unreset")
TRIALS = {f"v{k}-{n}":(n,k,1.,0.,"nominal") for k in (1,3) for n in range(19)}
TRIALS.update({f"{mode}-{n}":(n,3,1.,0.,mode) for mode in CONTROLS for n in (0,9)})
TRIALS.update(late=(0,3,1.,0.,"late"), early=(9,3,1.,0.,"early"))
# All extrema for accumulated writing action and both outer phase endpoints.
for sign,gain in (("l",.99),("h",1.01)):
    for n in range(18):
        for m in (-30,0,30):
            TRIALS[f"edge-{sign}-{n}-{m}"] = (n,3,gain,m/1000.,"nominal")
for n in (9,10):
    for m in (20,25,28):
        TRIALS[f"witness-{n}-{m}"] = (n,3,.99,(1 if n==9 else -1)*m/1000.,"nominal")


def prediction(n,k,gain,eta,mode):
    d = calc.lag(9 if mode=="unreset" else n,gain,eta)
    if mode=="noexportread":
        d = 0.
    effective = d-world.setup(mode)[1]
    action = 0. if mode in ("dark","nosource","nocollector") else calc.overlap(effective,1./k)
    margin = 2*action/3-1./(4*k*k)
    return dict(d=d, effective=effective, action=float(action), margin=float(margin),
                target=1./k if mode!="notarget" and margin>0. else 0.)


def state_error(record, theta):
    return float(np.max(np.abs(record-[0.,0.,cos(theta),sin(theta),0.,0.])))


def pairs(z):
    return np.stack((z.real,z.imag),axis=-1).tolist()


def observe(y, case, prediction, size, budget, errors, monitors):
    n,k,gain,eta,mode = case
    x0 = world.setup(mode)[2]
    written,reset,silent = y[:3]
    new_state,pre,read,late,end = y[3:]
    angle = n*gain*pi/9
    base = angle if mode=="unreset" else 0.
    out = angle if mode!="unreset" else pi
    # Undo the global translation for the local record comparison only.
    body = y[:,O,:].copy()
    body[:,0] -= x0
    body_err = max(state_error(body[0],angle),state_error(body[1:3],base),
                   state_error(body[3:],base+pi/3))
    exported = float(max(abs(reset[B,2:4]-[cos(out),sin(out)])))
    d = float(end[R,0].real-x0-12.)
    drift = float(max(abs(y[2:,R,0].real-x0-12.-prediction["d"])))
    p = float(end[R,1].real)
    c = float(abs(read[C,5])**2)
    target = float(end[T,1].real)
    # Verify both quiet intervals and the lanes through which the past could return.
    barrier_clear = min(abs(frame[T,0]-frame[C,0]) for frame in (late,end))
    separating = ((end[T,1]-end[C,1])*(end[T,0]-end[C,0])).real
    thresholds = [
        (errors[0] < 2.e-5, "energy"), (errors[1]<1.e-9, "momentum"),
        (errors[2]<1.e-8, "action"), (body_err < 1.e-7, "body"),
        (exported < 1.e-7, "export"), (monitors[0]>0 and monitors[1]>1, "return"),
        (monitors[2] < 1.e-10, "probe force"), (drift<1.e-5, "displacement"),
        (abs(p)<5.e-7 and abs(end[B,1]-1)<5.e-7, "asymptotic speed"),
        (abs(c-prediction["action"])<1.e-5, "transfer"),
        (abs(c-abs(end[C,5])**2)<1.e-9, "late collector"),
        (abs(prediction["margin"])>1.e-5 and barrier_clear>1 and separating>0, "unfinished"),
        (max(abs(target-prediction["target"]),abs(late[T,1]-target))<1.e-5, "target")]
    return dict(size=size, d=d, speed=p, collector=c, target=target,
                errors=errors.tolist(), body_error=body_err, export_error=exported,
                displacement_error=drift, monitors=monitors.tolist(),
                flags=[reason for ok,reason in thresholds if not ok])


def trace(y,times,case):
    # All endpoint energy channels, and full six-entry states of the original
    # observer at all comparison cuts. Omit only the inert empty mode columns.
    e = y[-1]
    actions = np.sum(abs(e[:,2:])**2,axis=1)
    kinetic = .5*e[:,1].real**2
    kinetic[O] /= 10.
    return dict(times=times.tolist(),body=pairs(y[:,O,:4]),
                exported=pairs(y[1,B,2:4]), written_reference=pairs(y[2,R,2:4]),
                displacements=(y[2:,R,0].real-world.setup(case[-1])[2]-12).tolist(),
                final_xp=e[:6,:2].real.tolist(), action=actions[:6].tolist(),
                kinetic=kinetic[:6].tolist(), writer_action=float(actions[6:].sum()),
                writer_kinetic=float(kinetic[6:].sum()), reference_aux=float(abs(e[R,5])**2),
                source=float(abs(e[S,5])**2), collector=float(abs(e[C,5])**2),
                target=float(e[T,1].real))


def trial(part):
    case = TRIALS[part]
    times = world.cuts(case[-1])
    # Each solver starts with every moving carrier in its initial physical state.
    independent = not part.startswith("edge-")
    direct = ode.integrate(world.prepare(*case),times) if independent else None
    predicted = prediction(*case)
    levels = []
    for size in (128,256,512,1024,2048,4096):
        frame,budget,errors,monitors = world.integrate(*world.prepare(*case),times,size)
        row = observe(frame,case,predicted,size,budget,errors,monitors)
        if independent:
            row["ode"] = float(np.max(abs(frame-direct)))
            if row["ode"]>=5.e-5:
                row["flags"].append("full ODE")
        if levels:
            row["change"] = max(abs(row[a]-levels[-1][a]) for a in ("d","collector","target"))
            if row["change"]>=1.e-5:
                row["flags"].append("mesh")
        levels.append(row)
        if len(levels)>1 and not row["flags"]:
            break
    return dict(preparation=case, budget=budget, prediction=predicted,
                levels=levels, trace=trace(frame,times,case),
                ode=trace(direct,times,case) if independent else None, flags=row["flags"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_isolated_world", __package__+".test_isolation_bounds",
                     __package__+".test_revisit")
    return trial(part)


def review(rows):
    results = [rows[p] for p in TRIALS]
    final = [r["levels"][-1] for r in results]
    flags = []
    matched = {}
    for k in (1,3):
        group = [rows[f"v{k}-{n}"] for n in range(19)]
        body = np.array([s["trace"]["body"][1:] for s in group])
        eq = float(np.max(np.abs(body-body[0])))
        actuated = [i for i,s in enumerate(group) if s["trace"]["target"]>.5/k]
        matched[str(k)] = dict(body=eq, actuated=actuated,
                               range=[min(s["budget"][0] for s in group),
                                      max(s["budget"][0] for s in group)])
        if eq>=1.e-7 or (k==3 and (0 not in actuated or 9 in actuated or 18 not in actuated)):
            flags.append("matched observer")
        if k==1 and any(i in actuated for i in (0,9,18)):
            flags.append("fast control")
    for mode in ("jitter","wait","translate"):
        for n in (0,9):
            original = rows[f"v3-{n}"]["levels"][-1]
            alt = rows[f"{mode}-{n}"]["levels"][-1]
            if any(abs(original[a]-alt[a])>=2.e-5 for a in ("d","collector","target")):
                flags.append(mode)
    if rows["late"]["trace"]["target"]>.001 or rows["early"]["trace"]["target"]<.3:
        flags.append("shifted probes")
    witnesses = {}
    for m in (0,20,25,28,30):
        def val(n):
            key = f"edge-l-{n}-{m if n==9 else -m}" if m in (0,30) else f"witness-{n}-{m}"
            return rows[key]["levels"][-1]["d"]
        witnesses[str(m)] = val(10)-val(9)
        if (witnesses[str(m)]>.001)!=(m<=25):
            flags.append("adverse control")
    return dict(matched=matched,witness_gaps=witnesses,
                max_errors=np.max([z["errors"] for z in final],axis=0).tolist(),
                least_speed=min(z["monitors"][0] for z in final),
                least_clearance=min(z["monitors"][1] for z in final),
                maxima={s:max(z[s] for z in final if s in z)
                        for s in ("size","change","body_error","export_error","displacement_error","ode")},
                independent=sum(r["ode"] is not None for r in results),
                levels={str(k):sum(z["size"]==k for z in final) for k in (256,512,1024,2048,4096)},
                failed_comparisons=sum(bool(z["flags"]) for r in results for z in r["levels"]),
                flags=flags)


if __name__=="__main__":
    run("observer-isolation", (*TRIALS,"tests"), FILES, evaluate, review)
