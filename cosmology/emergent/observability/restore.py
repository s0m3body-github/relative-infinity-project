"""A finite pilot before each fresh sign. No reinitialization of mechanical fields."""
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from . import rotor, aperture, pilot, hold as h

MODES = ("moving","timed","free","opposite")
PERIOD = 78.25
READ = pilot.DEADLINE+h.T
MU = .5
E0 = 4.
FILES = ("restore.py","restore_score.py","test_restore.py","restore-forecast.md","public_restore_push.json",
         "rotor_score.py","rotor_results.json")


def sources():
    return {**pilot.sources(),**rotor.sources(),**{f:sha(rotor.AREA/f) for f in FILES}}


def solver(method):
    scheme,n,sub,L = rotor.METHODS[method].split("_")
    n,sub,L = int(n),int(sub),int(L)
    x = np.arange(-L*n,L*n)/n
    return rotor.Model(n,len(x),1.,1/3,scheme=="fd"),x,sub


def attach(phi,ell,old,mode):
    return (phi+(np.pi/2 if old=="a" else -np.pi/2),ell,
            phi*0+(np.pi if mode=="opposite" else 0.),ell*0,phi*0,phi*0+E0)


def ledger(state,model):
    phi,ell,psi,m,y,J = state
    dx = model.ops.dx
    def total(z):
        return float(np.sum(z)/model.n)
    P = MU*2*np.sqrt(E0*J)
    return dict(H=total(.5*(ell*ell+m*m)+MU*J),P=total(-ell*dx(phi)-m*dx(psi)-P*dx(y)),
                joint=total(ell+m),charge=0.,controller=total(MU*J),rotor=total(.5*ell*ell),
                pilot=total(.5*m*m),pilot_translation=total(-m*dx(psi)),
                controller_translation=total(-P*dx(y)),rotor_translation=total(-ell*dx(phi)),
                apparatus_charge=total(ell))


def station(state,model,mode,i):
    phi,ell,psi,m,y,J = state
    pre = ledger(state,model)
    remaining = pilot.DEADLINE if not i else PERIOD-6.-h.T
    moving = mode in ("moving","opposite")
    lead = (i*PERIOD-y)*np.sqrt(E0/J)
    if lead.min() < -1.e-10:
        raise ArithmeticError("next gate already entered")
    v = ell-m
    u = phi-psi+lead*v
    centre = (phi+psi+(remaining+h.T)*(ell+m))/2
    if mode=="free":
        a = dict(x=u+42.25*v,v=v,J=J,time=u*0+42.25,dP=u*0)
        a["in"],a["out"] = u*0,u*0
    else:
        a = pilot.cross(u,v,J,E0 if moving else None,32)
    rest = remaining-lead-a["time"]
    speed = np.sqrt(a["J"]/E0)
    Y = i*PERIOD+42.25+(rest+h.T)*speed
    if rest.min()<0 or (i<2 and (Y+6*speed).max()>PERIOD*(i+1)):
        raise ArithmeticError("missed fixed preparation or free window")
    theta = a["x"]+rest*a["v"]
    z = theta+h.T*a["v"]
    phi1,psi1 = centre+z/2,centre-z/2
    ell1,m1 = (ell+m+a["v"])/2,(ell+m-a["v"])/2
    new = (phi1,ell1,psi1,m1,Y,a["J"])
    post = ledger(new,model)
    def summed(key):
        return float(MU*np.sum(a[key])/model.n)
    gross,recovered = summed("in"),summed("out")
    work = gross-recovered
    residual = {k:post[k]-pre[k] for k in ("H","P","joint")}
    if mode=="timed":
        residual["H"] -= work
    residual["drive"] = post["rotor"]+post["pilot"]-pre["rotor"]-pre["pilot"]-work
    if moving:
        recoil = MU*(2*np.sqrt(E0*a["J"])-2*np.sqrt(E0*J)-a["dP"])
        residual["recoil"] = float(recoil[abs(recoil).argmax()])
        residual["transfer"] = post["controller"]-pre["controller"]+work
    def hold_angle(q,v):
        b = h.lift(q)
        worst = np.maximum(abs(b),abs(b+h.T*v))
        return dict(fraction=float(np.mean(worst<=h.w)),max_lift=float(worst.max()),
                    at_read=float(abs(h.lift(q+h.T*v)).max()))
    return new,dict(pre=pre,post=post,gross=gross,recovered=recovered,work=work,
                    relative=hold_angle(theta,a["v"]),source=hold_angle(phi1-h.T*ell1,ell1),
                    clearance=float(rest.min()),min_J=float(MU*a["J"].min()),
                    arrival=[float(Y.min()),float(Y.max())],
                    residual=residual,blocked=[k for k,value in residual.items() if abs(value)>=1.e-6])


def after(state,reference):
    _,_,psi,m,y,J = state
    return (*reference,psi+6*m,m,y+6*np.sqrt(J/E0),J)


def installed(wave,gear):
    # Remove the old apparatus contribution already included by rotor.shot.
    return dict(H=wave["H"]-gear["rotor"],P=wave["P"]-gear["rotor_translation"],
                joint=wave["joint"]-gear["apparatus_charge"],charge=wave["charge"])


def close_shot(state,new,row,model,removed):
    before,end = ledger(state,model),ledger(new,model)
    incoming = installed(row["first"],before)
    outgoing = installed(row["last"],end)
    flux = {k:incoming[k]-removed[k] for k in incoming}
    error = {k:outgoing[k]+end[k]-incoming[k]-before[k] for k in incoming}
    row.update(incoming=incoming,outgoing=outgoing,flux=flux,gear=end,full_error=error)
    row["blocked"].extend("full_"+k for k,e in error.items() if abs(e)>=1.e-6)
    return outgoing


def grid():
    for method in rotor.METHODS:
        for mode in MODES:
            for old in ("a","b"):
                for sign in ("p","n"):
                    yield f"{mode}_{old}_{sign}_{method}"


def trial(part):
    inputs = sources()
    if part in rotor.METHODS:
        model,x,sub = solver(part)
        row,state = rotor.shot(model,x,4,(x*0,x*0),0.,sub)
        return dict(part=part,state=[r.tolist() for r in state],row=row,
                    sources=inputs,invalid=bool(row["blocked"]),tap=row["dark"])
    mode,old,first,method = part.split("_")
    packets,ids = parents("observability-restore-start")
    saved = {p["part"]:f["reading.json"] for p,f in packets}
    assert sorted(saved)==sorted(rotor.METHODS)
    a = saved[method]
    if "lost" in a or a["sources"]!=inputs:
        raise ValueError("unavailable calibration")
    model,x,sub = solver(method)
    base = attach(*map(np.array,a["state"]),old,mode)
    removed = installed(a["row"]["last"],ledger(base,model))
    history,lost = {},{}
    def follow(state,path,outgoing):
        try:
            prepared,stage = station(state,model,mode,len(path))
        except (ValueError,ArithmeticError) as err:
            lost[path+"*"] = str(err)
            return
        for sign in (first if not path else "pn"):
            label = path+sign
            try:
                row,reference = rotor.shot(model,x,4 if sign=="p" else 12,prepared[:2],0.,sub)
                new = after(prepared,reference)
                outgoing_next = close_shot(prepared,new,row,model,outgoing)
                history[label] = dict(stage=stage,wave=row)
                if len(label)<3:
                    follow(new,label,outgoing_next)
            except (ArithmeticError,ValueError) as err:
                lost[label] = str(err)
    follow(base,"",removed)
    return dict(part=part,sources=inputs,inputs=ids,calibration=a["row"],rows=history,missing=lost,
                invalid=bool(lost or a["invalid"] or any(r["wave"]["blocked"] or r["stage"]["blocked"]
                                                         for r in history.values())),
                tap=a["tap"] or any(r["wave"]["dark"] for r in history.values()))


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        from .restore_score import reduce_trials
        reduce_trials()
