"""An instrument-independent two-step-size check of angular impulse at launch."""
import json
from math import ceil,tau
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import torque as r

v,m,t,f,HERE = r.v,r.m,r.t,r.f,r.HERE
NAME = "world-torque-onset-run"
RECIPE = HERE.parents[5]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("torque_results.json","onset.md","onset.py","test_onset.py")
SOURCES = {**r.SOURCES,**{k:sha(HERE/k) for k in FILES},"onset":sha(RECIPE)}
STEPS = ("clock","half")
TOL = 1.e-10


def eliminate(x,y,u,v):
    return (x*v**3-y*u**3)/(u*v*(v*v-u*u))


def floor(a,u,v):
    return abs(a*u*v*(v*v-u*u))/(2*(u**3+v**3))


def inertia(model,n,w,shape,pl,axis):
    # Independent archived force polynomial and real-space stress contact.
    h = m.local.tensors(axis)[1]
    B,D = f.install(f"{model}-{n}-{w}-{shape}",pl,h)
    N = 2*(ceil(n/w)+6)
    d = t.density(N,w*N/n,shape)
    s = m.placement.shift(d,m.PLACES[pl])
    contact = tau*n**3*(h*(d*d).sum()+(1-h)*(s*s).sum())
    return B,B-contact


def trial(key):
    model,n,w,shape,pl,axis = key.split("-")
    n,w = int(n),int(w)
    z = v.packet(model,n,w,shape,pl,axis)
    cal = v.field(z,r.q.infinite(model,z["r"],2*z["r"]+84),n,0)
    B,C = inertia(model,n,w,shape,pl,axis)
    u,d = [1/(n*m.clock(model,k)) for k in STEPS]
    def peak(x):
        return float(np.max(abs(x)))
    errors = dict(C1=peak(C-np.diag(cal["C1"]))/t.r.MASSES[0],
                  B=peak(B-cal["B"])/t.r.MASSES[0])
    rows = []
    for mass in t.r.MASSES:
        M = mass-B
        if M.min()<=0:
            raise ArithmeticError("inertia")
        a = mass*t.OMEGA*(C[1]-C[0])/(2*M.prod())
        bound = floor(a,u,d)
        eps = TOL*t.r.MASSES[0]
        safe = floor(mass*t.OMEGA*max(0.,abs(C[1]-C[0])-2*eps)/(2*(M+eps).prod()),u,d)
        raw,even,odd,altered = [],[],[],[]
        for step,dt in zip(STEPS,(u,d)):
            K = np.stack((np.zeros_like(z["Z"][...,0]),dt**2*z["Z"].sum(axis=-1)))
            P = np.stack((np.zeros(2),dt**2*z["P"].sum(axis=-1)),axis=1)
            def observe(kernel):
                y = v.p.measure(n,step,mass,(P,kernel),cal,cal)[3]
                errors["zero"] = max(errors.get("zero",0.),peak(y[:,0,:,3]))
                x = y[:,1,4:,3]
                return x,(x[:,1]+x[:,2])/2-x[:,0],(x[:,1]-x[:,2])/2
            x,e,o = observe(K)
            raw.append(x)
            even.append(e)
            odd.append(o)
            # Vary just the spin part on the stress, retaining skew symmetry.
            K[1,1:3,2] *= -2.
            altered.append(observe(K)[1])
        for name,(x,y) in (("normal",even),("altered",altered)):
            errors[name] = max(errors.get(name,0.),peak((eliminate(x,y,u,d)-a)*u))
        observed = np.max(abs(np.asarray(raw)),axis=(0,2))
        errors["floor"] = max(errors.get("floor",0.),float(max(0.,bound-min(observed))))
        rows.append(dict(a=float(a),bound=float(bound),sensitivity=float(safe),
                         raw=np.array(raw).tolist(),even=np.array(even).tolist(),
                         odd=np.array(odd).tolist(),observed=observed.tolist()))
    return dict(rows=rows,errors=errors,B=B.tolist(),C1=C.tolist(),ticks=[u,d])


def run(key):
    if key!="tests":
        return trial(key)
    tests = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_onset")
    z = unittest.TextTestRunner(verbosity=2).run(tests)
    return dict(ok=z.wasSuccessful(),tests=z.testsRun)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    old = json.loads((HERE/FILES[0]).read_bytes())
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] and not old["flags"] else ["controls"]
    maximum,counts,rows,largest,cut = {},{},{},{},{}
    for key in GRID["part"][1:]:
        z = data[key,]["row"]
        rows[key] = z
        model,n,w,shape,pl,axis = key.split("-")
        for tag,x in z["errors"].items():
            maximum[tag] = max(maximum.get(tag,0.),x)
            if not np.isfinite(x) or x>TOL:
                flags.append([key,tag,x])
        for index,row in enumerate(z["rows"]):
            label = key+"-"+str(index)
            if axis=="body" and row["bound"]>TOL:
                flags.append([label,"symmetry"])
            for tag in ("all",axis,pl,model,shape,"mass"+str(index)):
                line = counts.setdefault(tag,[0,0,0])
                line[0] += 1
                line[1] += int(row["bound"]>TOL)
                line[2] += int(row["sensitivity"]>TOL)
                if tag not in largest or row["bound"]>largest[tag][0]:
                    largest[tag] = [row["bound"],label]
            if n=="512" and shape=="sphere" and not index:
                cut[key] = [row["bound"],row["even"][0][3],row["odd"][0][3],row["observed"][3]]
            if key+"-clock-"+str(index) not in old["rows"]:
                flags.append([label,"unmatched"])
    return dict(tests=tests,flags=flags,maximum=maximum,counts=counts,largest=largest,
                inputs=ids,sources=SOURCES,rows=rows,cut=cut)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = not z.get("ok",True) or max(z.get("errors",{}).values(),default=0.)>TOL
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
