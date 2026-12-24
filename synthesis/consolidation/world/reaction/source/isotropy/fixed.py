"""Separate mechanical calibration, travelling images and static images at fixed pitch."""
from math import ceil
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import static as q

HERE,m,t = q.HERE,q.m,q.m.t
NAME = "world-isotropy-fixed-run"
RECIPE = HERE.parents[5]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("fixed.py","test_fixed.py","static_results.json","../rotation/flux/isolated/release.json",
         "../rotation/flux/isolated/pulse.py")
SOURCES = {**q.SOURCES,**{v:sha(HERE/v) for v in FILES},"fixed":sha(RECIPE)}
STATIC = json.loads((HERE/FILES[2]).read_bytes())
BOUNDS = json.loads((HERE/"image_results.json").read_bytes())
COLUMNS = ["rest_peak","rest_end","positive_E","positive_J","first_E","second_E",
           "forward_E","reverse_E","forward_end","reverse_end","weak"]
TOL = 1.e-10


def enlarge(model,n,w,a,r=None):
    if r is None:
        r = 2*ceil(n/w)+24
    j = t.r.cycle_weights(n,a).shape[1]
    z = BOUNDS["rows"][BOUNDS["best"][model]]
    size,err = q.i.padding(z,j,r,a)
    return max(size,n),err


def grid(model,n,w,shape,N,a):
    lam,v = q.modes(model,n,w,shape,N)
    dt = 1/(n*a)
    nt = t.r.cycle_weights(n,a).shape[1]
    b = np.array(list(v.values()))
    del v
    scale = 1-(dt/2)**2*lam
    if scale.min()<=0:
        raise ArithmeticError("wave")
    B,D,cost = b.sum(axis=1),b@lam,b@(1/scale)
    b *= dt**2*lam**2
    P = np.zeros((len(b),nt))
    before = np.zeros_like(lam)
    now = np.ones_like(lam)
    op = 2-dt**2*lam
    for j in range(1,nt):
        P[:,j] = b@now
        before,now = now,op*now-before
    return dict(B=B,D=D,cost=cost,P=P)


def project(grid,pl,h):
    i = 1+q.PLACES.index(pl)
    return {k:np.tensordot(np.array([h,1-h]).T,v[[0,i]],axes=1) for k,v in grid.items()}


def install(key,pl,h):
    v = STATIC["rows"][key]
    return np.array([v["first"],v[pl]]).T@np.array([h,1-h])


def solve(n,a,mass,field,B,D,held):
    dt = 1/(n*a)
    omega = t.OMEGA
    inertia = mass-B
    stiffness = mass*omega**2+D-field["D"]
    margin = inertia+field["B"]-field["cost"]-(dt/2)**2*stiffness
    if min(inertia.min(),stiffness.min(),margin.min())<=0:
        raise ArithmeticError("mechanical stability")
    P = field["P"]
    # Two fundamental histories per principal tensor, impulse or hold.
    x = np.zeros((P.shape[1]+1,2,2))
    x[0,:,0] = 1.
    v = np.zeros_like(x[:-1])
    Q = np.zeros_like(v)
    offset = (held-D)[:,None]*x[0]
    for j in range(len(P[0])):
        Q[j] = x[j]-x[0]
        force = -mass*omega**2*x[j]-D[:,None]*Q[j]+offset
        if not j:
            force[:,1] += mass*omega/dt
        else:
            force += np.einsum("it,tih->ih",P[:,1:j+1],Q[j-1::-1])
        v[j] = v[j-1]+dt*force/inertia[:,None]
        x[j+1] = x[j]+dt*v[j]
    q,u = [np.einsum("tih,ihp->tip",z,t.starts()) for z in (x,v/omega)]
    return q,u,t.cross(q[:-1],u)


def read(paths,bins,weak):
    x,v,J = paths
    E = (x[:-1]*x[1:]+v*v).sum(axis=1)
    def rate(series,i):
        p,r = bins[-2:]@series[:,i]
        return float(8*np.log(p/r)) if p*r>0 else None
    rest = J[:,4]
    values = [float(rest[np.argmax(abs(rest))]),float(rest[-1]),rate(E,2),rate(J,2),
              rate(E,0),rate(E,1),rate(E,5),rate(E,6),float(J[-1,5]),float(J[-1,6]),float(weak)]
    if not np.isfinite([z for z in values if z is not None]).all():
        raise ArithmeticError("nonfinite reading")
    return values


def diffs(x,y):
    # All starts, then the signed angular trace from rest alone.
    return [float(np.max(abs(a-b))) for a,b in zip(x,y)]+[float(max(abs(x[2][:,4]-y[2][:,4])))]


def run(key):
    if key=="tests":
        tests = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_fixed")
        z = unittest.TextTestRunner(verbosity=2).run(tests)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    model,n,w,shape,step = key.split("-")
    n,w = int(n),int(w)
    a = m.clock(model,step)
    bins = t.r.cycle_weights(n,a)
    N,err = enlarge(model,n,w,a)
    box = grid(model,n,w,shape,n,a)
    isolated = grid(model,n,w,shape,N,a) if N!=n else box
    larger = None
    if n in (64,128) and step=="clock" or n==512 and w==16 and shape=="sphere" and step=="clock":
        larger = grid(model,n,w,shape,max(N+32,2*n if n<512 else N+32),a)
    normals = list(m.local.NORMALS) if n in (64,128) else ["axis"]
    weak = t.reference(w,shape,48)
    grid_key = f"{model}-{n}-{w}-{shape}"
    rows,changes,errors,calibration = {},{},{},{}
    for axis in normals:
        h = np.array(t.FRACTIONS[axis]) if axis in t.FRACTIONS else m.local.tensors(axis)[1]
        for pl in q.PLACES:
            A = project(box,pl,h)
            G = project(isolated,pl,h)
            B,D = install(grid_key,pl,h)
            calibration[pl+"-"+axis] = [(B-A["B"]).tolist(),(D-A["D"]).tolist()]
            for j,mass in enumerate(t.r.MASSES):
                name = f"{grid_key}-{pl}-{axis}-{step}-{j}"
                calls = {}
                def keep(k,z,b,d,held):
                    calls[k] = solve(n,a,mass,z,b,d,held)
                keep("native",A,A["B"],A["D"],A["D"])
                keep("B",A,B,A["D"],A["D"])
                keep("D",A,A["B"],D,A["D"])
                keep("fixed",A,B,D,A["D"])
                keep("wave",G,B,D,A["D"])
                keep("isolated",G,B,D,D)
                if larger is not None:
                    keep("larger",project(larger,pl,h),B,D,D)
                    errors["enlarged"] = max(errors.get("enlarged",0.),
                                             *diffs(calls["larger"],calls["isolated"]))
                ref = t.OMEGA**4/(5*mass)*(h*weak[0]+(1-h)*weak[1]).mean()
                rows[name] = {k:read(v,bins,ref) for k,v in calls.items()}
                for x,v,J in calls.values():
                    errors["reversal"] = max(errors.get("reversal",0.),float(max(abs(J[:,2]+J[:,3]))))
                    if axis=="body":
                        errors["body"] = max(errors.get("body",0.),float(max(abs(J[:,4]))))
                changes[name] = {k:diffs(calls[p],calls[r]) for k,p,r in (
                    ("B","native","B"),("D","native","D"),("both","native","fixed"),
                    ("travelling","fixed","wave"),("held","wave","isolated"))}
    return dict(rows=rows,changes=changes,errors=errors,calibration=calibration,N=N,bound=err)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    old = q.i.a.DATA
    earlier = json.loads((HERE/FILES[3]).read_bytes())
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] and not STATIC["flags"] and not BOUNDS["flags"] else ["controls"]
    rows,maximum,cut,meshes,largest,missed,changes,examples = {},{},{},{},{},[],{},{}
    previous,original = 0,0
    for part in GRID["part"][1:]:
        def check(tag,x):
            maximum[tag] = max(maximum.get(tag,0.),float(abs(x)))
            if not np.isfinite(x) or abs(x)>TOL:
                flags.append([part,tag,float(x)])
        z = data[part,]["row"]
        meshes[part] = [z["N"],z["bound"]]
        if z["bound"]>=1.e-26:
            flags.append([part,"images"])
        for k,x in z["errors"].items():
            check(k,x)
        for key,v in z["rows"].items():
            model,n,w,shape,pl,axis,step,j = key.split("-")
            if key in rows:
                raise ValueError(key)
            rows[key] = v
            if key in old["rows"]:
                original += 1
                oldrow = old["rows"][key]
                for i,idx in ((0,15),(2,0),(3,1),(4,10),(5,11),(10,2)):
                    x,y = v["native"][i],oldrow[idx]
                    if x is None or y is None:
                        if x!=y:
                            flags.append([key,"cycle sign"])
                    else:
                        check("archive_"+COLUMNS[i],x-y)
            item = key.split("-",1)[1]
            if model=="old" and item in earlier["rows"]:
                previous += 1
                for field,label in (("native","native1"),("fixed","fixed1"),("isolated","isolated")):
                    for col,index in ((0,4),(1,5)):
                        check("prior_"+field,v[field][col]-earlier["rows"][item][label][0][index])
            if n=="512" and axis=="axis" and pl=="eight" and j=="0" and step in ("clock","half"):
                examples[key] = dict(readings=v,delta=z["calibration"][pl+"-"+axis],changes=z["changes"][key])
                if shape=="sphere":
                    cut[key] = {k:r[0] for k,r in v.items()}
                    if abs(v["fixed"][0])>=abs(v["native"][0])/2:
                        missed.append(key)
            for tag,line in z["changes"][key].items():
                for label,x in zip(("position","velocity","mechanical","rest"),line):
                    k = tag+"_"+label
                    if k not in largest or x>largest[k][0]:
                        largest[k] = [x,key]
            if axis=="axis" and j=="0" and step in ("clock","half"):
                tag = "-".join((model,shape,pl,step))
                count = changes.setdefault(tag,dict(smaller=0,larger=0,tied=0))
                x = abs(v["isolated"][0])-abs(v["native"][0])
                count["smaller" if x < -TOL else "larger" if x>TOL else "tied"] += 1
    if len(cut)!=12 or not previous or not original:
        flags.append("missing controls")
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,columns=COLUMNS,
                cut=cut,missed=missed,examples=examples,meshes=meshes,largest=largest,
                previous=previous,original=original,changes=changes,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = not z.get("ok",True) or max(z.get("errors",{}).values(),default=0.)>TOL
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"] or z["missed"])
    verdict("gap" if fail else "diagnostic")
