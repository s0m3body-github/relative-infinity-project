"""Cross the orbital and component instruments on the same isolated trajectories."""
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import higher as h, onset as o

HERE,v,m,t = o.HERE,h.v,h.m,h.t
NAME = "world-torque-moment-run"
RECIPE = HERE.parents[5]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("moment_tests.json","moment_check.py","higher.py","higher.md","test_higher.py",
         "moment.py","onset_results.json")
SOURCES = {**o.SOURCES,**{k:sha(HERE/k) for k in FILES},"moment":sha(RECIPE)}
TESTS = json.loads((HERE/FILES[0]).read_bytes())
TOL = o.TOL
BASE,NEW = "adjusted_four","extended_eight"
CHANNELS = ["density","momentum","stress","static_position","static_velocity"]


def measure(x):
    total = x.sum(axis=2)
    odd = (x[:,5]-x[:,6])/2
    delta = odd.sum(axis=1)
    j = int(np.argmax(abs(delta)))
    first = np.flatnonzero(abs(delta)>TOL)
    return dict(peak=[v.prior.signed(y) for y in total.T],end=total[-1].tolist(),
                one=total[1,4:].tolist(),odd=[float(delta[j]),float(delta[-1])],
                first=int(first[0]) if first.size else None,at=j,
                parts=odd[[1,j,-1]].tolist())


def first_odd(dt,mass,cal,H,W):
    # Direct launch algebra with the integrated stress bilinear form W.
    M = mass*t.OMEGA
    p,k = t.starts().transpose(1,0,2)[:,:,5]
    inertia = mass-cal["B"]
    w,z = -M*t.OMEGA*p/inertia,M*k/inertia
    g = (mass*t.OMEGA**2+cal["D"])/inertia
    def static(y,C):
        return -(y[0]*(C@z)[1]-y[1]*(C@z)[0]+z[0]*(C@y)[1]-z[1]*(C@y)[0])
    stress = z@W@(w-dt**2*g*w)-dt**2*w@W@(g*z)
    return dt**2/M*np.array([p@H@z,0.,stress,
                              static(p+dt**2*w,cal["C0"]),static(w,cal["C1"])])


def run(part):
    model,n,w,shape,pl,axis = part.split("-")
    n,w = int(n),int(w)
    z = v.packet(model,n,w,shape,pl,axis)
    r = z["r"]
    cal = v.field(z,v.q.infinite(model,r,2*r+84),n,0)
    spin = h.spectra(v.source(model,n,w,shape,pl,axis)[0],axis,n,r)
    errors,rows,meshes = dict(power=z["error"]),{},{}
    def check(name,x):
        errors[name] = max(float(np.max(abs(x))),errors.get(name,0.))
    # Stress support is short enough for direct compact summation even
    # after multiplication by the second power of Lambda.
    Z = z["Z"][:,2].sum(axis=-1)
    W = {BASE:Z[0]+Z[2]+Z[3]}
    extra = float(h.coefficient(model)/(4*h.radial(model)[0]))/n**2
    W[NEW] = Z[0]+Z[3]+np.array([[0.,1.],[-1.,0.]])*spin[1,2].sum()+extra*(z["Z"][3,2]@z["lam"])
    for step in o.STEPS:
        a = m.clock(model,step)
        N,bound = o.f.enlarge(model,n,w,a,r)
        meshes[step] = [N,bound]
        P,K,H = h.dynamic(z,spin,model,n,N,step)
        for i,mass in enumerate(t.r.MASSES):
            label = f"{part}-{step}-{i}"
            raw,curves = h.histories(n,step,mass,P,K,H,cal)
            for j,name in enumerate(h.PRIOR):
                check("channels",curves[name].sum(axis=2)-raw[3][j,:,:,3])
            values = {}
            for name,x in curves.items():
                if not np.isfinite(x).all():
                    raise ArithmeticError("nonfinite reading")
                check("reversal",x[:,2]+x[:,3])
                check("momentum",x[:2,:,1])
                check("zero",x[0].sum(axis=1))
                if axis=="axis":
                    check("principal",x[:,:2].sum(axis=2))
                values[name] = measure(x)
                if name in W:
                    hold = cal["adjusted"]+(H if name==NEW else 0.)
                    theory = first_odd(1/(n*a),mass,cal,hold,W[name])
                    check("odd",theory-values[name]["parts"][0])
            rows[label] = dict(readings=values,previous=v.prior.readings(raw)[4:])
    return dict(errors=errors,rows=rows,meshes=meshes)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    old = json.loads((HERE/"torque_results.json").read_bytes())
    onset = json.loads((HERE/"onset_results.json").read_bytes())
    flags = [] if TESTS["ok"] and not old["flags"] and not onset["flags"] else ["controls"]
    maximum,rows,cut,counts,decisions,missed = {},{},{},{},{},[]
    for part in GRID["part"]:
        def check(tag,x):
            y = float(np.max(abs(x)))
            maximum[tag] = max(maximum.get(tag,0.),y)
            if not np.isfinite(y) or y>TOL:
                flags.append([part,tag,y])
        z = data[part,]["row"]
        if z["meshes"]!=old["meshes"][part]:
            flags.append([part,"padding"])
        for tag,x in z["errors"].items():
            check(tag,x)
        ref = onset["rows"][part]
        u,d = ref["ticks"]
        model,n,w,shape,pl,axis = part.split("-")
        for i,prior in enumerate(ref["rows"]):
            even,observed = [],[]
            for j,step in enumerate(o.STEPS):
                key = f"{part}-{step}-{i}"
                x = z["rows"][key]
                check("archive",np.array(x["previous"])-old["rows"][key]["isolated"])
                y = x["readings"]
                check("launch",np.array([y[k]["one"] for k in h.PRIOR])-prior["raw"][j])
                first = np.array([y[k]["one"] for k in sorted(y)])
                even.append(first[:,1:].mean(axis=1)-first[:,0])
                observed.append(abs(first).max(axis=1))
                if key in rows or len(y)!=12:
                    raise ValueError(key)
                rows[key] = {k:y[k] for k in (BASE,NEW)}
                if n=="512" and not i:
                    cut[key] = y
                for name in (NEW,"extended_four","adjusted_eight"):
                    for tag in ("all",model,axis,shape,pl,"n"+n,"mass"+str(i)):
                        col = counts.setdefault(name,{}).setdefault(tag,[0,0,0,0])
                        col[0] += 1
                        col[1] += int(abs(y[name]["odd"][0])<abs(y[BASE]["odd"][0]))
                        col[2] += int(abs(y[name]["odd"][0])<=TOL)
                        col[3] += int(abs(y[BASE]["odd"][0])<=TOL)
                if (model,n,shape,pl,axis,i)==("full","512","sphere","eight","axis",0):
                    for kick in (5,6):
                        label = key+"-"+str(kick)
                        a,b = [y[name]["peak"][kick] for name in (BASE,NEW)]
                        decisions[label] = [a,b]
                        if abs(b)>=abs(a):
                            missed.append(label)
            check("even",(o.eliminate(*even,u,d)-prior["a"])*u)
            check("floor",np.maximum(0.,prior["bound"]-np.maximum(*observed)))
    if len(decisions)!=8 or set(rows)!=set(old["rows"]):
        flags.append("incomplete")
    return dict(sources=SOURCES,inputs=ids,tests=TESTS,flags=flags,maximum=maximum,
                decisions=decisions,missed=missed,counts=counts,channels=CHANNELS,
                launches=v.s.r.LAUNCH,cut=cut,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = max(z["errors"].values())>TOL
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"] or z["missed"])
    verdict("gap" if fail else "diagnostic")
