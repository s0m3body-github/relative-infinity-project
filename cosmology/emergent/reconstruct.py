"""Internal phase readout, inverse widths and distributed spatial phase reconstruction."""
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import radar as r,carrier as c

NAME = "recurring-cosmos-rulers-run"
RECIPE = r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**r.SOURCES, "rulers_grid":sha(RECIPE),
           **{k:sha(r.HERE/k) for k in ("radar_results.json","reconstruct.md","reconstruct.py","test_reconstruct.py")}}
OLD = json.loads((r.HERE/"radar_results.json").read_bytes())
COLUMNS = ["inverse96","inverse_send","integrated_inverse","integrated_ruler","integrated_law","radar"]
METHODS = ("law","frozen","core","ruler")


def read(s,q):
    mid = len(s.x)//2
    m,g = 1+s.phi[mid],1+s.eta*s.phi[mid]
    a = q*g/4
    z = s.z
    u,v = z[:,:,mid].T
    signal = u+v
    if np.min(abs(signal))<1.e-6:
        raise ValueError("lost phase tap")
    grad = sum(k*(z[:,:,mid+j]-z[:,:,mid-j]) for j,k in ((1,.75),(2,-.15),(3,1/60)))*s.n
    rho = abs(z)**2
    width = q/rho[:,:,mid].sum(axis=1)
    core = rho[:,:,mid-16*s.n:mid+16*s.n+1].sum(axis=(1,2))/s.n
    spatial = ((grad[:,0]-grad[:,1])/signal).imag
    nonlinear = -g*((abs(v)**2*u+abs(u)**2*v)/signal).real
    pred = m*(1-np.cos(a))
    return dict(signal=signal,law=m+spatial+nonlinear,inv=1/width,
                ruler=a*np.cos(a)/(width*(1-np.cos(a))),frozen=m*np.cos(a),
                core=m*np.cos(core*g/4),spatial=spatial-pred,nonlinear=nonlinear+2*pred,
                core_gap=q-core,phi=float(s.phi[mid]),
                moment=(rho.sum(axis=1)@s.unit)/s.n)


def accumulate(t,rate):
    return np.vstack((np.zeros((1,2)),np.cumsum((rate[:-1]+rate[1:])*
                      np.diff(t)[:,None]/(4*np.pi),axis=0)))


def times(t,cycles):
    if np.min(np.diff(cycles[:,0]))<=0:
        raise ValueError("no monotone emission clock")
    return np.interp(np.arange(int(cycles[-1,0])+1),cycles[:,0],t)


def range_count(t,cycles,send):
    if send[-1]+2*c.LENGTH>t[-1]:
        raise ValueError("late echo")
    return (np.interp(send+2*c.LENGTH,t,cycles)-np.interp(send,t,cycles))/2


def relative(t,cycles,send):
    u,v = [np.diff(np.interp(send,t,x)) for x in cycles.T]
    x = v/u
    return x/x[0]-1


def peak(x):
    return float(x[np.argmax(abs(x))])


def evaluate(t,rows,step):
    data = {k:np.asarray([x[k] for x in rows]) for k in rows[0]}
    raw = -np.unwrap(np.angle(data["signal"][::2]),axis=0)
    raw -= raw[0].copy()
    clock = raw/(2*np.pi)
    recorded = c.receiver(t[::2],raw.T,c.LENGTH)
    send = times(t[::2],clock)
    target = np.array(recorded["relative_series"])
    take = t[::step]
    cum = {k:accumulate(take,data[k][::step]) for k in (*METHODS,"inv")}
    dist = {k:range_count(take,x[:,0],send[:5]) for k,x in cum.items()}
    echoes = np.array([x["radar"] for x in recorded["first"]])
    own = times(take,cum["law"])[:5]
    independent = range_count(take,cum["law"][:,0],own)[::2]
    inv = data["inv"][:,0]
    change = [inv[8*96]/inv[0],np.interp(send[4],t,inv)/inv[0],
              *(dist[k][4]/dist[k][0] for k in ("inv","ruler","law")),echoes[-1]/echoes[0]]
    growth = np.array(change)-1
    i = int(np.argmax(abs(target)))
    predicted = {k:relative(take,cum[k],send) for k in METHODS}
    error = {k:peak(predicted[k]-target) for k in METHODS}
    w = int(np.argmax(abs(predicted["frozen"]-target)))
    sample = int(np.argmin(abs(t-(send[w]+send[w+1])/2)))
    local = {k:data[k][sample].tolist() for k in ("spatial","nonlinear","frozen","law","core_gap")}
    local.update(t=float(t[sample]),phi=float(data["phi"][sample]))
    log_ratio = {k:np.log(data[k][:,1]/data[k][:,0]) for k in ("law","frozen")}
    log_corr = np.log(data["law"]/data["frozen"])
    identity = np.max(abs(log_ratio["law"]-log_ratio["frozen"]-log_corr[:,1]+log_corr[:,0]))
    return dict(growth=growth.tolist(),increments=np.diff(growth).tolist(),launches=send[:5:2].tolist(),
        independent=independent.tolist(),echoes=echoes.tolist(),echo_error=peak(independent-echoes),
        clock_error=error,at_peak=dict(observed=peak(target),cycle=i,**{k:float(x[i]) for k,x in predicted.items()}),
        local=local,log_identity=float(identity),detectors=r.vector(recorded),series=target.tolist(),
        phase_excursion=float(np.max(abs(np.angle(data["moment"])))*c.LENGTH/(2*np.pi)),
        charge_outside=float(np.max(abs(data["core_gap"]))))


def trial(key):
    pair,mode,eta,load,res = key.split("_")
    s = c.initial(int(res),pair,mode,float(eta),r.LOAD[load])
    s.unit = np.exp(2j*np.pi*s.x/c.LENGTH)
    q = c.charge(s)
    t = np.arange(8*r.DURATION+1)*.125
    rows = [read(s,q)]
    for _ in t[1:]:
        c.advance(s,s.n//8)
        rows.append(read(s,q))
    out,old = [evaluate(t,rows,k) for k in (1,2)]
    out["sample"] = dict(growth=float(max(abs(x-y) for x,y in zip(out["growth"],old["growth"]))),
                         clock=abs(out["clock_error"]["law"]-old["clock_error"]["law"]))
    mode,res = key.rsplit("_",1)
    if mode in OLD["groups"]:
        previous = OLD["groups"][mode][res]
        ref = previous["summary"] if res=="96" else previous
        delta = [abs(x-y) for x,y in zip(out["detectors"],ref["values"],strict=True)]
        delta.append(abs(1/(1+out["growth"][0])-ref["mid_width"]))
        if res=="96":
            delta.extend(abs(x-y) for x,y in zip(out["series"],previous["receiver"]["relative_series"],strict=True))
        out["replay"] = max(delta)
    return out


def summary():
    runs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    groups,flags = {},[]
    for key in GRID["part"]:
        mode,n = key.rsplit("_",1)
        x = runs[key,]["row"]
        groups.setdefault(mode,{})[n] = x
        if x.get("replay",0)>1.e-9 or x["log_identity"]>1.e-10:
            flags.append(key)
    for mode,g in groups.items():
        g["delta"] = {k:abs(g["96"]["clock_error"][k]-g["48"]["clock_error"][k]) for k in METHODS}
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_reconstruct"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(sources=SOURCES,inputs=inputs,tests=tests.testsRun,flags=flags,groups=groups,
                columns=COLUMNS,original_warnings=OLD["warnings"])


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=trial(key)))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
