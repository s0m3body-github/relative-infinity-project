"""Retrospective diagnosis of the unmodified rotor discretization."""
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import rotor, local

CASE = "observability-rotor-balance"
LEVELS = ((256,256),(256,128),(256,64),(16,128))
STARTS = [f"{b}_{n}_{j}" for b,n in LEVELS for j in (4,12)]
REPLAYS = [f"{label}_{gap}_{sign}" for label in STARTS for gap in (0,24)
           for sign in ("plus","minus")]


def rates(m,y):
    # Derivative of H in the discrete translation direction. Each of the
    # three nonlinear terms integrates to zero in the periodic continuum.
    u,v,f,_,_,_,phi,_ = y
    dx = m.ops.dx
    U,V = abs(u)**2,abs(v)**2
    du,dv = dx(u),dx(v)
    dU,dV = 2*(u.conj()*du).real,2*(v.conj()*dv).real
    density = -(U.sum(axis=0)*dV.sum(axis=0)+V.sum(axis=0)*dU.sum(axis=0))
    current = -m.args[-1]*(U[1]-V[1])*(dU[1]-dV[1])
    R,dR = rotor.coupling(u,v,phi)
    variation = rotor.coupling(du,v,phi)[0]+rotor.coupling(u,dv,phi)[0]+dR*dx(phi)
    interaction = m.args[0]*(2*f*dx(f)*R+f*f*variation)
    return np.array([density.sum(),current.sum(),interaction.sum()])/m.n


def ledger(rate,dt,momenta):
    stride = round(.125/dt)
    change = np.array(momenta)-momenta[0]
    assert len(rate)==1+stride*(len(change)-1)
    contributions = np.array([local.simpson(rate[:1+stride*i],dt) if i else np.zeros(3)
                              for i in range(len(change))])
    residual = change-contributions.sum(axis=1)
    idx = np.flatnonzero(abs(change)>=1e-6)
    i = int(abs(change).argmax())
    k = int(abs(residual).argmax())
    return dict(first=float(idx[0]/8) if idx.size else None,
                at_peak=dict(time=i/8,observed=float(change[i]),
                             integral=float(contributions[i].sum()),
                             density=float(contributions[i,0]),current=float(contributions[i,1]),
                             coupling=float(contributions[i,2])),
                unexplained=float(abs(residual[k])),remainder=[k/8,float(residual[k])],
                measured=change.tolist(),integrals=contributions.tolist())


class Audit(rotor.Model):
    def __init__(self,n,b):
        super().__init__(n,48*n,b,1/3,False)
        self.derivatives = []
        self.momenta = []

    def step(self,y,dt):
        self.derivatives.append(rates(self,y))
        return super().step(y,dt)

    def totals(self,y):
        values = super().totals(y)
        self.momenta.append(values["P"])
        if len(self.derivatives)==12*self.n:
            self.derivatives.append(rates(self,y))
        return values

    def report(self):
        # The initial energy ledger and the sample at zero describe one event.
        return ledger(np.asarray(self.derivatives),1/(2*self.n),self.momenta[1:])


def sources():
    files = ("rotor_balance.py","test_rotor_balance.py","rotor_results.json",
             "orthogonal-forecast.md","public_orthogonal_push.json")
    return {**rotor.sources(),**{k:sha(rotor.AREA/k) for k in files}}


def load_rows(recipe,expected):
    packets,ids = parents(CASE+recipe)
    spec = sources()
    result = {}
    for params,files in packets:
        key = params["part"]
        obj = files["reading.json"]
        if "lost" not in obj and (obj["part"]!=key or obj["sources"]!=spec):
            raise ValueError("Mismatched momentum inputs "+key)
        result[key] = obj
    if set(result)!=set(expected):
        raise ValueError("Missing or repeated histories")
    return result,ids


def trial(part):
    head = part.split("_")
    b,n,j = map(int,head[:3])
    x = np.arange(-24*n,24*n)/n
    model = Audit(n,b)
    if len(head)==3:
        state = (np.zeros_like(x),np.zeros_like(x))
    else:
        previous,inputs = load_rows("-start",STARTS)
        source = previous["_".join(head[:3])]
        if "lost" in source:
            raise ValueError("First shot lost")
        state = rotor.coast(*map(np.array,source["state"]),b,int(head[3]))
        if head[4]=="minus":
            j = 16-j
    row,final = rotor.shot(model,x,j,state,0.,2)
    result = dict(part=part,sources=sources(),row=row,account=model.report(),
                  invalid=bool(row["blocked"]))
    if len(head)==3:
        result["state"] = [s.tolist() for s in final]
    else:
        result.update(inputs=inputs,calibration=source["account"],first=source["row"])
    return result


def compare(rows):
    archive = json.loads((rotor.AREA/"rotor_results.json").read_bytes())
    if archive["sources"]!=rotor.sources():
        raise ValueError("The original rotor implementation changed")
    panel,flags,failed,lost = {},[],[],{}
    for key,r in rows.items():
        if "lost" in r:
            lost[key] = r["lost"]
            flags.append(key+" lost")
            continue
        b,n,j,gap,sign = key.split("_")
        a = r["account"]
        row = r["row"]
        old = archive["rows"][f"reuse_{b}_{j}_"+("space" if n=="64" else "fine")]
        earlier = old[gap+"_"+sign]
        difference = float(abs(np.array(row["samples"])[:,:2]-
                               np.array(earlier["samples"])[:,:2]).max())
        previous = earlier["peak"]["P"][1]
        duplicate = n!="256"
        if duplicate and (difference>1e-10 or abs(previous-row["peak"]["P"][1])>1e-9):
            flags.append(key+" replay")
        if row["blocked"] or r["first"]["blocked"]:
            failed.append(key)
        if abs(a["at_peak"]["observed"]-row["peak"]["P"][1])>1e-10:
            flags.append(key+" peak")
        panel[key] = dict(prior=previous,change_of_record=difference,
                          first=a["first"],at_peak=a["at_peak"],unexplained=a["unexplained"],
                          blocked=row["blocked"],calibration=r["first"]["blocked"])
    return dict(panel=panel,flags=flags,failed=failed,lost=lost)


def reduce():
    rows,inputs = load_rows("-run",REPLAYS)
    report = compare(rows)
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("rotor_balance","rotor","reference","selective","local")])
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    if not tests.wasSuccessful():
        report["flags"].append("tests")
    evidence("summary",dict(**report,inputs=inputs,sources=sources(),rows=rows,tests=tests.testsRun,
                             failures=[str(v[0]) for v in tests.errors+tests.failures]))
    verdict("gap" if report["flags"] or report["failed"] else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        rotor.aperture.run_trial(trial)
    else:
        reduce()
