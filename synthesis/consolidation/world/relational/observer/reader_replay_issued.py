"""Audit at actual quiet times. Keep the original supply job as a discrepancy."""
import numpy as np
from pathlib import Path
from ..reflector.batch import run, tests
from . import resupply as r
from .isolated_world import law, totals, O, B
from . import reuse_world as w

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("test_reader_replay.py","resupply.py","reuse_world.py",
    "reuse-supply-protocol.md","observer-relay.json","isolated_world.py","isolation_ode.py",
    "weather.py","alignment.py","reuse.py","isolation_bounds.py")]
FILES.append("simulator/observer_register.py")
PARTS = ["tests","loop-0","loop-1","loop-9","loop-18","equal-0","equal-1","neutral-1",
         "cut-0","cut-9","darkloop-0","darkloop-9"]


def initial(case):
    # The historical ledger used unit-magnitude seed MULTIPLIERS, even on controls.
    base = w.launch(dict(case,noise=[]))
    action = sum(2+abs(.001*z)**2 for _,z in case["noise"])
    energy = action+len(case["noise"])*(1+1/18)
    momentum = sum(2+s/3 for s,_ in case["noise"])
    return base[0]+energy,base[1]+momentum,base[2]+action


def prepare(case):
    state,log = r.scene(case)
    if case["mode"] in r.WIRED:
        # Receipt ends at +21. The next donor starts to take the supply at +46.
        for j in range(len(log["reads"])-1):
            log["times"][7+4*j] -= 10
    return state,log


@law.njit
def integrate(x,p,m,z,edges,times,size):
    # Same symmetric kick order, evaluating free drift from the last impulse.
    anchor = x.copy()
    epoch = np.zeros(len(x))
    old = p.copy()
    out = np.empty((len(times),len(x),6), np.complex128)
    energy,action = totals(x,p,m,z,edges)
    momentum = np.sum(p)
    errors = np.zeros(3)
    mon = np.array([10.,1.e9])
    cut = 0
    dt = 1./size
    for j in range(1,times[-1]*size+1):
        t = (j-.5)*dt
        for i in range(len(x)):
            x[i] = anchor[i]+(t-epoch[i])*p[i]/m[i]
            old[i] = p[i]
        for direction in (1,-1):
            for row in range(len(edges)):
                k = row if direction==1 else len(edges)-1-row
                kind,f,g,col = edges[k]
                if abs(x[f]-x[g])<1.:
                    law.interact(kind,f,g,x,p,z[:,col:],.5*dt)
        for i in range(len(x)):
            if p[i]!=old[i]:
                anchor[i] = x[i]
                epoch[i] = t
            x[i] = anchor[i]+(j*dt-epoch[i])*p[i]/m[i]
        e,a = totals(x,p,m,z,edges)
        if not np.isfinite(e):
            raise ArithmeticError("nonfinite Hamiltonian")
        errors[0] = max(errors[0],abs(e-energy))
        errors[1] = max(errors[1],abs(np.sum(p)-momentum))
        errors[2] = max(errors[2],abs(a-action))
        if j>=100*size:
            mon[0] = min(mon[0],p[B])
            mon[1] = min(mon[1],x[B]-x[O])
        if j==times[cut]*size:
            out[cut,:,0] = x
            out[cut,:,1] = p
            out[cut,:,2:] = z
            cut += 1
    return out, (energy,momentum,action),errors,mon


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_reader_replay")
    case = r.configure(part)
    state,log = prepare(case)
    original,old_log = r.scene(case)
    if not all(np.array_equal(a,b) for a,b in zip(state,original)):
        raise ArithmeticError("changed preparation")
    times = np.array(log["times"],dtype=np.int64)
    ref = r.expected(case)
    budget = initial(case)
    exact = r.simultaneous(state,times)
    other = r.measure(exact,case,log,ref,budget,state[-1])
    history = []
    prev = None
    for size in (128,256,512,1024,2048,4096,8192,16384,32768):
        y,ini,errors,mon = integrate(*(a.copy() for a in state),times,size)
        result = r.measure(y,case,log,ref,budget,state[-1])
        values = w.vector(result)
        flags = list(result["flags"])
        if np.max(abs(np.array(ini)-budget))>=1.e-10:
            flags.append("launch")
        if not np.all(errors<[2.e-5,1.e-9,1.e-8]):
            flags.append("conservation")
        if not (mon[0]>0 and mon[1]>1):
            flags.append("export")
        diff = abs(y-exact)
        delta = float(diff.max())
        idx = [int(i) for i in np.unravel_index(diff.argmax(),diff.shape)]
        if not delta<5.e-5:
            flags.append("ode")
        change = None if prev is None else max(abs(a-b) for a,b in zip(values,prev))
        if change is not None and not change<1.e-5:
            flags.append("mesh")
        history.append(dict(size=size,values=values,change=change,ode=delta,location=idx,
                            errors=errors.tolist(),blank=mon.tolist(),flags=flags))
        if prev is not None and not flags:
            break
        prev = values
    return dict(prep={k:v for k,v in case.items() if k!="noise"},
                kicks=[[s,w.pair(z)] for s,z in case["noise"]],log=log,initial=list(budget),
                old_initial=list(w.launch(case)),old_times=old_log["times"],reference=ref,
                levels=history,split=result,ode=other,flags=history[-1]["flags"]+other["flags"])


def review(rows):
    return r.review(rows)


if __name__=="__main__":
    run("observer-reader-replay",PARTS,FILES,evaluate,review)
