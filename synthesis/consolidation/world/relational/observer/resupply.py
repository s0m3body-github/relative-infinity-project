"""An autonomous excitation supply route and a replay at verified quiet cuts."""
import json
from pathlib import Path
from math import sqrt
import numpy as np
from scipy.integrate import solve_ivp
from ..reflector.batch import run, tests
from . import reuse_world as w, reuse, isolation_ode as direct
from . import isolated_world as world

HERE = Path(__file__).parent
FILES = [HERE/p for p in ("test_resupply.py","reuse-supply-protocol.md","reuse-supply-push.json",
    "observer-relay.json","observer-reuse-world.json","reuse_world.py","weather.py","alignment.py",
    "isolated_world.py","isolation_ode.py","isolation_bounds.py","reuse.py")]
FILES.append("simulator/observer_register.py")
PARTS = ["tests","loop-0","loop-18","loop-9","loop-1","mirror-5","tightdown-0","tightup-0","cut-0","cut-9","darkloop-0","darkloop-9","equal-0","equal-1","neutral-1","left-1","left-2","left-3","left-4","left-5","mirror-1","mirror-2","mirror-3","mirror-4"]
RETRY = [p for p in PARTS if p.startswith(("mirror-","left-","tight"))]
WIRED = ("loop","cut","darkloop")


def inputs():
    return json.loads((HERE/"observer-relay.json").read_bytes())["results"]


def configure(name):
    if name in RETRY:
        return w.config(name)
    mode,n = name.split("-")
    n = int(n)
    if mode in WIRED:
        case = w.config(f"perfect-{n}")
        count = 16 if mode=="loop" else 3
        case["feed"] = [0. if mode=="darkloop" else sqrt(2.)]+[0.]*(count-1)
        case["speeds"] = [1.]*(count-1)+[None]
    else:
        case = w.config("right-5")
        eps = inputs()["alias"]["seed"] if mode=="equal" and n==1 else 0.
        case["n"] = n
        case["noise"] = [(s,p*(eps/.001)) for s,p in case["noise"]]
    case["mode"] = mode
    return case


def scene(case):
    (x,p,m,z,e),log = w.scene(case)
    for i in range(len(log["kicks"])):
        log["times"][4+3*i] -= 1
    if case["mode"] in WIRED:
        relay = len(x)
        edges = [(4,relay,r[0],2) for r in log["reads"][1:]]
        if case["mode"]!="cut":
            edges.extend((4,relay,c,2) for c in log["clears"])
        x,p,m,z,e = (np.append(x,18.),np.append(p,0.),np.append(m,1.),
                     np.vstack((z,np.zeros((1,4),complex))),np.vstack((e,edges)))
        # Measure the transfer to the clearer one unit earlier, before relay contact.
        for j in range(len(log["clears"])):
            log["times"][4+4*j+2] -= 1
    return (x,p,m,z,e),log


def arrivals(case):
    if case["mode"]!="loop":
        return case["feed"]
    return [sqrt(a) for a in inputs()[f'input-{case["n"]}']["inputs"][:-1]]


def expected(case):
    return w.reference(dict(case,feed=arrivals(case)))


def simultaneous(state,times):
    x,p,m,z,e = state
    out = solve_ivp(direct.rhs,(0.,float(times[-1])),np.column_stack((x,p,z)).ravel(),
                    args=(m,e),t_eval=times,method="DOP853",rtol=6.e-14,atol=5.e-16,
                    max_step=.035)
    if not out.success:
        raise ArithmeticError(out.message)
    return out.y.T.reshape(len(times),len(m),6)


def measure(y,case,log,ref,initial,edges):
    feeds = arrivals(case)
    diag = w.check(y,dict(case,feed=feeds),log,ref,initial)
    quiet = min(float(np.min(abs(y[:,i,0]-y[:,j,0]))) for _,i,j,_ in edges)
    diag["minimum_cut_distance"] = quiet
    if quiet<1-1.e-9:
        diag["flags"].append("active cut")
    if case["mode"] in WIRED:
        relay = []
        if np.max(abs(y[:,-1,:2]-[18.,0.]))>1.e-7:
            diag["flags"].append("relay moved")
        for j,(source,c,t) in enumerate(log["reads"]):
            pre,post,clear,end = y[4+j*4:8+j*4]
            received = pre[source,5]
            stored = end[-1,5]
            left = end[log["clears"][j],5] if j<len(log["clears"]) else 0.
            want = feeds[j+1] if j+1<len(feeds) else 0.
            relay.append(dict(received=w.pair(received),stored=w.pair(stored),
                              residual=w.pair(left)))
            if (max(abs(received-feeds[j]),abs(stored-want),abs(pre[-1,5]))>=1.e-5
                or case["mode"]!="cut" and abs(left)>=1.e-5):
                diag["flags"].append("supply")
        diag["relay"] = relay
    return diag

def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_resupply")
    case = configure(part)
    state,log = scene(case)
    times = np.array(log["times"],dtype=np.int64)
    expected_data = expected(case)
    initial = w.launch(case)
    exact = simultaneous(state,times)
    other = measure(exact,case,log,expected_data,initial,state[-1])
    levels = []
    prev = None
    for size in (128,256,512,1024,2048,4096,8192,16384,32768):
        y,ini,errors,mon = world.integrate(*(a.copy() for a in state),times,size)
        result = measure(y,case,log,expected_data,initial,state[-1])
        vals = w.vector(result)
        flags = list(result["flags"])
        if np.max(abs(np.array(ini)-initial))>=1.e-10:
            flags.append("launch")
        if not np.all(errors<[2.e-5,1.e-9,1.e-8]):
            flags.append("conservation")
        if not (mon[0]>0 and mon[1]>1):
            flags.append("export")
        delta = np.abs(y-exact)
        difference = float(delta.max())
        idx = [int(i) for i in np.unravel_index(delta.argmax(),delta.shape)]
        if not difference<5.e-5:
            flags.append("ode")
        change = None if prev is None else max(abs(a-b) for a,b in zip(vals,prev))
        if change is not None and not change<1.e-5:
            flags.append("mesh")
        levels.append(dict(size=size,values=vals,change=change,ode=difference,location=idx,
                           errors=errors.tolist(),blank=mon[:2].tolist(),flags=flags))
        if prev is not None and not flags:
            break
        prev = vals
    return dict(prep={k:v for k,v in case.items() if k!="noise"},
                kicks=[[s,w.pair(z)] for s,z in case["noise"]],log=log,initial=list(initial),
                reference=expected_data,levels=levels,split=result,ode=other,
                flags=levels[-1]["flags"]+["ode "+f for f in other["flags"]])


def review(rows):
    runs = [r for p,r in rows.items() if p!="tests"]
    steps = [r["levels"][-1] for r in runs]
    launches = {part:[i+1 for i,r in enumerate(z["split"]["reads"]) if r["target"]>.16]
                for part,z in rows.items() if part!="tests"}
    delta = {}
    for solver in ("ode","split"):
        a,b = (rows[f"equal-{n}"][solver] for n in (0,1))
        delta[solver] = dict(d=abs(a["d"]-b["d"]),
                            action=max(abs(x["action"]-y["action"])
                                       for x,y in zip(a["reads"],b["reads"])),
                            primary=float(np.max(abs(np.array(a["primary"])-b["primary"]))))
    flags = [p for p in PARTS if rows[p]["flags"]]
    for part in ("loop-0","loop-1","loop-9","loop-18"):
        if launches[part]!=inputs()["input-"+part.split("-")[1]]["launches"]:
            flags.append("miss "+part)
    for part,want in (("equal-0",[1,2]),("equal-1",[1,2]),("neutral-1",[]),
                      ("cut-0",[1]),("cut-9",[]),("darkloop-0",[]),("darkloop-9",[])):
        if launches[part]!=want:
            flags.append("control "+part)
    if any(v["d"]>=1.e-5 or v["action"]>=1.e-5 or v["primary"]<=1.e-4 for v in delta.values()):
        flags.append("collision")
    return dict(launches=launches,delta=delta,
                peak=np.max([z["errors"] for z in steps],axis=0).tolist(),
                maximum_ode=max(z["ode"] for z in steps),
                maximum_change=max(z["change"] for z in steps),
                minimum_clearance=min(r[s]["minimum_cut_distance"] for s in ("split","ode") for r in runs),
                earlier=sum(bool(z["flags"]) for r in runs for z in r["levels"][:-1]),
                flags=flags)


if __name__=="__main__":
    run("observer-resupply",PARTS,FILES,evaluate,review)
