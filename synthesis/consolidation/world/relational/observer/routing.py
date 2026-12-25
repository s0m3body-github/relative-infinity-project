"""One incoming velocity, permanent links. The active path is an output."""
from math import cos, sin, sqrt, pi
import numpy as np
from ..reflector.batch import run, tests
from . import catalogue, writer_code as bank, tandem

HERE = catalogue.HERE
FILES = catalogue.FILES+bank.FILES+[HERE/f for f in (
    "catalogue.py","writer_code.py","test_routing.py","observer-writer-code.json")]
GAINS = tuple(map(bank.gain,range(15)))+catalogue.GAINS+(bank.gain(14),)*2
CUTS = tuple((l+r)/2 for l,r in bank.CUTS)
V = sqrt(2/3)
NAMES = [f"route-{i}" for i in range(22)]+[f"bank-{i}" for i in range(20)]
PARTS = ["tests"]+[mode+"-"+case for mode in ("flow","ode") for case in NAMES]


def layout():
    """For every threshold give its depth and the label of the incident mass."""
    tree = []
    def visit(lo,hi,incoming,depth):
        if lo<hi:
            j = (lo+hi+1)//2
            tree.append((depth,j,incoming))
            visit(lo,j-1,incoming,depth+1)
            visit(j,hi,j,depth+1)
    visit(0,14,0,0)
    return sorted(tree)


def routed(i):
    # Index 0 is the writer. Body 1 starts the search. Threshold j sits on j+1.
    x,p = np.zeros(16),np.zeros(16)
    m = np.ones(16)
    z = np.zeros((16,4),complex)
    x[1] = -8
    p[0],p[1] = 1.,(0. if i==21 else V)
    z[0,0] = sqrt(float(GAINS[i]))
    links = []
    for k,(_,j,partner) in enumerate(layout(),1):
        x[j+1] = 24*k
        angle = pi*float(1-CUTS[j-1])/6
        z[j+1,:2] = cos(angle),sin(angle)
        if i!=20:
            links.append((1,j+1,0,0))
        links.append((3,j+1,partner+1,0))
    return x,p,m,z,np.array(links,dtype=np.int64)


def prepare(name,i):
    if name=="route":
        return routed(i),np.arange(1,641,dtype=np.int64)
    state,_ = bank.prepare(0)
    state[3][0,0] = sqrt(float(GAINS[i]))
    return state,np.arange(1,161,dtype=np.int64)


def identity(speeds):
    live = np.flatnonzero(speeds>.4)
    return int(live[0]) if len(live)==1 else -1


def region(i):
    return sum(GAINS[i]>g for g in CUTS)


def path(k):
    lo,hi = 0,14
    labels = []
    while lo!=hi:
        j = (lo+hi+1)//2
        labels.append(j)
        if k<j:
            hi = j-1
        else:
            lo = j
    return labels


def trace(name,y,links):
    # Unit-spaced observations only for the audit, with no control over the solver.
    trips = []
    for kind,j,k,_ in links:
        if kind!=3:
            continue
        close = abs(y[:,j,0]-y[:,k,0])<1.
        hits = np.flatnonzero(close & ~np.r_[False,close[:-1]])
        for t in hits:
            end = int(t)
            while end+1<len(close) and close[end+1]:
                end += 1
            trips.append([int(t+1),end+1,int(j-1 if name=="route" else (j+1)//2)])
    return sorted(trips)


def score(name,i,state,y,peak,size):
    x,p,m,z,e = state
    initial = tandem.budget(np.column_stack((x,p,z)),m,e)
    errors = np.maximum(peak,np.max(np.abs([tandem.budget(f,m,e)-initial for f in y]),axis=0))
    flags = [label for label,d,lim in zip(("energy","momentum","action"),errors,(2.e-5,1.e-8,1.e-8))
             if not d<lim]
    trips = trace(name,y,e)
    observed = [s[2] for s in trips]
    late = y[[-41,-1]]
    velocities = late[:,1:,1].real
    wanted = np.zeros(len(x)-1)
    k = region(i) if i<20 else (0 if i==20 else -1)
    if name=="route":
        if k!=-1:
            wanted[k] = V
        checks = [identity(v) for v in velocities]
        if observed!=(path(k) if k>=0 else []):
            flags.append("route")
    else:
        for j,speed in enumerate(bank.speeds()):
            wanted[2*j+int(j>=k)] = speed
        checks = []
        for v in velocities:
            try:
                checks.append(bank.decode(v[::2]))
            except ValueError:
                checks.append(-1)
        if sorted(observed)!=list(range(1,15)):
            flags.append("engagement")
    speed_error = float(np.max(abs(velocities-wanted)))
    quiet = min(float(np.min(abs(late[:,a,0]-late[:,b,0]))) for _,a,b,_ in e)
    writer_error = max(abs(y[-1,0,0]-len(y)),abs(y[-1,0,1]-1),max(abs(y[-1,0,2:]-z[0])))
    # The barrier rotates the second mode's phase. Its action remains invariant.
    population = 0.
    for kind,j,_,_ in e:
        if kind!=3:
            continue
        phi = float(1-CUTS[j-2]) if name=="route" else 0.
        angle = (phi+(0. if i==20 else float(GAINS[i])))*pi/6
        population = max(population,abs(abs(y[-1,j,3])**2-sin(angle)**2))
    for label,test in (("speed",speed_error<1.e-5),("separation",quiet>1.),
                       ("writer",writer_error<1.e-6),("loaded",population<1.e-6),
                       ("receipt",checks==[k,k])):
        if not test:
            flags.append(label)
    return dict(level=size,initial=initial.tolist(),residual=errors.tolist(),
                receipt=checks,velocities=velocities[-1].tolist(),speed_error=speed_error,
                clearance=quiet,trips=trips,writer_error=float(writer_error),
                population_error=float(population),flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_routing",__package__+".test_writer_code")
    mode,name,i = part.split("-")
    i = int(i)
    state,times = prepare(name,i)
    levels = []
    if mode=="ode":
        levels.append(score(name,i,state,tandem.direct(state,times),np.zeros(3),"DOP853"))
    else:
        for size in (128,512,1024,2048,4096,8192):
            y,_,peak,_ = tandem.world.integrate(*(x.copy() for x in state),times,size)
            current = score(name,i,state,y,peak,size)
            if levels:
                diff = max(abs(a-b) for a,b in zip(current["velocities"],levels[-1]["velocities"]))
                current["change"] = diff
                if diff>=1.e-5:
                    current["flags"].append("refinement")
            levels.append(current)
            if len(levels)>1 and not current["flags"]:
                break
    return dict(levels=levels,gain=str(GAINS[i]),deadline=int(times[-1]),flags=levels[-1]["flags"])


def review(rows):
    flags,summary = [],{}
    for name in NAMES:
        levels = rows["flow-"+name]["levels"]
        a,b = levels[-1],rows["ode-"+name]["levels"][0]
        diff = max(abs(x-y) for x,y in zip(a["velocities"],b["velocities"]))
        if diff>=1.e-5 or a["receipt"]!=b["receipt"]:
            flags.append([name,"solver"])
        summary[name] = dict(output=a["receipt"][-1],comparisons=len(a["trips"]),
                             last=max((z[1] for z in a["trips"]),default=None),
                             speed_error=a["speed_error"],difference=diff,level=a["level"],
                             rejected=sum(bool(r["flags"]) for r in levels[:-1]))
    for i in range(20):
        if summary[f"route-{i}"]["output"]!=summary[f"bank-{i}"]["output"]:
            flags.append([i,"disagreement"])
    return dict(layout=layout(),cases=summary,rejected=sum(r["rejected"] for r in summary.values()),
                max_difference=max(r["difference"] for r in summary.values()),
                max_budget={mode:np.max([rows[mode+"-"+name]["levels"][-1]["residual"]
                                         for name in NAMES],axis=0).tolist() for mode in ("flow","ode")},
                flags=flags)


if __name__=="__main__":
    run("observer-routing",PARTS,FILES,evaluate,review)
