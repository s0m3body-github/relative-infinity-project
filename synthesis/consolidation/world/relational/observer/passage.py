"""One continuous physical history on the compact eight-station track."""
from math import sin,cos,pi,sqrt
import numpy as np
from . import courier as c, tandem
from ..reflector.batch import run, tests

HERE = c.HERE
FILES = c.FILES+[HERE/f for f in ("courier.py","test_passage.py")]
CASES = {s+str(j):(j-1 if s=="below" else j,1 if s=="below" else -1,"normal")
         for j in c.SELECT for s in ("below","above")}
CASES.update({s:(317 if s in ("silent","unplug") else 352,0,s)
              for s in c.CONTROLS if s!="tie"})
PARTS = ["tests","isolate"]+[k+"-"+s for s in CASES for k in ("ode","flow")]
B = c.terminal("short")


def prepare(case):
    rank,offset,test = case
    s = c.sample(rank,offset)
    x,p = [16.,16.+B,6.+B/2],[c.M/2,-c.M/2,0.]
    m = [c.M]*3
    z = np.zeros((27,4),complex)
    z[0,2] = 1.
    e = [(3,1,2,2)]
    if test!="unplug":
        e.append((4,1,0,2))
    for j,k,sign,X in c.layout("short"):
        a = len(x)
        x.extend([X-4.,X,X-11.])
        p.extend([1.,0.,1.])
        m.extend([1.,1.,1.])
        z[a,0] = sqrt(float(s))
        beta = c.ALPHA-pi*float(c.G[j-1])/6
        z[a+1,:2] = cos(beta),sin(beta)
        action = c.turn(test,j,sign)/40.
        z[a+1,2+int(action<0)] = sqrt(abs(action))
        e.extend([(1,a+1,a,0),(3,a+1,a+2,0),(0,a+1,0,2)])
    return (np.array(x),np.array(p),np.array(m),z,np.array(e,dtype=np.int64)),np.array(
        [6,26,B-8,B+2,B+64,B+80],dtype=np.int64)


def truth(case):
    return c.reduced(case[0],case[1],"short",case[2])


def measure(case,state,y,peak,size):
    x,p,m,z,e = state
    rank,offset,test = case
    start = tandem.budget(np.column_stack((x,p,z)),m,e)
    err = np.maximum(peak,np.max(abs(np.array([tandem.budget(f,m,e)-start for f in y])),axis=0))
    flags = [label for label,d,lim in zip(("energy","momentum","action"),err,(2.e-5,1.e-8,1.e-8))
             if not d<lim]
    before,done,held,decision,late,end = y
    result = truth(case)
    speed = end[2,1].real/c.M
    pred = result["answer"][0]
    memory = float(abs(held[0,5])**2)
    pop = float(abs(decision[1,5])**2)
    stages = done[4::3,1].real
    want = [int(rank>=j) for j in c.SELECT]
    defect = float(max(abs(stages-want)))
    tag = float(max(abs(held[0,0].real-(16+(B-8)/2)),abs(held[0,1].real-c.M/2)))
    clearance = float(min(abs(held[k,0]-held[0,0]) for k in range(4,27,3)))
    for label,check in [
            ("loading",defect<1.e-5),("neutral",tag<1.e-6),("detached",clearance>1),
            ("population",abs(pop-result["pop"][0])<1.e-4),
            ("export",abs(memory-pop)<1.e-6 or test=="unplug"),
            ("speed",max(abs(speed+.5*pred),abs(late[2,1].real/c.M+.5*pred))<1.e-5),
            ("outgoing",min(abs(t[1,0]-t[2,0]) for t in (late,end))>1)]:
        if not check:
            flags.append(label)
    return dict(level=size,initial=start.tolist(),residual=err.tolist(),stations=stages.tolist(),
                transfer_error=defect,clearance=clearance,neutral=tag,memory=memory,
                output=pop,speed=float(speed),expected=pred,flags=flags)


def isolate():
    # The unmodified system is integrated through output. The *separate*
    # counterfactual starts from actual states and retains the three local bodies.
    last = c.front("short")["centre"]
    case = CASES["above318"]
    state,_ = prepare(case)
    times = np.array([last-.25,last+.25,B-8,B+80])
    y = tandem.direct(state,times)
    rows = []
    for t,f in zip(times[:3],y[:3]):
        isolated = (f[:3,0].real.copy(),f[:3,1].real.copy(),state[2][:3].copy(),
                    f[:3,2:].copy(),state[4][:2].copy())
        out = tandem.direct(isolated,np.array([B+2-t,B+80-t]))
        target = float(out[-1,2,1].real/c.M)
        observed = float(abs(f[0,5])**2)
        expected = c.reduced(case[0],case[1],"short",cut=t)["pop"][0]
        # Removing the write links has zero instantaneous interaction energy here.
        coupling = float(tandem.budget(f,state[2],state[4])[0]-
                         tandem.budget(f,state[2],state[4][state[4][:,0]!=0])[0])
        rows.append(dict(cut=float(t),pop=observed,expected=expected,
                         target=target,removed=coupling))
    flags = [u["cut"] for u,a in zip(rows,(-.5,0.,0.)) if abs(u["target"]-a)>=1.e-5
             or abs(u["pop"]-u["expected"])>=1.e-4 or abs(u["removed"])>=1.e-8]
    if abs(y[-1,2,1].real/c.M-rows[-1]["target"])>=1.e-5:
        flags.append("natural")
    return dict(cuts=rows,natural=float(y[-1,2,1].real/c.M),flags=flags)


def vector(row):
    return np.array([*row["stations"],row["memory"],row["output"],row["speed"]])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_passage")
    if part=="isolate":
        return isolate()
    mode,name = part.split("-")
    case = CASES[name]
    state,times = prepare(case)
    levels = []
    if mode=="ode":
        levels.append(measure(case,state,tandem.direct(state,times),np.zeros(3),"DOP853"))
    else:
        for size in (128,512,1024,2048,4096,8192):
            out,_,peak,_ = tandem.world.integrate(*(x.copy() for x in state),times,size)
            current = measure(case,state,out,peak,size)
            if levels:
                d = float(np.max(abs(vector(current)-vector(levels[-1]))))
                current["change"] = d
                if d>=1.e-5:
                    current["flags"].append("refinement")
            levels.append(current)
            if len(levels)>1 and not current["flags"]:
                break
    return dict(levels=levels,flags=levels[-1]["flags"])


def review(rows):
    flags,summary = [],{}
    for case in CASES:
        levels = rows["flow-"+case]["levels"]
        a,b = levels[-1],rows["ode-"+case]["levels"][0]
        diff = float(np.max(abs(vector(a)-vector(b))))
        if diff>=1.e-5:
            flags.append(case)
        summary[case] = dict(speed=a["speed"],answer=a["expected"],pop=a["memory"],diff=diff,
                             level=a["level"],rejected=sum(bool(r["flags"]) for r in levels[:-1]))
    return dict(cases=summary,rejected=sum(r["rejected"] for r in summary.values()),
                max_difference=max(r["diff"] for r in summary.values()),
                max_budget={mode:np.max([rows[mode+"-"+case]["levels"][-1]["residual"]
                                         for case in CASES],axis=0).tolist() for mode in ("flow","ode")},
                flags=flags)


if __name__=="__main__":
    run("observer-passage",PARTS,FILES,evaluate,review)
