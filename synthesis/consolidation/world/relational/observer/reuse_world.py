"""All supplies present at launch. Only the external comparison knows the label."""
from math import atan, cos, sin, sqrt, pi, degrees, radians
from pathlib import Path
import numpy as np
from ..reflector.batch import run, tests
from . import isolated_world as world, isolation_ode as direct
from . import isolation_bounds as flight, reuse, weather
from .isolated_world import O, B, R, S, C, T

HERE = Path(__file__).parent
FILES = [HERE/p for p in ("test_reuse_world.py","reuse-protocol.md","reuse-push.json",
    "reuse-failure-protocol.md","reuse-failure-push.json","isolation_bounds.py",
    "isolated_world.py","isolation_ode.py","alignment.py","reuse.py","weather.py")]
FILES.append("simulator/observer_register.py")
EDGES = ("upper","lower","tightup","tightdown")
PARTS = (["tests"]+[f"read-{i}" for i in range(19)]
         +[f"{mode}-{n}" for mode in (*reuse.MODES,"recover","wait") for n in (0,1,9,17)]
         +[f"{mode}-{n}" for mode in weather.MODES for n in range(1,6)]
         +[f"{mode}-{n}" for mode in EDGES for n in range(18)]
         +["same-9","same-10"])


def eta_star():
    a,b = cos(radians(5.8)),cos(radians(14))
    return degrees(atan((a-b)/(sqrt(255)*(a+b))))


def config(part):
    mode,label = part.split("-")
    n = int(label)
    gain,eta,shift = 1.,0.,0.
    noise = []
    count = 2
    if mode in weather.MODES:
        noise = weather.kicks(mode,n)
        n = 1
    elif mode in EDGES:
        tight = mode.startswith("tight")
        eta = (.045 if tight else .030)*(1 if n==0 else -1)
        gain = .99 if n<=9 else 1.01
        shift = .001 if n==0 else -.001
        count = 3
    elif mode=="same":
        eta = eta_star()*(1 if n==9 else -1)
        gain = .99
    elif mode in ("read","perfect","alternate","wait") and n in (0,9,18):
        count = 6
    elif mode in ("perfect","alternate","low","high","recover"):
        count = 4
    def clear(j):
        if mode in weather.MODES or mode=="recover" and j>=1:
            return 1.
        if mode in EDGES:
            return 1.+(.0002 if tight else .003)*(1 if mode in ("upper","tightup") else -1)
        return reuse.speed(mode,j)
    return dict(mode=mode,n=n,gain=gain,eta=eta,shift=shift,noise=noise,
                feed=[reuse.feed(mode,j) for j in range(count)],
                speeds=[clear(j) if j+1<count else None for j in range(count)])


def scene(case):
    x,p,m,z,edges = world.prepare(case["n"],3,case["gain"],case["eta"])
    x,p,m,z,edges = list(x),list(p),list(m),list(z),list(edges)
    log = dict(kicks=[],reads=[],clears=[],times=[90,100,115,132])
    def add(position,velocity,amplitude=0.):
        x.append(position)
        p.append(velocity)
        m.append(1.)
        z.append(np.array([0.,0.,0.,amplitude],complex))
        return len(x)-1
    def pass_by(t,v,a):
        j = add(12.-t*v,v,a)
        edges.append((4,R,j,2))
        return j
    for i,(direction,phase) in enumerate(case["noise"]):
        t = 136+24*i
        log["kicks"].append((pass_by(t,1.,.001*phase),
                             pass_by(t+7,direction/3,sqrt(2)),
                             pass_by(t+15,1.,0.)))
        log["times"].extend([t+3,t+12,t+19])
    t0 = 160+24*len(case["noise"])+(32 if case["mode"]=="wait" else 0)
    for j,(feed,speed) in enumerate(zip(case["feed"],case["speeds"])):
        t = t0+64*j
        centre = 13.+case["shift"]
        if not j:
            source,collector,target = S,C,T
            x[S],x[C] = centre+t/3,centre-t/3
            z[S][3] = feed
        else:
            source = add(centre+t/3,-1/3,feed)
            collector = add(centre-t/3,1/3)
            target = add(22.,0.)
            edges.extend([(4,R,source,2),(4,collector,R,2),(3,collector,target,2)])
        log["reads"].append((source,collector,target))
        log["times"].extend([t-9,t+8,t+19,t+52])
        if speed:
            log["clears"].append(pass_by(t+14,speed,0.))
    state = (np.array(x),np.array(p),np.array(m),np.array(z),np.array(edges,dtype=np.int64))
    return state,log


def reference(case):
    # Used only outside the two integrators.
    d = flight.lag(case["n"],case["gain"],case["eta"])
    first = d
    positions = []
    for direction,phase in case["noise"]:
        d += direction*weather.lag(36*pi*sqrt(2)*.001*phase.imag)
        positions.append(d)
    u = reuse.contact(d-case["shift"])
    h = 0.
    estimates = []
    for feed,speed in zip(case["feed"],case["speeds"]):
        source,held,c = map(float,u @ (feed,h,0.))
        angle = pi/(2*speed) if speed else 0.
        h = held*cos(angle)
        estimates.append(dict(out=source,held=held,c=c,action=c*c,remaining=h,
                              move=int(c*c>1/24),speed=float(c*c>1/24)/3))
    return dict(first=first,d=d,positions=positions,reads=estimates)


def pair(c):
    return [float(c.real),float(c.imag)]


def launch(case):
    a = 24+case["n"]*(case["gain"]-1)+sum(x*x for x in case["feed"])
    a += len(case["noise"])*(2.+1.e-6)
    p = 22+sum(2+s/3 for s,_ in case["noise"])+sum(v for v in case["speeds"] if v)
    k = (11+len(case["feed"])/9+len(case["noise"])*(1+1/18)
         +sum(v*v/2 for v in case["speeds"] if v))
    return a+k,p,a


def check(y,case,log,ref,initial):
    faults = []
    def test(value,code):
        if not value and code not in faults:
            faults.append(code)
    d = y[:,R,0].real-12
    h = y[:,R,5]
    test(np.max(abs(y[1:3,O]-[0,0,1,0,0,0]))<1.e-7 and
         np.max(abs(y[3:,O]-[0,0,.5,sqrt(.75),0,0]))<1.e-7,"body")
    test(np.all(y[1:,B,1].real>0) and np.min(y[1:,B,0].real-y[1:,O,0].real)>1
         and abs(y[-1,B,1]-1)<5.e-7,"return")
    test(np.max(abs(y[2:,R,1]))<5.e-7,"rest")
    test(np.max(abs(d[2:4]-ref["first"]))<1.e-5,"initial displacement")
    pos = 4
    impulses = []
    for (seed,incoming,empty),(_,phase),expected in zip(log["kicks"],case["noise"],ref["positions"]):
        test(abs(h[pos]-phase*.001)<1.e-6 and abs(h[pos+2])<1.e-6,"installation")
        test(max(abs(d[pos]-d[pos-1]),abs(d[pos+1]-expected),abs(d[pos+2]-expected))<1.e-5,"kick")
        test(abs(y[pos+1,incoming,1].real*case["noise"][len(impulses)][0]-1/3)<5.e-7,"pass")
        impulses.append(dict(after=float(d[pos+2]),seed=pair(h[pos]),held=pair(h[pos+1]),
                             blank=pair(h[pos+2]),exported=pair(y[pos+2,empty,5])))
        pos += 3
    test(np.max(abs(d[pos:]-ref["d"]))<1.e-5,"drift")
    reads = []
    for j,((s,c,t),expected) in enumerate(zip(log["reads"],ref["reads"])):
        pre,post,clear,end = y[pos:pos+4]
        action = float(abs(post[c,5])**2)
        speed = float(end[t,1].real)
        test(abs(post[c,5]-expected["c"])<1.e-5 and abs(action-expected["action"])<1.e-5
             and abs(action-abs(end[c,5])**2)<1.e-8,"collector")
        test(abs(post[s,5]-expected["out"])<1.e-5 and abs(post[R,5]-expected["held"])<1.e-5
             and abs(clear[R,5]-expected["remaining"])<1.e-5,"relay")
        test(abs(speed-expected["speed"])<1.e-5 and abs(speed-y[-1,t,1])<1.e-8,"target")
        test(abs(2*action/3-1/36)>1.e-5 and abs(end[t,0]-end[c,0])>1
             and ((end[t,0]-end[c,0])*(end[t,1]-end[c,1])).real>0,"unfinished")
        exported = 0. if case["speeds"][j] is None else clear[log["clears"][sum(
            v is not None for v in case["speeds"][:j])],5]
        account = (abs(clear[R,5])**2+abs(exported)**2+action+abs(post[s,5])**2
                   -abs(pre[R,5])**2-case["feed"][j]**2)
        test(abs(account)<1.e-7,"channel balance")
        reads.append(dict(start=pair(pre[R,5]),source=pair(post[s,5]),held=pair(post[R,5]),
                          collected=pair(post[c,5]),action=action,remaining=pair(clear[R,5]),
                          exported=pair(exported),target=speed,action_residual=float(account)))
        pos += 4
    end = y[-1]
    actions = np.sum(abs(end[:,2:])**2,axis=1)
    kinetic = .5*end[:,1].real**2
    kinetic[O] /= 10
    residual = np.array([sum(kinetic)+sum(actions),sum(end[:,1].real),sum(actions)])-initial
    test(np.all(abs(residual)<[2.e-5,1.e-9,1.e-8]),"endpoint totals")
    return dict(d=float(d[-1]),ref_speed=float(np.max(abs(y[2:,R,1]))),
                before=pair(y[0,O,2]),new=[pair(v) for v in y[3,O]],primary=[pair(v) for v in end[R,2:4]],
                final_xp=end[:,:2].real.tolist(),actions=actions.tolist(),kinetic=kinetic.tolist(),
                residuals=residual.tolist(),reads=reads,impulses=impulses,flags=faults)

def vector(check):
    return [check["d"]]+[u[k] for u in check["reads"] for k in ("action","target")]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_reuse_world")
    case = config(part)
    state,log = scene(case)
    times = np.array(log["times"],dtype=np.int64)
    expected = reference(case)
    initial = launch(case)
    exact = direct.integrate(state,times)
    other = check(exact,case,log,expected,initial)
    levels = []
    prev = None
    for size in (128,256,512,1024,2048,4096,8192):
        y,ini,errors,mon = world.integrate(*(a.copy() for a in state),times,size)
        result = check(y,case,log,expected,initial)
        vals = vector(result)
        flags = list(result["flags"])
        if np.max(abs(np.array(ini)-initial))>=1.e-10:
            flags.append("launch")
        if not np.all(errors<[2.e-5,1.e-9,1.e-8]):
            flags.append("conservation")
        if not (mon[0]>0 and mon[1]>1):
            flags.append("export")
        difference = float(np.max(abs(y-exact)))
        if not difference<5.e-5:
            flags.append("ode")
        change = None if prev is None else max(abs(a-b) for a,b in zip(vals,prev))
        if change is not None and not change<1.e-5:
            flags.append("mesh")
        levels.append(dict(size=size,values=vals,change=change,ode=difference,
                           errors=errors.tolist(),blank=mon[:2].tolist(),flags=flags))
        if prev is not None and not flags:
            break
        prev = vals
    return dict(prep={k:v for k,v in case.items() if k!="noise"},
                kicks=[[s,pair(z)] for s,z in case["noise"]],log=log,initial=list(initial),
                reference=expected,levels=levels,split=result,ode=other,
                flags=levels[-1]["flags"]+["ode "+f for f in other["flags"]])


def review(rows):
    data = [rows[p] for p in PARTS[1:]]
    levels = [z["levels"][-1] for z in data]
    def moves(p):
        return [int(z["target"]>.16) for z in rows[p]["split"]["reads"]]
    return dict(first=[i for i in range(18) if moves(f"read-{i}")[0]],
                second=[i for i in range(18) if moves(f"read-{i}")[1]],
                pairs=[i for i in range(1,6) if moves(f"right-{i}")[0]],
                matched=abs(rows["same-9"]["ode"]["d"]-rows["same-10"]["ode"]["d"]),
                maximum_ode=max(z["ode"] for z in levels),
                maximum_change=max(z["change"] for z in levels),
                peak=np.max([z["errors"] for z in levels],axis=0).tolist(),
                least_speed=min(z["blank"][0] for z in levels),
                earlier=sum(bool(level["flags"]) for row in data for level in row["levels"][:-1]),
                sizes={str(k):sum(z["size"]==k for z in levels)
                       for k in (256,512,1024,2048,4096,8192)},
                flags=[p for p in PARTS if rows[p]["flags"]])


if __name__=="__main__":
    run("observer-reuse-world",PARTS,FILES,evaluate,review)
