"""Independent ray tracing, signed displacement and phase at the two completions."""
from collections import Counter
import json
import numpy as np
from rip_queue.data import sha
from . import scheduled, return_span as r

u,b,p,o = r.u,r.b,r.p,r.o


def sequence(t,x,y,clock,start,L):
    if min(np.diff(clock))<=0:
        raise ArithmeticError("clock")
    def at(a,z):
        return np.interp(a,t,z)
    def ray(X,Y,s,extra=0.):
        return o.travel(t,X,Y,np.array([s]),extra)[0]
    def reflected(s):
        if not 0<at(s,y-x)<L:
            raise ArithmeticError("branch")
        event = ray(x,y,s)
        return event,ray(-y,-x,event)
    r1,f = reflected(start)
    a = ray(-x,-x,f,L)
    g = ray(x,x,start,L)
    r2,c = reflected(g)
    v = t+x
    ca,cc = at(a,clock),at(c,clock)
    dv = at(a,v)-at(c,v)
    dx = at(r2,y)-at(r1,y)
    def h(k):
        return k+k**3/(clock[-1]-clock[0])**2
    return dict(times=[float(i) for i in (r1,f,a,g,r2,c)],cycles=float(ca-cc),
                relabel=float(h(ca)-h(cc)),dv=float(dv),dx=float(dx))


def schedule(records,observer,step):
    t,x,y,a,c = map(np.array,zip(*records[::step]))
    end,why = r.gate(t,x,y,a,c)
    if observer:
        x,y,a = y,x,c
    t,x,y = t[:end],x[:end],y[:end]
    clock = -np.unwrap(np.angle(a[:end]))/(2*np.pi)
    good,bad = {},{}
    for s in range(0,577,4):
        sign = 1 if np.interp(s,t,y-x)>0 else -1
        try:
            v = sequence(t,sign*x,sign*y,clock,float(s),96.)
            good[s] = dict(v,orientation=sign)
        except ArithmeticError as e:
            bad[s] = str(e)
    return good,bad


def panel(records,observer,detail):
    good,bad = schedule(records,observer,1)
    half,_ = schedule(records,observer,2)
    shared = [i for i in good if i in half and good[i]["orientation"]==half[i]["orientation"]]
    result = dict(valid=len(good),rejected=dict(Counter(bad.values())),
        pos=sum(v["dv"]>1.e-9 for v in good.values()),
        neg=sum(v["dv"]<-1.e-9 for v in good.values()),
        defect=max((abs(v["dv"]+2*v["dx"]) for v in good.values()),default=0.),
        mismatch=[k for k,v in good.items() if abs(v["dv"])>1.e-9 and
                  min(v["cycles"]*v["dv"],v["relabel"]*v["dv"])<=0],
        cadence_count=len(shared),cadence=max((abs(half[i]["dv"]-good[i]["dv"]) for i in shared),default=0.))
    if detail:
        result.update(readings=good,missing=bad)
    return result


def trial(key):
    pair,gap,kick,load,grid = key.split("_")
    n,gap = int(grid),int(gap)
    state = b.boost(pair,n,gap,u.q.LOADS[load],b.SPEEDS[kick])
    shift = np.exp(2j*np.pi*(np.arange(-48*n,48*n)/n)/96)
    prev = np.array([0.,float(gap)])
    charge,marks = [],[]
    ok = True
    for i in range(4609):
        if i:
            u.q.step(state,n,n//4)
        points = [p.centre(z,n,shift,j) for z,j in zip(state.z,prev)]
        pos,taps,strength = (np.array(v) for v in zip(*points))
        if min(strength)<.25 or not np.all(np.isfinite(points)):
            break
        charge.append((i/4,*pos,*taps))
        if ok:
            try:
                mark = [u.read(z,n,c) for z,c in zip(state.z,prev)]
                marks.append((i/4,mark[0][1],mark[1][1],mark[0][2],mark[1][2]))
            except ArithmeticError:
                ok = False
        prev = pos
    out = {}
    detail = key.startswith("AB_20_mid_light_")
    for detector,data in (("marks",marks),("charge",charge)):
        if len(data)<2:
            raise ArithmeticError("no launch")
        q = r.evaluate(data,1)
        if q["reason"]=="horizon" and len(data)<4609:
            q["reason"]="root" if detector=="marks" and not ok else "dispersion"
        out[detector] = dict(reference=q,first=panel(data,0,detail),second=panel(data,1,detail))
    return out


def reduce(rows,flags):
    old = json.loads((scheduled.AREA/"span_guard_results.json").read_bytes())["rows"]
    defect = replay = 0.
    panels = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        for instrument,u0 in v.items():
            ref = u0["reference"]
            prior = old[key][instrument]
            for f in ("crossings","reason","last"):
                if ref[f]!=prior[f]:
                    flags.append(key+" "+instrument+" "+f)
            for f in ("long","local"):
                if len(ref[f])!=len(prior[f]):
                    flags.append(key+" "+f)
                    continue
                replay = max(replay,max(map(abs,np.subtract(ref[f],prior[f])),default=0.))
            for emitter in ("first","second"):
                q = u0[emitter]
                defect = max(defect,q["defect"])
                if q["mismatch"] or q["defect"]>1.e-9:
                    flags.append(key+" "+instrument+" "+emitter)
                if "readings" in q:
                    panels.setdefault(instrument+"_"+emitter,{})[key.rsplit("_",1)[1]]=q["readings"]
    if replay>1.e-7:
        flags.append("original echo")
    comparison = {}
    for k,data in panels.items():
        if len(data)!=3:
            flags.append("missing "+k)
            continue
        a,b,c = [data[i] for i in ("8","16","32")]
        common = [j for j in c if j in a and j in b and a[j]["orientation"]==b[j]["orientation"]==c[j]["orientation"]]
        comparison[k] = dict(common=len(common),sign_change=[j for j in common if
            len({int(np.sign(row[j]["dv"])) for row in (a,b,c)})!=1],
            spread=max((abs(b[j]["dv"]-c[j]["dv"]) for j in common),default=0.))
    return dict(comparison=comparison,max_defect=float(defect),replay=float(replay))


if __name__=="__main__":
    scheduled.study("crossed-echo","crossed_echo",{k:sha(scheduled.AREA/k) for k in (
        "crossed_forecast.md","return_span.py","passage.py","binding_order.py","signal_order.py",
        "scale_release.py","second_scale.py","background_binding.py","carrier.py","field_fall.py",
        "span_guard_results.json")},trial,reduce)
