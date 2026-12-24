"""Quarter-step equal-gap velocity tests and genuinely new withheld launches."""
import numpy as np
from rip_queue.data import sha
from . import scheduled, turn_archive as t0, ring_escape as e


def launch(pair,mode,L,n,v):
    a,_ = e.launch(pair,20,L,n,v,mode)
    if mode=="static":
        a.nu = 0.
    return a


def events(t,g,v,d):
    result = dict(turn=None,levels={},equal=None,eligible=False)
    if len(t)<5:
        return result
    j = int(np.argmax(g))
    result["observed"] = [float(t[j]),float(g[j])]
    if j<1 or j>=len(g)-1 or g[j]<d+.0025 or g[j]-g[-1]<.0025:
        return result
    step = t[1]-t[0]
    slope = (g[j+1]-g[j-1])/2
    curvature = g[j-1]+g[j+1]-2*g[j]
    dx = -slope/curvature if curvature<0. else 0.
    T,R = float(t[j]+step*dx),float(g[j]+slope*dx/2)
    result.update(turn=[T,R],eligible=True,historical=bool(g[j]>=d+.05 and g[j]-g[-1]>=.05))
    def when(r,side):
        if side>0:
            z = np.flatnonzero((g[:j]<r)&(g[1:j+1]>=r))
        else:
            z = np.flatnonzero((g[j:-1]>r)&(g[j+1:]<=r))+j
        if not len(z):
            return None
        i = z[0]
        return float(t[i]+step*(r-g[i])/(g[i+1]-g[i]))
    result["equal"] = when(d,-1)
    if result["equal"] is not None:
        result["asymmetry"] = result["equal"]-2*T
    levels = [(str(i),d+(R-d)*i/100) for i in (25,50,75)]
    for name,r in levels+[(f"x{x}",x) for x in (20.25,21,24,32)]:
        a,b = when(r,1),when(r,-1)
        if a is None or b is None or a-1<t[0] or b+1>t[-1] or a+1>=T or b-1<=T:
            continue
        def velocity(x,half):
            return (np.interp(x+half,t,g)-np.interp(x-half,t,g))/(2*half)
        def pair(h):
            return velocity(a,h),velocity(b,h)
        u,w = pair(.5)
        U,W = pair(1.)
        delta = (u*u-w*w)/4
        result["levels"][name] = dict(r=float(r),times=[a,b],speed=[float(u),float(w)],
             H=float(delta),normalized=float(delta/v**2),
             cadence=float((delta-(U*U-W*W)/4)/v**2),asymmetry=a+b-2*T,
             potentials=[float(v*v-y*y/4) for y in (u,w)])
    return result


def trial(key):
    pair,mode,ring,kick,res = key.split("_")
    L,n = int(ring),int(res)
    v = int(kick)/10000
    a = launch(pair,mode,L,n,v)
    x = e.grid(L,n)
    phase = np.exp(2j*np.pi*x/L)
    prev = np.array([0.,20.])
    initial = np.sum(abs(a.z)**2,axis=(1,2))/n
    E = float(e.p.energy(a,n).sum()) if mode!="off" else None
    gap,marks,bkg = [],[],[]
    stop = "horizon"
    mark_status = "tracked"
    drift,loss,kept = 0.,0.,1.
    for i in range(9217):
        if i:
            e.q.step(a,n,n//4)
        points = [e.centre(z,n,phase,prev[j],L) for j,z in enumerate(a.z)]
        if not np.all(np.isfinite(points)) or min(k[2] for k in points)<.25:
            stop = "dispersion"
            break
        pos = np.array([row[0] for row in points])
        if i and max(abs(pos-prev))>=.25:
            stop = "speed"
            break
        prev = pos
        g = float(pos[1]-pos[0])
        gap.append(g)
        if mark_status=="tracked":
            try:
                local = []
                for z,j in zip(a.z,pos):
                    mid = int(round(n*j))
                    local.append(mid/n+e.f.mark(np.roll(z,-mid,axis=1),n))
                taps = [e.tap(z,n,j) for z,j in zip(a.z,local)]
                marks.append((i/4,*local,*taps))
            except ArithmeticError:
                mark_status = "root"
        if g>=L/2:
            stop = "antipode"
        if g<19.95:
            stop = "return"
        if i%64==0 or stop!="horizon":
            den = np.sum(abs(a.z)**2,axis=1)/n
            mask = abs((x[None,:]-pos[:,None]+L/2)%L-L/2)<8
            kept = min(kept,float(min(np.sum(den*mask,axis=1)/initial)))
            loss = max(loss,float(max(abs(den.sum(axis=1)-initial))))
            if E is not None:
                drift = max(drift,abs(float(e.p.energy(a,n).sum())/E-1))
            idx = (len(x)//2+np.rint(n*pos).astype(int))%len(x)
            bkg.append([i/4,g,float(np.mean(a.h[1])),float(a.h[1,idx[0]]),float(a.h[1,idx[1]])])
        if stop!="horizon":
            break
    if len(gap)<5:
        raise ArithmeticError("no charge record")
    t = np.arange(len(gap))/4
    q = events(t,np.array(gap),v,20.)
    local = dict(turn=None,eligible=False,levels={})
    if len(marks)>4:
        times,X,Y,A,B = map(np.array,zip(*marks))
        j,cause = e.r.gate(times*(96/L),X*(96/L),Y*(96/L),A,B)
        if cause!="horizon":
            mark_status = cause
        local = events(times[:j],(Y-X)[:j],v,20.)
        local["last"] = float(times[j-1]) if j else None
    bad = drift>.01 or loss>1.e-7 or stop in ("dispersion","speed")
    for detector in (q,local):
        if bad:
            detector["eligible"]=False
    return dict(stop=stop,mark_status=mark_status,last=float(t[-1]),charge=q,mark=local,
        drift=drift if E else None,loss=loss,kept=kept,invalid=bad,history=bkg[::4])


def combine(data,train):
    v = t0.alternate(data,20.,train)
    v["errors"] = t0.errors(v["tests"])
    q = [r for r in v["tests"] if "skip" not in r and r["speed"]<=.03]
    v["common"] = t0.errors(q)
    return v


def reduce(rows,flags):
    panels,summary = {},{}
    for k,v in rows.items():
        name,kick,n = k.rsplit("_",2)
        if v.get("invalid"):
            flags.append(k+" drift or path")
        panels.setdefault(name+"_"+n,{})[int(kick)/10] = v
    for name,p in panels.items():
        train = [k for k in sorted(p) if (k<=30 and k%5==0) or (k>30 and k%2==0)]
        out = summary[name] = {}
        for detector in ("charge","mark"):
            a = {k:v.get(detector,dict(eligible=False)) for k,v in p.items()}
            out[detector] = combine(a,train)
            sub = {k:v for k,v in a.items() if k<=30}
            out[detector]["without25"] = t0.alternate(sub,20.,[5,10,15,20,30])["tests"]
            checks = {}
            for k,v in sorted(a.items()):
                if not v["eligible"] or "50" not in v["levels"]:
                    continue
                q = v["levels"]["50"]
                checks[str(k)] = [q["normalized"],q["cadence"],v.get("asymmetry"),q["asymmetry"]]
            out[detector]["half"] = checks
    return dict(panels=summary)


if __name__=="__main__":
    scheduled.study("turn-pairs","turn_pairs",{k:sha(scheduled.AREA/k) for k in (
        "turning_forecast.md","ring_escape.py","turn_archive.py","test_turn_archive.py",
        "binding_order.py","carrier.py","passage.py","background_binding.py","signal_order.py",
        "field_fall.py","second_scale.py","scale_release.py","return_span.py")},trial,reduce)
