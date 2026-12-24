"""Independent Yukawa prediction and extended first-passage classification."""
import numpy as np
from rip_queue.data import sha
from . import scheduled, ring_escape as e

mu,alpha = e.q.MU,e.q.ALPHA


def isolated(d,L):
    p = e.f.ss.model("X",16,0.)
    p.angle = .60
    s = e.f.ss.profile(p,2.e-10)
    read = e.f.ss.read(p,s)
    nodes,weights = np.polynomial.legendre.leggauss(7)
    dx = np.diff(s.x)
    x = (s.x[:-1]+(nodes[:,None]+1)*dx/2).ravel()
    W = (weights[:,None]*dx).ravel()
    A,B,_,h = s.sol(x)[:4]
    H = alpha/(2*mu)*(W@(2*np.exp(h)*(A*A-B*B)*np.cosh(mu*x)))
    tail = -np.exp(mu*32)*s.sol(32)[3]
    u = np.sqrt(2*mu*H**2/(alpha*read["M"]))
    def green(r):
        return (np.exp(-mu*r)+np.exp(-mu*(L-r)))/(-np.expm1(-mu*L))
    v = dict(E=read["E"],M=read["M"],H=H,tail=tail,u=u,
             infinity=u*np.exp(-mu*d/2),line=u*np.sqrt(np.exp(-mu*d)-np.exp(-40*mu)),
             ring=u*np.sqrt(green(d)-green(40)),
             trip=np.exp(20*mu)*np.arccos(np.exp(-mu*(40-d)/2))/(mu*u))
    return {k:float(x) for k,x in v.items()}


def classify(hit,back,last):
    if hit is not None and hit<=last and (back is None or hit<back):
        return "radius"
    if back is not None and back<=last:
        return "return"
    return "unresolved"


def trial(key):
    pair,gap,size,kick,grid = key.split("_")
    d,L,n = int(gap),int(size),int(grid)
    static = pair=="AA"
    pred = isolated(d,L) if static else None
    speed = pred["line"]*int(kick)/1000 if static and kick!="fixed" else (
        .02 if static else int(kick)/1000)
    state,_ = e.launch(pair,d,L,n,speed,"static" if static else "light")
    x = e.grid(L,n)
    shift = np.exp(2j*np.pi*x/L)
    prev = np.array([0.,float(d)])
    Q = np.sum(abs(state.z)**2,axis=(1,2))/n
    E = float(e.p.energy(state,n).sum())
    limit = 6144 if static else 2304
    peak,peak_t = float(d),0.
    hit = back = turn = invalid = old = None
    stop = "horizon"
    drift = loss = 0.
    kept = 1.
    history = []
    last = 0.
    for i in range(4*limit+1):
        if i:
            e.q.step(state,n,n//4)
        points = [e.centre(z,n,shift,prev[j],L) for j,z in enumerate(state.z)]
        if not np.all(np.isfinite(points)) or min(k[2] for k in points)<.25:
            stop = "dispersion"
            break
        pos = np.array([row[0] for row in points])
        if i and max(abs(pos-prev))>=.25:
            stop = "centre speed"
            break
        prev = pos
        gap = float(pos[1]-pos[0])
        last = i/4
        if gap>peak:
            peak,peak_t = gap,last
        if turn is None and peak>=d+.05 and gap<=peak-.05:
            turn = [peak_t,peak]
        if hit is None and gap>=40.:
            hit = last
        if gap<d-.05 and peak>=d+.05:
            back = last
        if last==1152:
            old = gap
        if gap>=L/2:
            stop = "opposite"
        elif back is not None:
            stop = "return"
        elif static and hit is not None:
            stop = "radius"
        if i%64==0 or last==hit or stop!="horizon":
            den = np.sum(abs(state.z)**2,axis=1)/n
            mask = abs((x[None,:]-pos[:,None]+L/2)%L-L/2)<8
            kept = min(kept,float(min(np.sum(den*mask,axis=1)/Q)))
            loss = max(loss,float(max(abs(den.sum(axis=1)-Q))))
            drift = max(drift,abs(float(e.p.energy(state,n).sum())/E-1))
            if invalid is None and (drift>.01 or loss>1.e-7):
                invalid = last
        if i%512==0 or last==hit or stop!="horizon":
            history.append([last,gap,drift,kept])
        if stop!="horizon":
            break
    return dict(speed=speed,prediction=pred,peak=[peak_t,peak],turn=turn,hit=hit,back=back,
        gap1152=old,early=classify(hit,back,1152),event=classify(hit,back,last),last=last,
        stop=stop,invalid=invalid,drift=drift,loss=loss,kept=kept,history=history)


def bracket(panel):
    values = sorted(panel)
    outcomes = [v for k,v in values]
    if set(outcomes)!={"return","radius"}:
        return None
    j = outcomes.index("radius")
    if j and all(v=="radius" for v in outcomes[j:]):
        return [values[j-1][0],values[j][0]]
    return None


def reduce(rows,flags):
    panels,summary,ratios = {},{},{}
    for k,v in rows.items():
        name,kick,n = k.rsplit("_",2)
        tag = panels.setdefault(name,{})
        if "lost" in v:
            tag.setdefault(n,[]).append((0.,"lost"))
            continue
        event = v["event"]
        if v["invalid"] is not None or v["stop"] in ("dispersion","centre speed"):
            flags.append(k+" "+v["stop"])
            event = "excluded"
        tag.setdefault(n,[]).append((v["speed"],event))
        if v["prediction"] and abs(v["prediction"]["H"]-v["prediction"]["tail"])>1.e-6:
            flags.append(k+" tail")
    for tag,h in panels.items():
        bounds = [bracket(h.get(n,[])) for n in ("8","16","32")]
        joint = None
        if all(bounds):
            left,right = max(r[0] for r in bounds),min(r[1] for r in bounds)
            if left<right:
                joint = [left,right]
        outcome = summary[tag] = dict(bounds=bounds,joint=joint)
        src = rows.get(tag+"_1000_32",{}).get("prediction")
        if src:
            outcome.update(prediction=src,within={k:joint[0]<=src[k]<=joint[1] if joint else None
                for k in ("line","ring","infinity")})
    for L in (96,192):
        ref = summary[f"AA_20_{L}"]
        for d in (22,24,28):
            test = summary[f"AA_{d}_{L}"]
            a,b = test["joint"],ref["joint"]
            ratios[f"{L}_{d}"] = dict(observed=[a[0]/b[1],a[1]/b[0]] if a and b else None,
                infinity=float(np.exp(-mu*(d-20)/2)),
                finite={k:test["prediction"][k]/ref["prediction"][k] for k in ("line","ring")}
                    if "prediction" in test and "prediction" in ref else None)
    return dict(panels=summary,ratios=ratios,
        after_radius=[k for k,v in rows.items() if v.get("hit") is not None and
                     v["back"] is not None and v["hit"]<v["back"]],
        newly_resolved=[k for k,v in rows.items() if v.get("early")=="unresolved" and v["event"]!="unresolved"])


if __name__=="__main__":
    scheduled.study("excursion-limit","excursion_limit",{k:sha(scheduled.AREA/k) for k in (
        "crossed_forecast.md","ring_escape.py","ring_escape_results.json","scale_release.py",
        "field_fall.py","second_scale.py","carrier.py","passage.py","background_binding.py",
        "binding_order.py")},trial,reduce)
