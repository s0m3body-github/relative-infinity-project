"""Follow the two charges across passages, without relabelling periodic copies."""
from types import SimpleNamespace
import json
import numpy as np
from rip_queue.data import sha
from . import scheduled, return_span as r

q,f,b,p,o = r.u.q,r.u.f,r.b,r.p,r.o
SPEEDS = (0.,.005,.01,.015,.02,.03,.05,.08)


def grid(L,n):
    return np.arange(-L*n//2,L*n//2)/n


def launch(pair,d,L,n,speed,mode):
    kap = q.LOADS.get(mode,0.)
    sol = []
    for angle in ((.60,.60) if pair=="AA" else q.PAIRS[pair]):
        model = f.ss.model("X",16,0.)
        model.angle = angle
        sol.append(f.ss.profile(model))
    if L==96 and pair=="AB":
        return b.boost(pair,n,d,kap,speed),float(sol[0].p[0])
    x = grid(L,n)
    z = np.zeros((2,2,len(x)),complex)
    h = np.zeros((2,len(x)))
    v = np.zeros_like(h)
    for i,s in enumerate(sol):
        w = (2*i-1)*speed
        gamma = 1/np.sqrt(1-w*w)
        y = gamma*((x-i*d+L/2)%L-L/2)
        A,B = s.sol(abs(y))[:2]
        carrier = np.exp(1j*s.p[0]*w*y)
        for port,sign in enumerate((1,-1)):
            z[i,port] = np.sqrt(gamma*(1+sign*w))*(A+1j*sign*np.sign(y)*B)*carrier
        for image in (-L,0,L):
            a = y+gamma*image
            H = s.x[-1]
            g,gp = s.sol(np.minimum(abs(a),H))[3:5]
            tail = np.exp(-q.MU*np.maximum(0.,abs(a)-H))
            h[0] += g*tail
            v[0] -= gamma*w*np.sign(a)*gp*tail
    return SimpleNamespace(z=z,h=h,v=v,nu=0. if mode=="static" else 1/384,
                           rolling=True,kap=kap),float(sol[0].p[0])


def tap(z,n,x):
    N = z.shape[1]
    k = int(np.floor(x*n))
    r0 = x*n-k
    w = np.array([-r0*(r0-1)*(r0-2),3*(r0+1)*(r0-1)*(r0-2),
                  -3*(r0+1)*r0*(r0-2),(r0+1)*r0*(r0-1)])/6
    return z[:,(N//2+k+np.arange(-1,3))%N].sum(axis=0)@w


def centre(z,n,shift,previous,L):
    rho = np.sum(abs(z)**2,axis=0)
    vector = np.sum(shift*rho)/rho.sum()
    pos = np.angle(vector)*L/(2*np.pi)
    pos = previous+(pos-previous+L/2)%L-L/2
    return pos,tap(z,n,pos),abs(vector)


def outcome(t,g,L,d):
    def first(mask):
        j = np.flatnonzero(mask)
        return int(j[0]) if len(j) else len(g)
    def date(i):
        return float(t[i]) if i<len(t) else None
    image = np.floor((g+L/2)/L).astype(int)
    images = [[date(i),int(image[i])] for i in np.flatnonzero(np.diff(image))+1]
    stop = first(abs(g)>=L/2)
    launch = first(g>=d+.05)
    back = first(g<d-.05)
    hit = first(g>=40.)
    peak = np.maximum.accumulate(g)
    fall = first((peak>=d+.05)&(peak-g>=.05))
    turn = None
    if fall<stop and launch<back:
        i = int(np.argmax(g[:fall+1]))
        turn = [date(i),float(g[i])]
    if hit<min(back,stop):
        event = "radius"
    elif back<stop:
        event = "return" if launch<back else "inward"
    else:
        event = "unresolved"
    return dict(event=event,peak=turn,back=date(back) if back<stop else None,
        radius=date(hit) if hit<stop else None,opposite=date(stop),
        lap=date(first(abs(g-g[0])>=L)),images=images,maximum=float(max(abs(g))),
        last=float(t[-1]),passages=t[:stop][r.exchanges(g[:stop])].tolist())


def detector(data,L,d,w):
    if len(data)<2:
        return dict(stop="no mark",last=0.)
    t,x,y,a,c = map(np.array,zip(*data))
    # Rescale the coordinates and the time increment by the same factor
    # to use the historical 96-unit antipode and speed checks.
    end,why = r.gate(t*(96/L),x*(96/L),y*(96/L),a,c)
    if why=="horizon" and len(data)<4609:
        why = "tracking"
    t,x,y = t[:end],x[:end],y[:end]
    phase = -np.unwrap(np.angle(a[:end]))/(2*np.pi)
    v = dict(last=float(t[-1]),stop=why,passages=t[r.exchanges(y-x)].tolist(),
             radar40=None,net=None,max_radar=None)
    s = np.arange(0.,min(1153.,t[-1]+.01),4.)
    # Search for the longest fully received prefix. Causality makes
    # reception monotone even across a change of side at coincidence.
    def prefix(s,read):
        lo,hi,values = 0,len(s)+1,np.array([])
        while hi-lo>1:
            mid = (lo+hi)//2
            try:
                values = read(s[:mid])
                lo = mid
            except ArithmeticError:
                hi = mid
        return values
    D = prefix(s,lambda dates:r.direct(t,x,y,phase,dates))
    if len(D):
        v["max_radar"] = float(max(D)*2*np.pi/w)
        ids = np.flatnonzero(D*2*np.pi/w>=40.)
        v["radar40"] = float(s[ids[0]]) if len(ids) else None
        v["direct_last"] = float(s[len(D)-1])
    def echo(dates):
        turn = o.travel(t,x,x,dates,L)
        back = o.travel(t,-x,-x,turn,L)
        return (np.interp(back,t,phase)-np.interp(dates,t,phase))/2
    R = prefix(s[::4][:37],echo)
    v.update(long=R.tolist(),direct=D[::4][:37].tolist())
    if len(R)==37 and R[0]>0:
        v.update(net=float(R[-1]/R[0]-1),down=int(sum(np.diff(R)<0.)),
                 strict=bool(min(np.diff(R))>0 and sum(i<=576 for i in v["passages"])>=3))
    return v


def flux(a,n,d):
    idx = (a.h.shape[1]//2+np.array([-16,d+16])*n)%a.h.shape[1]
    def grad(z):
        return sum(c*n*(z[...,(idx+j)%z.shape[-1]]-z[...,(idx-j)%z.shape[-1]])
                   for j,c in ((1,.75),(2,-.15),(3,1/60)))
    current = (a.z[...,idx].conj()*grad(a.z)).imag.sum(axis=1)
    scalar = -a.v[:,idx]*grad(a.h)
    scalar[0] /= q.ALPHA
    if a.kap:
        scalar[1] /= a.kap
    else:
        scalar[1] = 0.
    return np.vstack((current,scalar))*np.array([-1.,1.])


def inside(a,n,d):
    E = p.energy(a,n)
    j = len(E)//2
    sample = E[(j+np.arange(-16*n,(d+16)*n+1))%len(E)]
    return float(sample.sum()-.5*(sample[0]+sample[-1]))


def transport(records,initial,final,closed):
    v = np.array(records)
    def integral(y,step):
        return step*(y.sum(axis=0)-.5*(y[0]+y[-1]))
    end = 2*((len(v)-1)//2)+1
    signed = integral(v,.25).sum(axis=1)
    old = integral(v[:end],.25)-integral(v[:end:2],.5)
    return dict(until=(len(v)-1)*.25,signed=signed.tolist(),
                outward=integral(np.maximum(v,0.),.25).sum(axis=1).tolist(),
                cadence=float(np.max(abs(old))),inside_loss=initial-final,
                balance=float(initial-final-signed.sum()) if closed else None)


def trial(key):
    pair,gap,size,kick,mode,grid_ = key.split("_")
    d,L,n = int(gap),int(size),int(grid_)
    speed = int(kick)/1000
    a,w = launch(pair,d,L,n,speed,mode)
    x = grid(L,n)
    shift = np.exp(2j*np.pi*x/L)
    prev = np.array([0.,float(d)])
    Q = np.sum(abs(a.z)**2,axis=(1,2))/n
    original = a.z.copy()
    initial = inside(a,n,d)
    closed = mode!="off"
    E = float(p.energy(a,n).sum()) if closed else None
    loss = np.zeros(2)
    drift = 0. if E else None
    charge,marks,samples,power = [],[],[],[]
    readable,cut = True,True
    last_inside = initial
    for i in range(4609):
        if i:
            q.step(a,n,n//4)
        points = [centre(z,n,shift,prev[j],L) for j,z in enumerate(a.z)]
        if not np.all(np.isfinite(points)) or min(k[2] for k in points)<.25:
            break
        pos = np.array([row[0] for row in points])
        charge.append((i/4,*pos,points[0][1],points[1][1]))
        if readable:
            try:
                mark = []
                for z,j in zip(a.z,pos):
                    mid = int(round(n*j))
                    mark.append(mid/n+f.mark(np.roll(z,-mid,axis=1),n))
                marks.append((i/4,*mark,*[tap(z,n,j) for z,j in zip(a.z,mark)]))
            except ArithmeticError:
                readable = False
        if cut:
            if min(pos)<-8 or max(pos)>d+8 or i/4>L-d-32:
                cut = False
            else:
                power.append(flux(a,n,d))
                last_inside = inside(a,n,d)
        if i%64==0:
            den = np.sum(abs(a.z)**2,axis=1)/n
            mask = abs((x[None,:]-pos[:,None]+L/2)%L-L/2)<8
            kept = np.sum(den*mask,axis=1)/Q
            loss = np.maximum(loss,abs(den.sum(axis=1)-Q))
            if E:
                drift = max(drift,abs(float(p.energy(a,n).sum())/E-1))
            shape = [f.c.motion.overlap(z,np.roll(ref,int(round(n*(j-k*d))),axis=1))
                     for k,(z,j,ref) in enumerate(zip(a.z,pos,original))]
            idx = (len(x)//2+np.rint(n*pos).astype(int))%len(x)
            velocity = (pos-prev)*4 if i else np.array([-speed,speed])
            samples.append([i/4,*pos,*velocity,*kept,*shape,*a.h[0,idx],*a.h[1,idx],
                            *np.angle(charge[-1][-2:])])
        prev = pos
    if len(charge)<2:
        raise ArithmeticError("no charge record")
    t,X,Y = [np.array(v) for v in list(zip(*charge))[:3]]
    data = np.array(samples)
    short = t<=576
    v = dict(end=outcome(t,Y-X,L,d),early=outcome(t[short],(Y-X)[short],L,d),
        marks=detector(marks,L,d,w),charge=detector(charge,L,d,w),drift=drift,loss=loss.tolist(),
        transport=transport(power,initial,last_inside,closed),frequency=w,
        kept=data[:,5:7].min(axis=0).tolist(),kept576=data[data[:,0]<=576,5:7].min(axis=0).tolist(),
        shape=data[:,7:9].min(axis=0).tolist(),start=Q.tolist(),samples=data.tolist())
    return v


def bracket(events):
    if not events or set(events)!={"return","radius"}:
        return None
    j = events.index("radius")
    if j and all(v=="radius" for v in events[j:]):
        return [SPEEDS[j],SPEEDS[j+1]]
    return None


def reduce(rows,flags):
    old = json.loads((scheduled.AREA/"span_guard_results.json").read_bytes())["rows"]
    panel,compare,baseline,candidates,ratios = {},{},{},{},{}
    for key,v in rows.items():
        if "lost" in v:
            continue
        pair,d,L,kick,mode,n = key.split("_")
        tag = "_".join((pair,d,L,mode))
        panel.setdefault(tag,{}).setdefault(n,{})[int(kick)]=v
        # The trial retains the full 16-unit series. Limit the merged packet.
        if not (pair=="AB" and d=="20" and kick=="10"):
            v["samples"] = v["samples"][::4]
        if (v["drift"] or 0.)>.01 or max(v["loss"])>1.e-7:
            flags.append(key+" drift")
        if pair=="AB" and L=="96" and d=="20" and kick=="10" and mode=="light":
            base = old[f"AB_20_mid_light_{n}"]
            for det in ("marks","charge"):
                prior,now = base[det],v[det]
                count = min(len(prior["long"]),len(now.get("long",[])),37)
                baseline[det+n] = dict(common=count,delta=max((abs(x-y) for x,y in
                    zip(prior["long"][:count],now.get("long",[])[:count])),default=None),
                    original=[y for y in prior["crossings"] if y<=576],
                    current=[y for y in now.get("passages",[]) if y<=576])
    for tag,group in panel.items():
        if set(group)!={"8","16","32"} or any(len(h)!=len(SPEEDS) for h in group.values()):
            flags.append(tag+" incomplete")
            continue
        events = [[v["end"]["event"] for k,v in sorted(group[n].items()) if k] for n in ("8","16","32")]
        brackets = [bracket(e) for e in events]
        direct = brackets[-1] if brackets[0]==brackets[1]==brackets[2] else None
        panel_ok = all((v["drift"] or 0.)<=.01 and max(v["loss"])<=1.e-7 and
            v["end"]["last"]==1152. for h in group.values() for k,v in h.items() if k)
        compare[tag] = dict(events=events,brackets=brackets,shared=direct if panel_ok else None,
                            complete=panel_ok)
        for k in group["32"]:
            data = [group[n][k] for n in ("8","16","32")]
            m = [v["marks"] for v in data]
            count = [sum(t<=576 for t in a.get("passages",[])) for a in m]
            if min(count)>=3 and all(a.get("net") is not None for a in m):
                candidates[tag+"_"+str(k)] = dict(count=count,net=[a["net"] for a in m],
                    down=[a["down"] for a in m],strict=all(a["strict"] for a in m),
                    kept=min(min(v["kept576"]) for v in data),
                    winding=[v["early"]["images"] for v in data],
                    maxima=[v["early"]["maximum"] for v in data],
                    drift=[v["drift"] for v in data])
    for L in (96,192):
        ref = compare.get(f"AA_20_{L}_static",{}).get("shared")
        for d in (22,24,28):
            test = compare.get(f"AA_{d}_{L}_static",{}).get("shared")
            bounds = [test[0]/ref[1],test[1]/ref[0]] if ref and test else None
            ratios[f"{L}_{d}"] = dict(observed=bounds,infinite=float(np.exp(-(d-20)/8)),
                finite=float(np.sqrt((np.exp(-d/4)-np.exp(-10))/(np.exp(-5)-np.exp(-10)))))
    return dict(panels=compare,original=baseline,passages=candidates,ratios=ratios)


if __name__=="__main__":
    scheduled.study("ring-escape","ring_escape",{k:sha(scheduled.AREA/k) for k in (
        "crossed_forecast.md","return_span.py","passage.py","binding_order.py","signal_order.py",
        "scale_release.py","second_scale.py","background_binding.py","carrier.py","field_fall.py",
        "span_guard_results.json")},trial,reduce)
