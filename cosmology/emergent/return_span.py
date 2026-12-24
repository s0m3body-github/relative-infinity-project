"""A common growing interval and resolved side changes in two distinct detectors."""
import numpy as np
from rip_queue.data import sha
from . import scheduled, passage as p
u,b,o = p.u,p.b,p.o


def direct(t,x,y,clock,sends):
    ans = np.zeros_like(sends,dtype=float)
    gap = np.interp(sends,t,y-x)
    for sign in (-1,1):
        mask = sign*gap>0
        if not mask.any():
            continue
        X,Y = sign*x,sign*y
        r = o.travel(t,X,Y,sends[mask])
        end = o.travel(t,-Y,-X,r)
        ans[mask] = .5*(np.interp(end,t,clock)-np.interp(sends[mask],t,clock))
    return ans


def exchanges(g):
    side = 1
    result = []
    for i,x in enumerate(g):
        if side*x<=-1.:
            result.append(i)
            side *= -1
    return result


def gate(t,x,y,a,c):
    last,stop = len(t),"horizon"
    for mask,reason,offset in ((abs(y-x)>=48,"opposite",0),
        (np.maximum(abs(np.diff(x)),abs(np.diff(y)))>=np.diff(t),"speed",1),
        (np.minimum(abs(a),abs(c))<1.e-5,"amplitude",0)):
        i = np.flatnonzero(mask)
        if len(i) and i[0]+offset<last:
            last,stop = int(i[0]+offset),reason
    for z in (a,c):
        # Use the same sampled phase as the actual clock. Multiplication by
        # a conjugate can round an exact repetition to a small positive tick.
        increments = -np.diff(np.unwrap(np.angle(z)))
        i = np.flatnonzero((increments<=0)|(increments>=np.pi*.8))
        if len(i) and i[0]+1<last:
            last,stop = int(i[0]+1),"phase"
    return last,stop


def evaluate(records,step):
    t,x,y,a,c = map(np.array,zip(*records[::step]))
    end,why = gate(t,x,y,a,c)
    t,x,y = t[:end],x[:end],y[:end]
    F = -np.unwrap(np.angle(a[:end]))/(2*np.pi)
    v = dict(last=float(t[-1]),reason=why,crossings=t[exchanges(y-x)].tolist(),
             gap=(y-x)[::64//step].tolist(),long=[],local=[])
    sends = np.arange(0.,min(929.,t[-1]-170.),16.)
    while len(sends):
        try:
            local = direct(t,x,y,F,sends)
            turn = o.travel(t,x,x,sends,96.)
            back = o.travel(t,-x,-x,turn,96.)
            long = .5*(np.interp(back,t,F)-np.interp(sends,t,F))
            v.update(local=local.tolist(),long=long.tolist())
            break
        except ArithmeticError:
            sends = sends[:-1]
    return v


def trial(key):
    pair,gap,kick,load,n = key.split("_")
    gap,n = int(gap),int(n)
    a = b.boost(pair,n,gap,u.q.LOADS[load],b.SPEEDS[kick])
    x = np.arange(-48*n,48*n)/n
    shift = np.exp(2j*np.pi*x/96)
    E = u.q.energy(a,n) if a.kap else None
    Q = np.sum(abs(a.z)**2,axis=(1,2))/n
    prev = np.array([0.,float(gap)])
    charge,marks = [],[]
    ok = True
    drift = loss = 0.
    retained = []
    for i in range(4609):
        if i:
            u.q.step(a,n,n//4)
        points = [p.centre(z,n,shift,j) for z,j in zip(a.z,prev)]
        pos,taps,r = (np.array(v) for v in zip(*points))
        if min(r)<.25 or not np.all(np.isfinite(points)):
            break
        charge.append((i/4,*pos,*taps))
        if ok:
            try:
                mark = [u.read(z,n,c) for z,c in zip(a.z,prev)]
                marks.append((i/4,mark[0][1],mark[1][1],mark[0][2],mark[1][2]))
            except ArithmeticError:
                ok = False
        prev = pos
        if i%64==0:
            den = np.sum(abs(a.z)**2,axis=1)/n
            mask = abs((x[None,:]-pos[:,None]+48)%96-48)<8
            retained.append(float(min(np.sum(den*mask,axis=1)/Q)))
            loss = max(loss,float(max(abs(den.sum(axis=1)-Q))))
            if E:
                drift = max(drift,abs(u.q.energy(a,n)/E-1))
    v = dict(drift=drift,loss=loss,retained=retained)
    for name,r in (("marks",marks),("charge",charge)):
        if len(r)<2:
            raise ArithmeticError("no launch")
        first,second = evaluate(r,1),evaluate(r,2)
        if first["reason"]=="horizon" and len(r)<4609:
            first["reason"]="root" if name=="marks" and not ok else "dispersion"
        first["half_last"]=second["last"]
        first["half_crossings"]=second["crossings"]
        for field in ("long","local"):
            count = min(len(first[field]),len(second[field]))
            first[field+"_cadence"] = float(max(abs(np.subtract(first[field][:count],
                                             second[field][:count])),default=0.))
        v[name] = first
    return v


def reduce(rows,flags):
    panels,series,screen = {},{},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        tag,n = k.rsplit("_",1)
        panels.setdefault(tag,{})[n]=v
        if v["loss"]>1.e-7 or (v["drift"] or 0.)>.01:
            flags.append(k+" drift")
    for tag,q in panels.items():
        if sorted(q)!=["16","32","8"]:
            flags.append(tag+" incomplete")
            continue
        for field in ("marks","charge"):
            key = tag+"_"+field
            data = [q[n][field] for n in ("8","16","32")]
            L = min(len(a["long"]) for a in data)
            v = series[key] = dict(last=[a["last"] for a in data],
                 reason=[a["reason"] for a in data],windows={})
            for t in (192,384,576,768,928):
                k = t//16+1
                if k>L:
                    continue
                count = [sum(x<=t for x in a["crossings"]) for a in data]
                monotone = all(min(np.diff(a["long"][:k]))>0 for a in data)
                w = v["windows"][str(t)] = dict(count=count,monotone=monotone)
                for name in ("local","long"):
                    A,B,C = (np.array(a[name][:k]) for a in data)
                    w[name] = dict(start=float(C[0]),end=float(C[-1]),low=float(min(C)),high=float(max(C)),
                       growth=float(C[-1]/C[0]-1),gap=float(max(abs(C-B))),coarse=float(max(abs(B-A))))
                dn = np.log1p(w["long"]["growth"])
                w["beta"] = float(np.log1p(w["local"]["growth"])/dn) if abs(dn)>1.e-10 and w["local"]["end"]>0 else None
                if min(count)>=3 and monotone:
                    start = int(np.ceil(max(a["crossings"][0] for a in data)/16))
                    w["after"] = [a["long"][k-1]/a["long"][start]-1 for a in data]
                    w["core"] = min(min(q[n]["retained"][:k]) for n in ("8","16","32"))
                    w["exchange_spread"] = max(float(np.ptp([a["crossings"][i] for a in data])) for i in range(3))
                    screen.setdefault(key,[]).append(t)
    return dict(series=series,screen=screen)


if __name__=="__main__":
    scheduled.study("return-span","return_span",{k:sha(scheduled.AREA/k) for k in (
        "binding_order.py","passage.py","signal_order.py","field_fall.py",
        "scale_release.py","second_scale.py","background_binding.py","carrier.py")},trial,reduce)
