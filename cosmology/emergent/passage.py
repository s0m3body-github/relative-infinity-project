"""Second detector. Continue charge records after a mark or phase is lost."""
import numpy as np
import json
from . import scheduled, binding_order as b, signal_order as o
from rip_queue.data import sha

u = b.u


def centre(z,n,shift,previous):
    rho = np.sum(abs(z)**2,axis=0)
    vector = np.sum(shift*rho)/rho.sum()
    pos = np.angle(vector)*96/(2*np.pi)
    pos = previous+(pos-previous+48)%96-48
    k = int(np.floor(pos*n))
    r = pos*n-k
    w = np.array([-r*(r-1)*(r-2),3*(r+1)*(r-1)*(r-2),-3*(r+1)*r*(r-2),
                  (r+1)*r*(r-1)])/6
    tap = z[:,(48*n+k+np.arange(-1,3))%(96*n)].sum(axis=0)@w
    return pos,tap,abs(vector)


def passes(g):
    side = 1
    events = []
    for i,x in enumerate(g):
        if side*x<-.25:
            events.append(i)
            side *= -1
    return events


def paths(t,x,y,clock):
    end = np.flatnonzero(((y-x)<=0)|((y-x)>48+1.e-7))
    n = end[0] if len(end) else len(t)
    v = dict(defect=0.)
    if n==0:
        return v
    t,x,y,clock = (r[:n] for r in (t,x,y,clock))
    # Keep a common margin for all auxiliary paths. Drop incomplete suffixes.
    s = np.arange(0.,max(0.,t[-1]-192.),16.)
    for label,X,Y in (("",x,y),("_rigid",x,x+y[0]-x[0]),("_gap",0.*x,y-x)):
        for sign,key in ((1,"order"),(-1,"reverse")):
            def F(q):
                r = o.travel(t,X,Y,q)
                z = o.travel(t,-Y,-X,r)
                return z,2*(np.interp(r,t,Y)-np.interp(z if sign>0 else q,t,X))
            def G(q):
                return o.travel(t,sign*X,sign*X,q,96.)
            while len(s):
                try:
                    f,l = F(s)
                    a = G(f)
                    back,m = F(G(s))
                    break
                except ArithmeticError:
                    s = s[:-1]
            if not len(s):
                return dict(defect=0.)
            h = t-sign*X
            check = np.interp(a,t,h)-np.interp(back,t,h)-l+m
            v["defect"] = max(v["defect"],float(max(abs(check))))
            v[key+label] = (np.interp(a,t,clock)-np.interp(back,t,clock)).tolist()
    v["send"] = s.tolist()
    return v


def energy(a,n):
    h,w = a.h
    r,s = a.v
    hp,bp = u.f.c.motion.derivative(a.h,1/n)
    m = np.exp(h+w)
    E = sum(u.f.c.motion.fields(z,1/n,0.,m)["E"] for z in a.z)
    E += .5*(r*r+hp*hp+u.q.MU**2*np.exp(2*w)*h*h)/u.q.ALPHA
    if a.kap:
        E += .5*(s*s+bp*bp+a.nu**2*np.exp(-2*w))/a.kap
    return E/n


def trial(key):
    pair,gap,kick,load,grid = key.split("_")
    n,gap = int(grid),int(gap)
    a = b.boost(pair,n,gap,u.q.LOADS[load],b.SPEEDS[kick])
    x = np.arange(-48*n,48*n)/n
    shift = np.exp(2j*np.pi*x/96)
    E = u.q.energy(a,n) if a.kap else None
    Q = np.sum(abs(a.z)**2,axis=(1,2))/n
    prev = np.array([0.,float(gap)])
    positions,phases,samples = [],[],[]
    stop = "horizon"
    until = 2304 if a.kap else 1152
    loss = drift = 0.
    gate = None
    for i in range(until*4+1):
        if i:
            u.q.step(a,n,n//4)
        row = [centre(z,n,shift,p) for z,p in zip(a.z,prev)]
        pos,tap,r = (np.array(v) for v in zip(*row))
        if not np.all(np.isfinite(row)) or min(r)<.25:
            stop = "dispersion"
            break
        if max(abs(pos-prev))>=.25:
            stop = "speed"
            break
        positions.append(pos)
        if gate is None:
            delta = -np.angle(tap/previous) if i else np.zeros(2)
            if min(abs(tap))<1.e-5 or (i and (min(delta)<=0 or max(delta)>=.8*np.pi)):
                gate = i/4
            else:
                phases.append((phases[-1] if i else np.zeros(2))+delta/(2*np.pi))
        prev,previous = pos,tap
        if i%64==0:
            den = np.sum(abs(a.z)**2,axis=1)/n
            mask = abs((x[None,:]-pos[:,None]+48)%96-48)<8
            kept = np.sum(den*mask,axis=1)/Q
            local = energy(a,n)
            samples.append([i/4,float((pos[1]-pos[0])*np.sign(gap)),*kept.tolist(),
                            float(local[np.any(mask,axis=0)].sum()),float(local.sum())])
            loss = max(loss,float(max(abs(den.sum(axis=1)-Q))))
            if E:
                drift = max(drift,abs(float(local.sum()/E-1)))
    t = np.arange(len(positions))*.25
    X,Y = np.sign(gap)*np.array(positions).T
    g = Y-X
    m = len(phases)
    if m<2:
        raise ArithmeticError("unreadable launch")
    result = paths(t[:m],X[:m],Y[:m],np.array(phases)[:,0])
    anti = np.flatnonzero(abs(g)>48)
    return dict(stop=stop,end=float(t[-1]),phase=gate,
       records=samples,core=float(np.min(np.array(samples)[:,2:4])),charge=loss,energy=drift,
       passes=[float(t[i]) for i in passes(g)],antipode=float(t[anti[0]]) if len(anti) else None,
       signals=result)


def reduce(rows,flags):
    panels,series = {},{}
    ref = json.loads((scheduled.AREA/"binding_order_results.json").read_bytes())["rows"]
    for k,v in rows.items():
        if "lost" in v:
            continue
        tag,n = k.rsplit("_",1)
        panels.setdefault(tag,{})[n]=v
        if v["energy"]>.01 or v["charge"]>1.e-7 or v["signals"]["defect"]>1.e-8:
            flags.append(k+" drift or order")
        if k in ref:
            v["original"] = {f:ref[k][f] for f in ("stop","time","charge_crossing")}
    for tag,p in panels.items():
        v = series[tag] = {}
        for k in ("stop","end","phase","antipode","passes","core","energy"):
            v[k] = [p[n][k] for n in sorted(p,key=int)]
        if not all(n in p for n in ("8","16","32")):
            flags.append(tag+" incomplete")
            continue
        sets = [p[n]["signals"] for n in ("8","16","32")]
        for k in ("order","reverse","order_rigid","reverse_rigid","order_gap","reverse_gap"):
            n = min(len(j.get(k,[])) for j in sets)
            if n==0:
                continue
            a,c,d = [np.array(j[k][:n]) for j in sets]
            lim = (4*d-c)/3
            sens = abs(lim-d)+abs(4*d-5*c+a)/3+1.e-9
            pos,neg = np.flatnonzero(lim>sens),np.flatnonzero(lim<-sens)
            v[k] = dict(length=n,first_positive=int(16*pos[0]) if len(pos) else None,
                        last_negative=int(16*neg[-1]) if len(neg) else None,
                        first=float(lim[0]),last=float(lim[-1]),gap=float(max(sens)))
    return dict(series=series)


if __name__=="__main__":
    scheduled.study("passage","passage",{k:sha(scheduled.AREA/k) for k in (
        "binding_order.py","binding_order_results.json","signal_order.py","field_fall.py",
        "scale_release.py","second_scale.py","background_binding.py","carrier.py")},trial,reduce)
