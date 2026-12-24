"""Test outward perturbations with moving material clocks, both reflection orders and phase gates."""
import numpy as np
from rip_queue.data import sha
from . import scheduled, background_binding as u, signal_order as o

SPEEDS = dict(rest=0.,small=.0025,mid=.01,fast=.025,inward=-.01)


def boost(pair,n,gap,kap,speed):
    a = u.split(pair,n,gap,kap)
    if speed==0:
        return a
    x = np.arange(-48*n,48*n)/n
    a.h[:] = 0.
    for i,angle in enumerate(u.q.PAIRS[pair]):
        p = u.f.ss.model("X",16,0.)
        p.angle = angle
        sol = u.f.ss.profile(p)
        w = (2*i-1)*np.sign(gap)*speed
        gamma = 1/np.sqrt(1-w*w)
        r = (x-i*gap+48)%96-48
        y = gamma*r
        A,B = sol.sol(abs(y))[:2]
        carr = np.exp(1j*sol.p[0]*w*y)
        for port,d in enumerate((1,-1)):
            a.z[i,port] = np.sqrt(gamma*(1+d*w))*(A+1j*d*np.sign(y)*B)*carr
        for image in (-96,0,96):
            s = gamma*(r+image)
            g,hp = sol.sol(np.minimum(abs(s),sol.x[-1]))[3:5]
            a.h[0] += g
            a.v[0] -= gamma*w*np.sign(s)*hp*(abs(s)<sol.x[-1])
    return a


def observe(t,x,y,clock):
    """Stop the directed comparison at a crossing or first antipode."""
    bad = np.flatnonzero(((y-x)<=0)|((y-x)>48+1.e-7))
    n = bad[0] if len(bad) else len(t)
    t,x,y,clock = (r[:n] for r in (t,x,y,clock))
    send,local,circuit,seq,dates = [],[],[],[],[]
    if n<2:
        return dict(send=[],local=[],long=[],sequence=[],dates=[])
    for d in np.arange(0.,t[-1],16.):
        s = np.array([d])
        try:
            a = o.travel(t,-y,-x,o.travel(t,x,y,s))
            b = o.travel(t,-x,-x,o.travel(t,x,x,s,96.),96.)
        except ArithmeticError:
            break
        rates = np.interp([a[0],b[0]],t,clock)-np.interp(d,t,clock)
        send.append(float(d))
        local.append(float(rates[0]*.5))
        circuit.append(float(rates[1]*.5))
        try:
            seq.append(float(o.order(t,x,y,clock,s,1)["phase"][0]))
            dates.append(float(d))
        except ArithmeticError:
            pass
    return dict(send=send,local=local,long=circuit,sequence=seq,dates=dates)


def trial(key):
    pair,gap,kick,load,grid = key.split("_")
    n,gap = int(grid),int(gap)
    a = boost(pair,n,gap,u.q.LOADS[load],SPEEDS[kick])
    E = u.q.energy(a,n) if a.kap else None
    Q = np.sum(abs(a.z)**2,axis=(1,2))/n
    x = np.arange(-48*n,48*n)/n
    prev = np.array([0.,float(gap)])
    positions,marks,phases,core,mean = [],[],[],[],[]
    stop = "horizon"
    drift = loss = 0.
    for i in range(4609):
        if i:
            u.q.step(a,n,n//2)
        try:
            row = [u.read(a.z[k],n,prev[k]) for k in (0,1)]
        except ArithmeticError:
            stop = "mark"
            break
        pos,mark,z = [np.array(v) for v in zip(*row)]
        if not np.all(np.isfinite(row)) or min(abs(z))<1.e-5:
            stop = "amplitude"
            break
        if i:
            step = -np.angle(z/previous)
            if np.min(step)<=0 or np.max(step)>=np.pi*.8:
                stop = "phase"
                break
            if max(abs(mark-marks[-1]))>=.5:
                stop = "mark speed"
                break
            phase = phases[-1]+step/(2*np.pi)
        else:
            phase = np.zeros(2)
        prev,previous = pos,z
        positions.append(pos)
        marks.append(mark)
        phases.append(phase)
        if i%32==0:
            den = np.sum(abs(a.z)**2,axis=1)/n
            keep = abs((x[None,:]-mark[:,None]+48)%96-48)<8
            core.append((np.sum(den*keep,axis=1)/Q).tolist())
            mean.append(float(a.h[1].mean()))
            loss = max(loss,float(max(abs(np.sum(den,axis=1)-Q))))
            if E:
                drift = max(drift,abs(u.q.energy(a,n)/E-1))
    if len(positions)<2:
        raise ArithmeticError("unreadable at launch")
    t = np.arange(len(positions))*.5
    x,y = np.sign(gap)*np.array(marks).T
    dist = np.sign(gap)*np.diff(positions,axis=1).ravel()
    echo = observe(t,x,y,np.array(phases)[:,0])
    def first(mask):
        return float(t[np.argmax(mask)]) if np.any(mask) else None
    anti,crossed = first(y-x>48+1.e-7),first(y<=x)
    hit = first(dist<abs(gap)-.05)
    turned = (SPEEDS[kick]>0 and hit is not None and (anti is None or anti>hit)
              and max(dist[t<hit],default=0)>abs(gap)+.05)
    return dict(**echo,stop=stop,time=float(t[-1]),crossing=crossed,antipode=anti,
        charge_crossing=first(dist<=0),return_time=hit if turned else None,
        positions=dist[::32].tolist(),marks=(y-x)[::32].tolist(),
        min_core=float(np.min(core)),retained=core,mean=mean,drift=drift,loss=loss,
        first_order=first(dist>abs(gap)+.05))


def reduce(rows,flags):
    panels,series,stops = {},{},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        tag,n = k.rsplit("_",1)
        panels.setdefault(tag,{})[n]=v
        stops[v["stop"]] = stops.get(v["stop"],0)+1
        if v["loss"]>1.e-7 or v["drift"]>.01:
            flags.append(k+" drift")
    for tag,q in panels.items():
        if len(q)!=3:
            flags.append(tag+" incomplete")
            continue
        panel = [q[str(n)] for n in (8,16,32)]
        v = series[tag] = {k:[p[k] for p in panel] for k in (
            "stop","time","crossing","charge_crossing","antipode","return_time","min_core","drift")}
        size = min(len(p["send"]) for p in panel)
        v["common"] = 16*(size-1) if size else None
        if size<2:
            continue
        def ext(field):
            a,b,c = (np.array(p[field][:size]) for p in panel)
            return (4*c-b)/3,abs(4*c-5*b+a)/3
        local,dl = ext("local")
        ring,dr = ext("long")
        v["windows"] = {}
        for j in sorted({i for i in (11,22,44,66,88,110,size-1) if i<size}):
            k = j+1
            if min(local[:k])<=0 or min(ring[:k])<=0:
                flags.append(tag+" extrapolation")
                break
            v["windows"][str(16*j)] = dict(**o.changes(local[:k],ring[:k]),
                local_gap=float(max(dl[:k])),long_gap=float(max(dr[:k])),
                peak=int(16*np.argmax(ring[:k])),monotone=bool(np.all(np.diff(ring[:k])>0)))
        v["first"] = panel[-1]["sequence"][:1]
        v["last"] = panel[-1]["sequence"][-1:]
        v["turn"] = int(16*np.argmax(panel[-1]["positions"][:size]))
    return dict(series=series,stops=stops)


if __name__=="__main__":
    scheduled.study("binding-order","binding_order",{k:sha(scheduled.AREA/k) for k in (
        "order_forecast.md","field_fall.py","scale_release.py","second_scale.py","carrier.py",
        "signal_order.py","background_binding.py","local_echo.py")},trial,reduce)
