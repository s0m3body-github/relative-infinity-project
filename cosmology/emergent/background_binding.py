"""Two local marks, one wrapping signal and an independent longer record."""
from . import scale_release as q, scheduled
from rip_queue.data import sha
import numpy as np
from types import SimpleNamespace
from scipy.interpolate import CubicSpline

f = q.f


def split(pair,n,gap,kap):
    x = np.arange(-48*n,48*n)/n
    z,h = np.zeros((2,2,len(x)),complex),np.zeros((2,len(x)))
    for i,angle in enumerate(q.PAIRS[pair]):
        p = f.ss.model("X",16,0.)
        p.angle = angle
        sol = f.ss.profile(p)
        r = (x-i*gap+48)%96-48
        y = abs(r)
        a,b,_,v,_,_,_ = sol.sol(y)
        z[i,0] = a+1j*np.sign(r)*b
        z[i,1] = z[i,0].conj()
        h[0] += v+sol.sol(96-y)[3]+sol.sol(np.minimum(96+y,128))[3]
    return SimpleNamespace(z=z,h=h,v=0.*h,rolling=True,nu=1/384,kap=kap)


def read(wave,n,origin):
    L,N = 96,wave.shape[1]
    theta = 2*np.pi*(np.arange(N)-N//2)/(n*L)
    z = np.sum(abs(wave)**2*np.exp(1j*theta))
    pos = np.angle(z)*L/(2*np.pi)
    pos = origin+(pos-origin+48)%96-48
    mid = int(round(n*pos))
    shift = f.mark(np.roll(wave,-mid,axis=1),n)
    mark = mid/n+shift
    k = int(np.floor(mark*n))
    t = mark*n-k
    w = np.array([-t*(t-1)*(t-2),(t+1)*(t-1)*(t-2)*3,-(t+1)*t*(t-2)*3,(t+1)*t*(t-1)])/6
    probe = wave[:,(N//2+k+np.arange(-1,3))%N].sum(axis=0)@w
    return pos,mark,probe


def echo(t,x,clock,L):
    sends = np.arange(0.,353.,16.)
    u,v = t-x,t+x
    if min(np.diff(u).min(),np.diff(v).min(),np.diff(clock).min())<=0:
        raise ArithmeticError("noncausal mark or nonmonotone phase")
    event = np.interp(sends,t,u)+L
    if max(event)>u[-1]:
        raise ArithmeticError("no reception")
    turn = np.interp(event,u,t)
    event = np.interp(turn,t,v)+L
    if max(event)>v[-1]:
        raise ArithmeticError("no return")
    back = np.interp(event,v,t)
    phase = CubicSpline(t,clock)
    return (phase(back)-phase(sends))*.5


def trial(key,reader=None):
    mode,pair,L,kind,load,n = key.split("_")
    if mode=="long":
        record = q.trial("_".join((pair,L,kind,load,n)),2304)
        return {k:record[k] for k in ("radar","mean","velocity","charge","energy","late")}
    n = int(n)
    gap = dict(right=36,left=-36,opposite=48)[kind]
    a = split(pair,n,gap,q.LOADS[load])
    E = q.energy(a,n) if a.kap else None
    t = np.arange(1153)/2
    pos,marks,taps,mean = [],[],[],[]
    Q = np.sum(abs(a.z)**2,axis=(1,2))/n
    loss = drift = 0.
    for i,_ in enumerate(t):
        if i:
            q.step(a,n,n//2)
        A,B = (read(a.z[k],n,k*gap) for k in (0,1))
        pos.append(np.sign(gap)*(B[0]-A[0]))
        marks.append([A[1],B[1]])
        taps.append(A[2])
        if i%32==0:
            loss = max(loss,float(max(abs(np.sum(abs(a.z)**2,axis=(1,2))/n-Q))))
            if E:
                drift = max(drift,abs(q.energy(a,n)/E-1))
            mean.append(float(a.h[1].mean()))
    x,y = np.array(marks).T
    phase = -np.unwrap(np.angle(taps))/(2*np.pi)
    if reader is not None:
        return reader(t,x,y,phase)
    radar = echo(t,x,phase,96)
    return dict(radar=radar.tolist(),mean=mean,marks=(np.sign(gap)*(y-x))[::32].tolist(),
                centres=pos[::32],charge=loss,energy=drift if E else None,
                cadence=float(max(abs(radar-echo(t[::2],x[::2],phase[::2],96)))))


def reduce(rows,flags):
    panels,series = {},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        tag,n = k.rsplit("_",1)
        panels.setdefault(tag,{})[n] = v
        if v["charge"]>1.e-7 or (v["energy"] or 0.)>.01:
            flags.append(k+" control")
    for tag,q0 in panels.items():
        if len(q0)!=3:
            flags.append(tag+" incomplete")
            continue
        row = series[tag] = {}
        for name in ("radar","marks","centres","mean","velocity"):
            if name not in q0["32"]:
                continue
            a,b,c = (np.array(q0[n][name]) for n in ("8","16","32"))
            first,last = (4*b-a)/3,(4*c-b)/3
            row[name] = dict(values=last.tolist(),gap=float(max(abs(first-last))),mesh=float(max(abs(c-last))))
            if name=="radar":
                row.update(growth=float(last[-1]/last[0]-1),minimum=float(min(np.diff(last))),
                           peak_time=int(16*np.argmax(last)),peak=float(max(last)/last[0]-1))
    return dict(series=series)


if __name__=="__main__":
    scheduled.study("background-binding","background_binding",{k:sha(scheduled.AREA/k) for k in (
        "field_fall.py","second_scale.py","scale_release.py","scale_release_results.json","carrier.py")},trial,reduce)
