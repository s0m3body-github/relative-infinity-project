"""Hold initial physical scales fixed and compare two velocity conventions."""
import numpy as np
from scipy.integrate import solve_ivp
from rip_queue.data import sha
from . import scheduled, ring_escape as e, excursion_limit as prior

OM = 1/384


def rate(a):
    return OM*np.sqrt(a*a-1)/(a*a)


def peculiar(a,kind,v):
    return v if kind=="pec" else v-10*rate(a)


def scale(a,s):
    t = np.arccosh(a)+OM*s/a
    m = np.cosh(t)
    return m/a,(np.sinh(t)-np.sqrt(a*a-1))/OM,OM**2/m**4


def model(a,v,u,t):
    def rhs(T,y):
        c = OM**2/(1.+(np.sqrt(a*a-1)+OM*T)**2)**2
        return y[1],c*y[0]-2*.25*u*u*np.exp(-.25*max(y[0],0.))
    z = solve_ivp(rhs,(0.,t[-1]),[20.,2*v+20*rate(a)],t_eval=t,method="DOP853",
                  rtol=2.e-11,atol=1.e-12,max_step=1.)
    if not z.success:
        raise ArithmeticError(z.message)
    return z.y[0]


def describe(T,R):
    cut = np.flatnonzero(R<=0)
    stop = int(cut[0])+1 if len(cut) else len(T)
    j = int(np.argmax(R[:stop]))
    back = np.flatnonzero(R[:stop]<19.95)
    return dict(peak=float(R[j]),date=float(T[j]),turned=bool(j>0 and R[j]-min(R[j:stop])>=.05),
                back=float(T[back[0]]) if len(back) else None,
                crossing=float(T[stop-1]) if len(cut) else None)


def trial(key):
    epoch,kick,kind,size,res = key.split("_")
    a,L,n = int(epoch),int(size),int(res)
    v = peculiar(a,kind,int(kick)/1000)
    state,_ = e.launch("AA",20,L,n,v,"off")
    state.nu = OM/(a*a)
    state.v[1] = rate(a)
    x = e.grid(L,n)
    shift = np.exp(2j*np.pi*x/L)
    prev = np.array([0.,20.])
    Q = np.sum(abs(state.z)**2,axis=(1,2))/n
    rows = []
    drift = loss = 0.
    retained = 1.
    stop = "horizon"
    for j in range(2306):
        if j:
            e.q.step(state,n,n//4)
        scale_now,T,acc = scale(a,j/4)
        if T>576.:
            break
        points = [e.centre(z,n,shift,prev[i],L) for i,z in enumerate(state.z)]
        if min(k[2] for k in points)<.25 or not np.all(np.isfinite(points)):
            stop = "dispersion"
            break
        pos = np.array([r[0] for r in points])
        if j and max(abs(pos-prev))>=.25:
            stop = "speed"
            break
        prev = pos
        delta = pos[1]-pos[0]
        if j%16==0:
            den = np.sum(abs(state.z)**2,axis=1)/n
            mask = abs((x[None,:]-pos[:,None]+L/2)%L-L/2)*scale_now<8
            retained = min(retained,float(min(np.sum(den*mask,axis=1)/Q)))
            loss = max(loss,float(max(abs(den.sum(axis=1)-Q))))
        drift = max(drift,float(np.max(abs(state.h[1]-np.log(scale_now)))))
        rows.append([T,delta,scale_now*delta,scale_now,acc])
        if delta<=0 or delta>=L/2:
            stop="passage" if delta<=0 else "antipode"
            break
    z = np.array(rows)
    if len(z)<3:
        raise ArithmeticError("lost launch")
    T,G,R = z[:,:3].T
    u = prior.isolated(20,L)["u"]
    expected = model(a,v,u,np.arange(2305)/4)
    pred = describe(np.arange(2305)/4,expected)
    good = (R>=16.)&(np.interp(T,np.arange(2305)/4,expected)>=16.)
    return dict(peculiar=float(v),physical_rate=float(2*v+20*rate(a)),
        acceleration=float(z[0,4]),stop=stop,drift=drift,loss=loss,retained=retained,
        physical=describe(T,R),coordinate=describe(T,G),predicted=pred,
        wide_error=float(max(abs(R[good]-np.interp(T[good],np.arange(2305)/4,expected)))),
        samples=z[::64].tolist(),last=z[-1].tolist())


def reduce(rows,flags):
    panels,summary = {},{}
    for k,v in rows.items():
        name,n = k.rsplit("_",1)
        if "lost" in v:
            continue
        panels.setdefault(name,{})[n]=v
        if v["drift"]>2.e-7 or v["loss"]>1.e-7 or v["stop"] in ("dispersion","speed"):
            flags.append(k+" accuracy")
    for tag,q in panels.items():
        if len(q)!=3:
            flags.append(tag+" incomplete")
            continue
        a,b,c = (q[k] for k in ("8","16","32"))
        summary[tag] = dict(peak=c["physical"]["peak"],prediction=c["predicted"]["peak"],
             mesh=c["physical"]["peak"]-b["physical"]["peak"],
             back=[v["physical"]["back"] for v in (a,b,c)],expected=c["predicted"]["back"],
             stopped=c["stop"],rate=c["physical_rate"])
    return dict(panels=summary)


if __name__=="__main__":
    scheduled.study("epoch-pair","epoch_pair",{k:sha(scheduled.AREA/k) for k in (
        "turning_forecast.md","ring_escape.py","excursion_limit.py","scale_release.py",
        "field_fall.py","second_scale.py","carrier.py","passage.py")},trial,reduce)
