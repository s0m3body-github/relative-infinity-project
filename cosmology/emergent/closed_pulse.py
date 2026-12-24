"""Late signed phase records for two pulse areas and two amplitudes."""
import json
from numba import njit
import numpy as np
from . import scheduled,clock_paths as q,carrier as c
from rip_queue.data import sha

RECOVERY = 2048
WINDOWS = (128,256,512,1024,2048)
AMPLITUDE = dict(plus=.001,minus=-.001,small=.0005,negative=-.0005,zero=0.)
ARCHIVE = scheduled.AREA/"path_results.json"


def parity(pos,neg,zero):
    return .5*(pos-neg),.5*(pos+neg)-zero


def linear(full,half):
    return (8*half-full)/3


def window(phase,T):
    x = phase[:T+1]
    late = x[T//2:]
    y = np.diff(late)
    return dict(end=float(x[-1]),mean=float(np.mean(.5*(x[:-1]+x[1:]))),
        late_mean=float(np.mean(.5*(late[:-1]+late[1:]))),
        phase_span=float(np.ptp(late)),rate_rms=float(np.sqrt(np.mean(y**2))),
        slope=float((late[-1]-late[0])/(T//2)),
        crossings=int(np.count_nonzero(y[1:]*y[:-1]<0)))


@njit
def hump(z,f,pi,n,kap,start,count,T,amplitude):
    for j in range(start,start+count):
        u = (j+.5)/(n*T)
        b = amplitude*np.sin(np.pi*u)**2
        correction = .5*c.OMEGA**2*b/n
        for i in range(len(f)):
            pi[i] += correction
            f[i] += b
        c.kernel(z,f,pi,n,kap,0.,1)
        for i in range(len(f)):
            f[i] -= b
            pi[i] += correction


def trial(key):
    L,level,T,shape,sign,n = key.split("_")
    T,n,L = int(T),int(n),int(L)
    s,w,_ = q.d.prepare(q.p.BASE,0.,q.LEVELS[level],L,n,tol=1.e-10)
    amount,base = c.charge(s),sum(c.energy(s)[:2])
    mid = len(s.x)//2
    signal = np.empty((4*(T+RECOVERY)+1,2),complex)
    shape0 = s.z.copy()
    checks = {}
    b = AMPLITUDE[sign]
    run = q.step if shape=="wave" else hump
    for i in range(len(signal)):
        if i:
            if b and i<=4*T:
                run(s.z,s.phi,s.pi,n,s.kappa,(i-1)*(n//4),n//4,T,b)
            else:
                c.advance(s,n//4)
        signal[i] = s.z[:,:,mid].sum(axis=1)
        if i%4==0 and i//4-T in (0,*WINDOWS):
            checks[str(i//4-T)] = dict(energy=sum(c.energy(s)[:2])-base,
                overlap=(abs(np.sum(shape0.conj()*s.z,axis=(1,2)))/(n*amount)).tolist())
    phi = q.phase_trace(signal)
    diff = phi[0]/w[0]-phi[1]/w[1]
    return dict(record=diff[::4].tolist(),charge=float(max(abs(c.charge(s)-amount))),
        minimum=float(abs(signal).min()),checks=checks)


def reduce(rows,flags):
    archive = json.loads(ARCHIVE.read_bytes())["rows"]
    comparisons,groups = {},{}
    for name,row in rows.items():
        if "lost" in row:
            continue
        L,level,T,shape,sign,n = name.split("_")
        if row["charge"]>1.e-9:
            flags.append(name+" charge")
        b = AMPLITUDE[sign]
        a = str(b) if b else "0"
        old = f"pulse_{L}_{level}_{T}_{a}_{n}"
        if shape=="wave" and old in archive:
            row["previous"] = abs(archive[old]["phase"]-row["record"][int(T)+128])
            if row["previous"]>1.e-9:
                flags.append(name+" start")
        if sign!="plus":
            continue
        tag = "_".join([L,level,T,shape])
        T = int(T)
        data = {}
        for k in AMPLITUDE:
            key = f"{tag}_{k}_{n}" if k!="zero" else f"{L}_{level}_{T}_wave_zero_{n}"
            if "record" in rows.get(key,{}):
                data[k] = np.asarray(rows[key]["record"])[T:]
        if len(data)!=5:
            flags.append(name+" missing sign or control")
            continue
        zero = data["zero"]
        odd,even = parity(data["plus"],data["minus"],zero)
        half,h2 = parity(data["small"],data["negative"],zero)
        fields = dict(odd=odd,even=even,small_odd=half,small_even=h2,silent=zero,
                      linear=linear(odd,half),cubic=odd-linear(odd,half))
        result = {k:{str(t):window(x,t) for t in WINDOWS} for k,x in fields.items()}
        result["odd_difference"] = float(max(abs(odd-2*half)))
        result["even_difference"] = float(max(abs(even-4*h2)))
        result["cut"] = {k:float(x[0]) for k,x in fields.items()}
        groups.setdefault(tag,{})[n] = result
    for tag,x in groups.items():
        if "96" in x and "48" in x:
            comp = {}
            for k in ("odd","linear","even","silent"):
                fine,mid = x["96"][k],x["48"][k]
                comp[k] = {t:dict(end=a["end"],late_mean=a["late_mean"],span=a["phase_span"],
                    rms=a["rate_rms"],mean_change=abs(a["late_mean"]-mid[t]["late_mean"]),
                    end_change=abs(a["end"]-mid[t]["end"])) for t,a in fine.items()}
            comparisons[tag] = comp
    return dict(windows=groups,comparisons=comparisons)


if __name__=="__main__":
    scheduled.study("recovery","closed_pulse",{**q.SOURCES,"path_record":sha(ARCHIVE)},trial,reduce)
