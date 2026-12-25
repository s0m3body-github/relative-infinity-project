"""Restart the same first-maximum state under selected momentum reversals."""
import base64
import io
import json
from types import SimpleNamespace
import numpy as np
from scipy.sparse import diags, bmat, csc_matrix
from scipy.sparse.linalg import spsolve
from rip_queue.data import sha
from rip_queue.science import evidence
from . import scheduled, turn_pairs as p

e = p.e
step = e.q.step
motion = e.f.c.motion
AREA = scheduled.AREA
PROTOCOL = "turn_interventions.json"


def copy(a):
    return SimpleNamespace(**{k:v.copy() if isinstance(v,np.ndarray) else v for k,v in vars(a).items()})


def encode(a):
    buf = io.BytesIO()
    np.savez_compressed(buf,**vars(a))
    return base64.b64encode(buf.getvalue()).decode("ascii")


def decode(blob):
    with np.load(io.BytesIO(base64.b64decode(blob)),allow_pickle=False) as fields:
        return SimpleNamespace(**{k:(v.item() if not v.ndim else v) for k,v in fields.items()})


def error(a,b):
    return float(max(np.max(abs(getattr(a,k)-getattr(b,k))) for k in ("z","h","v")))


def account(a,n):
    m = np.exp(a.h.sum(axis=0))
    p = sum(motion.fields(z,1/n,0.,m)["P"] for z in a.z)
    hp,bp = motion.derivative(a.h,1/n)
    p -= hp*a.v[0]/e.q.ALPHA
    if a.kap:
        p -= bp*a.v[1]/a.kap
    return dict(E=float(e.p.energy(a,n).sum()),P=float(p.sum()/n),
                Q=(np.sum(abs(a.z)**2,axis=(1,2))/n).tolist(),
                b=float(a.h[1].mean()),bt=float(a.v[1].mean()))


def force(a,n):
    h,b = a.h
    rho = 2*np.real(a.z[:,0].conj()*a.z[:,1]).sum(axis=0)
    src = a.kap*np.exp(h+b)*rho
    load = a.kap*e.q.MU**2/e.q.ALPHA*np.exp(2*b)*h*h
    vac = a.nu**2*np.exp(-2*b)
    f = n*n*(2*b-np.roll(b,1)-np.roll(b,-1))+src+load-vac
    return f-f.mean(),src+2*load+2*vac


def balance(a,n):
    return float(np.max(abs(force(a,n)[0])))


def constrain(a,n):
    # Hold matter, h and the two homogeneous environmental data fixed.
    b = a.h[1]
    N = len(b)
    ones = csc_matrix(np.ones((N,1)))
    for _ in range(10):
        f,d = force(a,n)
        if max(abs(f))<1.e-10:
            a.v[1].fill(a.v[1].mean())
            return
        mat = diags([-n*n,-n*n,2*n*n+d,-n*n,-n*n],[1-N,-1,0,1,N-1],shape=(N,N))
        b += spsolve(bmat([[mat,ones],[ones.T,None]],format="csc"),np.r_[-f,0.])[:-1]
    raise ArithmeticError("constrained scalar residual")


def geometry(L,n):
    return np.exp(2j*np.pi*e.grid(L,n)/L)


def centres(a,phase,L,previous):
    w = abs(a.z)**2
    z = ((w[:,0]+w[:,1])*phase).sum(axis=1)
    if np.min(abs(z)/w.sum(axis=(1,2)))<.25 or not np.isfinite(z).all():
        raise ArithmeticError("dispersed")
    pos = np.angle(z)*L/(2*np.pi)
    return previous+(pos-previous+L/2)%L-L/2


def rates(a,phase):
    w = abs(a.z)**2
    return np.real(((w[:,0]-w[:,1])*phase).sum(axis=1)/((w[:,0]+w[:,1])*phase).sum(axis=1))


def intervene(a,tag,n):
    if tag=="B":
        tag = "CDE"
    if tag=="A":
        return
    if tag=="G":
        constrain(a,n)
    elif tag in ("mean","fluct"):
        a.v[1] -= 2*(a.v[1].mean() if tag=="mean" else a.v[1]-a.v[1].mean())
    elif tag.startswith("far"):
        # Far-field suppression also changes static tails. No direction projection.
        L = a.z.shape[-1]//n
        x = e.grid(L,n)
        pos = centres(a,geometry(L,n),L,np.array([0.,20.]))
        d = np.min(abs((x[None,:]-pos[:,None]+L/2)%L-L/2),axis=0)
        f = .5+.5*np.cos(np.clip((d-float(tag[3:]))/6,0,1)*np.pi)
        for w in (a.h,a.v):
            w[0] *= f
            w[1] = w[1].mean()+f*(w[1]-w[1].mean())
    else:
        if not tag or set(tag)-set("CDE"):
            raise ValueError(tag)
        if "C" in tag:
            a.v[1] *= -1
        if "D" in tag:
            a.v[0] *= -1
        if "E" in tag:
            a.z[:] = a.z[:,::-1].conj()


def cross(t,g,level):
    idx = np.flatnonzero((g[:-1]>=level)&(g[1:]<level))
    if not len(idx):
        return None
    j = idx[0]
    u = t[j]+(t[j+1]-t[j])*(g[j]-level)/(g[j]-g[j+1])
    v = np.interp(u+.5,t,g)-np.interp(u-.5,t,g) if t[0]+.5<=u<=t[-1]-.5 else None
    return [float(u),None if v is None else float(v)]


def trial(key):
    pair,mode,ring,kick,res = key.split("_")
    L,n = int(ring),int(res)
    data = json.loads((AREA/"turn_pairs_results.json").read_bytes())["rows"][key]
    if not data["charge"]["eligible"] or data["charge"]["equal"] is None:
        raise ArithmeticError("no previously resolved turn")
    peak,high = data["charge"]["observed"]
    ticks = int(round(4*peak))
    phase = geometry(L,n)
    state = p.launch(pair,mode,L,n,int(kick)/10000)
    original = copy(state)
    prev = np.array([0.,20.])
    out = []
    for i in range(ticks+1):
        if i:
            step(state,n,n//4)
        pos = centres(state,phase,L,prev)
        if max(abs(pos-prev))>=.25:
            raise ArithmeticError("outbound speed")
        out.append(float(pos[1]-pos[0]))
        prev = pos
    blob = encode(state)
    seed = decode(blob)
    if error(seed,state)!=0.:
        raise ArithmeticError("checkpoint round trip")
    primary = key.startswith("AB_light_192_500_")
    if primary:
        evidence("checkpoint",dict(key=key,n=n,t=peak,state=blob))
    before = account(seed,n)
    check = np.arange(ticks+1)/4
    half = (out[-1]+20.)/2
    fixed = 33.97147 if primary else half
    rows = {}
    tags = ["A","B","D","E"]
    if mode!="static":
        tags += ["C","mean","fluct"]
    if primary or (L==192 and kick in ("430","470","300") and mode=="light"):
        tags += ["CD","CE","DE","far8","far14","G"]
    for tag in tags:
        a = copy(seed)
        try:
            intervene(a,tag,n)
            start = account(a,n)
            residual = balance(a,n) if tag in ("A","G") else None
            local = rates(a,phase)
            probe = []
            for side in (-1,1):
                z = copy(a)
                step(z,n,side)
                probe.append(float(np.diff(centres(z,phase,L,prev))[0]))
            vrel = float((probe[1]-probe[0])*n/2)
            stop = "horizon"
            now = prev
            history = [out[-1]]
            err,drift,loss = 0.,0.,0.
            replay = None
            # The full-reversal control always runs back to the original epoch.
            end = max(ticks+6,int(4*min(1600,max(128,2*peak+32))))
            for i in range(1,end+1):
                step(a,n,n//4)
                point = centres(a,phase,L,now)
                if max(abs(point-now))>=.25:
                    stop = "speed"
                    break
                now = point
                g = float(now[1]-now[0])
                history.append(g)
                if tag=="B" and i<=ticks:
                    err = max(err,abs(g-out[ticks-i]))
                    if i==ticks:
                        z = copy(a)
                        intervene(z,"B",n)
                        replay = error(z,original)
                if g>=L/2:
                    stop = "antipode"
                if g<19.95 and (tag!="B" or i>=ticks):
                    stop = "return"
                if i%128==0 or i==end or stop!="horizon":
                    s = account(a,n)
                    if mode!="off":
                        drift = max(drift,abs(s["E"]/start["E"]-1))
                    loss = max(loss,max(abs(np.array(s["Q"])-start["Q"])))
                if stop!="horizon":
                    break
            t,g = peak+np.arange(len(history))/4,np.asarray(history)
            hit = cross(t,g,20.)
            rows[tag] = dict(start=start,delta_E=start["E"]-before["E"],delta_P=start["P"]-before["P"],
                current=local.tolist(),vrel=vrel,residual=residual,
                end=float(t[-1]),stop=stop,arrival=hit[0] if hit else None,half=cross(t,g,half),
                fixed=cross(t,g,fixed),retrace=err if tag=="B" else None,recovered=replay,
                anchored=g[::128].tolist(),drift=drift,charge_error=float(loss))
        except (ArithmeticError,ValueError) as exc:
            rows[tag] = dict(lost=str(exc))
    return dict(peak=peak,turn_error=out[-1]-high,maximum=out[-1],middle=half,level=fixed,
                before=before,initial=account(original,n),archive=data["charge"]["equal"],
                outward=cross(check,np.array(out[::-1]),fixed),branches=rows)


def reduce(rows,flags):
    panels = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        r = v["branches"]
        for tag,a in r.items():
            if "lost" in a or a["drift"]>.01 or a["charge_error"]>1.e-7 or a["stop"]=="speed":
                flags.append(key+" "+tag+" accuracy")
        if abs(v["turn_error"])>1.e-7:
            flags.append(key+" archived peak")
        nat,rev = r["A"].get("arrival"),r["B"].get("arrival")
        if nat is None or rev is None:
            flags.append(key+" required arrival")
            continue
        gap = rev-nat
        valid = {k:a["arrival"] for k,a in r.items() if a.get("arrival") is not None
                 and a["drift"]<=.01 and a["charge_error"]<=1.e-7}
        same = {k:x for k,x in valid.items() if k in ("A","C","D","CD","mean","fluct")}
        if abs(nat-v["archive"])>1.e-6 or abs(rev-2*v["peak"])>.05 or (r["B"]["recovered"] or 0.)>1.e-5:
            flags.append(key+" return")
        panels[key] = dict(natural=nat,reversed=rev,archive_error=nat-v["archive"],
            reverse_error=rev-2*v["peak"],delay=gap,half_delay=abs(gap)/2,
            velocity_pair=[r[t]["vrel"] for t in ("A","B")],
            same_velocity_bins=[w for w in (.0001,.001) if round(r["A"]["vrel"]/w)==round(r["B"]["vrel"]/w)],
            same_matter=same,half_span=(max(same.values())-min(same.values()))/2 if len(same)>1 else None,
            delays={k:x-nat for k,x in valid.items()},missing=sorted(set(r)-set(valid)))
    return dict(panels=panels)


if __name__=="__main__":
    scheduled.study("turn-reverse","turn_reverse",{k:sha(AREA/k) for k in (
        "turn_pairs_results.json","turn_pairs.py","ring_escape.py","passage.py",
        "scale_release.py","field_fall.py","carrier.py")},trial,reduce,protocol=PROTOCOL)
