"""Spatially resolve the two detected momentum classes after every coherent return."""
from itertools import product
import json

import numpy as np
from scipy.fft import ifft
from scipy.interpolate import CubicSpline
from scipy.special import ndtr
from . import common as c, reentry as r

p,f,T = c.p,r.f,r.T
# Units for the spatial transform are mm, mm/s and seconds.
R = 1.e6*p.HBAR/p.RECOIL_MASS
TE = 2.6
BLUR = json.loads((c.HERE/"../../selection/camera/profiles_results.json").read_bytes()
                 )["profiles"]["nominal_35"]["blur"]
MASKS = list(product((.75,1.,1.75,3.),(.1,BLUR,.36)))
WIDTHS = (.5,2,8)
PATTERNS = [(s,k) for s,k in product(r.SHAPES,r.PHASE) if s=="nominal" or k=="locked"]
OPTIONS = [(s,k,d,w) for (s,k),d,w in product(PATTERNS,(300,1000,3000),WIDTHS)]
MESH = {"low":(3.5,1.,.317,96,8193),"fine":(4.5,1.55,.739,192,16385)}
PARTS = ["tests",*(f"2_{a}_locked_1000_{w}_{m}" for a,w,m in product(r.SHAPES,WIDTHS,MESH)),
         *(f"{n}_{a}_{b}_{d}_{w}_{m}" for (a,b,d,w),n,m in
           product(OPTIONS,(16,30,60,90),MESH))]
FILES = ("packet.py","packet.md","test_packet.py","reentry.py","test_reentry.py",
         "reentry_results.json","fountain.py","coupled.py","../../selection/count.py",
         "../../selection/figure35.json","../../selection/camera/profiles_results.json")


def grid(size,edge,offset):
    return (np.arange(size)+offset)*(2*edge/size)-edge, np.pi*R/edge


def free(v,centre):
    return np.exp(-1j*v*(centre+TE*v/2)/R)


def image(x,radius):
    wave = ifft(x,norm="ortho",overwrite_x=True)
    # The origin shift of the momentum grid is a common phase at each pixel.
    return np.concatenate((wave[-radius:],wave[:radius]))


def moments(a,b):
    return abs(a)**2+abs(b)**2,2*a*b.conj()


def swing(a,b,d,e):
    # Extrema of (a + Re b z)/(s + Re q z) on the unit circle.
    s,q = a+d,b+e
    den = s*s-abs(q)**2
    assert den>0
    middle = s*a-(b*q.conjugate()).real
    return float(2*np.sqrt(max(0.,middle**2-den*(a*a-abs(b)**2)))/den)


def arrival(terms,z):
    y = terms[-1].copy()
    for u in reversed(terms[:-1]):
        y *= z
        y += u
    return y*z


def width(t,u):
    j = int(np.argmax(u))
    target = u[j]*np.exp(-.5)
    ends = []
    for inc in (-1,1):
        for i in range(j+inc,len(t) if inc>0 else -1,inc):
            if u[i]<=target:
                a = i-inc
                ends.append(t[a]+(t[i]-t[a])*(target-u[a])/(u[i]-u[a]))
                break
    return float((ends[1]-ends[0])/2) if len(ends)==2 else None


def signal(n,shape,pat,spacing,incident,mesh):
    J = n//2
    d = spacing*1.e-6
    edge,extra,offset,steps,knots = MESH[mesh]
    recoil = 2.e3*p.RECOIL
    centre = recoil*(J*T-J*(J-1)*d)
    # More than twice the furthest offset from the intended path plus a
    # 40 mm guard on each side for residual velocity and pulse envelopes.
    reach = max(centre,2*recoil*J*T-centre)+40
    size = 2**int(np.ceil(np.log2(2*reach*extra*edge/(np.pi*R))))
    v,dz = grid(size,edge,offset)
    delay = np.array([0.])
    if n>=30:
        delay = np.array([-12,-8,-6,-5,-4,-3,-2,-1,0,1,2,3,4,5,6,8,12])*.25e9/(J*p.K*.2)
    src = r.tables(shape,steps,knots)
    vel = np.linspace(-16.,16.,knots)
    select = CubicSpline(vel,f.op.propagate(vel*.001,np.full_like(vel,np.pi),
                               300*r.SHAPES[shape],steps)[1])
    phi = r.phases(pat,J)
    x = np.empty((len(delay)+3,size),complex)
    flux = complete = 0.
    full = 0j
    for i in range(0,size,16384):
        sl = slice(i,i+16384)
        q = v[sl]
        _,a,b,h,k = src(q).T
        w = select(q)*np.exp(-.25*(q/incident)**2)
        flux += np.sum(abs(w)**2)
        w *= free(q,-centre)
        slow,terms,_,_ = r.propagate(q,a,b,h,k,d,phi)
        omega = q*p.K*.001
        x[0,sl] = h
        x[1,sl] = k
        x[2,sl] = w*slow
        y = w*np.exp(-2j*T*omega)
        for j,t in enumerate(delay):
            x[3+j,sl] = y*arrival(terms,np.exp(-1.e-6j*omega*t))
        fast = x[3+len(delay)//2,sl]
        complete += np.sum(abs(w*slow)**2+abs(fast)**2)
        full += np.sum(-4*h*k*w*slow*fast.conj())
    assert 0<complete<=flux*(1+1.e-7)
    return x,dz,delay,float(flux),float(complete/flux),float(abs(full)/complete)


def masks(z):
    def window(w,b,offset):
        x = z+offset
        return ndtr((w-x)/b)-ndtr((-w-x)/b)
    return np.array([[window(w,b,x) for x in (0,-6,6)] for w,b in MASKS])


def camera(array,dz,delay,flux):
    radius = int(np.ceil(13/dz))
    assert 2*radius<array.shape[1]
    z = np.arange(-radius,radius)*dz
    W = masks(z)
    h,k,slow = array[:3]
    left = image(h*slow,radius)
    right = image(k*slow,radius)
    out = [[] for _ in MASKS]
    # The final pulse and the preceding descent shift together. Express
    # the fast port in its translated frame, at the same time since the pulse.
    for fast in array[3:]:
        a,b = moments(left,image(-k.conj()*fast,radius))
        d,e = moments(right,image(h.conj()*fast,radius))
        vals = W.reshape(-1,len(z))@np.array([a,b.real,b.imag,d,e.real,e.imag]).T
        for seq,(near,down,up) in zip(out,vals.reshape(-1,3,6)):
            i,j,q = near[:3]+up[3:]
            l,m,u = down[:3]+near[3:]
            y = swing(i,j+1j*q,l,m+1j*u)
            seq.append([float((i+l)/flux),y,float(i/(i+l)),float(np.hypot(j+m,q+u)/(i+l))])
    data = {}
    for (w,b),seq in zip(MASKS,out):
        y = np.array(seq)
        mid = len(y)//2
        kmax = np.argmax(y[:,1])
        data[f"{w}/{b}"] = dict(number=seq[mid][0],contrast=seq[kmax][1],
            centre=seq[mid][1],shift=float(delay[kmax]),time=width(delay,y[:,1]),
            fraction=seq[mid][2],modulation=seq[mid][3],scan=seq)
    return data


def trial(key):
    if key=="tests":
        return c.tests("packet","reentry")
    n,shape,pat,d,w,mesh = key.split("_")
    data,dz,t,flux,rate,contrast = signal(int(n),shape,pat,int(d),float(w),mesh)
    return dict(data=camera(data,dz,t,flux),dz=dz,period=dz*data.shape[1],
                times=t.tolist(),rate=rate,contrast=contrast)


def assess(block,mask,life):
    read = {n:q["data"][mask] for n,q in block.items()}
    y = {}
    for n,r0 in read.items():
        obs = f.OBS[n]
        ratio = r0["number"]/read[2]["number"]*np.exp(-(n-2)/life)
        for metric,value in (("count",float(ratio)),("contrast",r0["contrast"]),("time",r0["time"])):
            if metric in obs:
                y[f"{n}/{metric}"] = f.count.compare(value,obs[metric]) if value is not None else None
    def worst(keys):
        return max(abs(y[k]["pull"]) if y[k] else 1.e6 for k in keys)
    return dict(total=worst(y),primary=worst(PRIORITY),
        count=worst([k for k in PRIORITY if k.endswith("/count")]),
        delay=worst([k for k in PRIORITY if k.endswith("/time")]),
        triplet=worst([k for k in y if k.startswith("90/")]),readings=y)


PRIORITY = [f"{n}/{k}" for n in f.ORDERS for k,z in f.OBS[n].items()
            if "reference" in z and abs(z["pull"])<=2]


def reduce(rows):
    tests = rows.pop("tests")
    old = json.loads((c.HERE/"reentry_results.json").read_bytes())["summary"]
    cases,flags,changes = {},[],{}
    for a,b,d,w in OPTIONS:
        key = f"{a}_{b}_{d}_{w}"
        def records(m):
            out = {2:rows[f"2_{a}_locked_1000_{w}_{m}"]}
            out.update({n:rows[f"{n}_{key}_{m}"] for n in f.ORDERS[1:]})
            return out
        hi,lo = records("fine"),records("low")
        old90 = old[f"{a}_{d}_{b}"][str(float(w))]
        drift = abs(hi[90]["rate"]*np.exp(-88/75)-old90["count90"])
        dc = abs(hi[90]["contrast"]-old90["contrast90"])
        changes[key] = dict(count90=float(drift),contrast90=float(dc))
        for mask in hi[2]["data"]:
            tag = key+"/"+mask
            change = 0.
            dt = 0.
            for n in f.ORDERS:
                x,y = hi[n]["data"][mask],lo[n]["data"][mask]
                for k in ("number","contrast","centre","fraction","modulation"):
                    change = max(change,abs(x[k]-y[k]))
                if n>=30:
                    if (x["time"] is None)!=(y["time"] is None):
                        dt = 1.e6
                    elif x["time"] is not None:
                        dt = max(dt,abs(x["time"]-y["time"]))
            stable = max(change,drift,dc)<=.001 and dt<=.03
            if not stable:
                flags.append(tag)
            for life in (55,75,95):
                score = assess(hi,mask,life)
                cases[tag+"/"+str(life)] = dict(**score,stable=bool(stable),change=change,dt=dt)
    def summary(chosen):
        if not chosen:
            return dict(settings=0)
        out = {}
        for tag in ("total","primary","count","delay","triplet"):
            name = min(chosen,key=lambda k:chosen[k][tag])
            case = chosen[name]
            base,w,b,_ = name.split("/")
            mask = w+"/"+b
            scan = {}
            for n in f.ORDERS:
                key = f"{n}_{base}_fine"
                if n==2:
                    a,_,_,u = base.split("_")
                    key = f"2_{a}_locked_1000_{u}_fine"
                row = rows[key]
                scan[n] = dict(times=row["times"],**row["data"][mask])
            out[tag] = dict(name=name,passes=sum(y[tag]<=2 for y in chosen.values()),
                            best=case,scan=scan)
        def interval(metric):
            vals = [q["readings"]["90/"+metric]["predicted"] for q in chosen.values()
                    if q["readings"]["90/"+metric] is not None]
            return [min(vals),max(vals)] if vals else None
        return dict(settings=len(chosen),range90={k:interval(k) for k in ("count","contrast","time")},**out)
    stable = {k:v for k,v in cases.items() if v["stable"]}
    return dict(tests=tests,priority=PRIORITY,observations=f.OBS,changes=changes,
        raw=summary(cases),resolved=summary(stable),flags=flags,
        central=summary({k:v for k,v in stable.items() if k.endswith("/75")}),
        nominal=summary({k:v for k,v in stable.items() if k.startswith("nominal_") and k.endswith("/75")}))


if __name__=="__main__":
    c.dispatch("world-packet",PARTS,FILES,trial,reduce)
