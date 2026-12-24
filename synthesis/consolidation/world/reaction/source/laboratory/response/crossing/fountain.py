"""Joint visibility, count and delay in the independent 1.04 s atom fountain."""
from itertools import product
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
from . import common as c, coupled as op
from ...selection import count

p = c.p
T = 1.04
PRE = 2.6-2*T
RADIUS = .020
ZR = p.K*RADIUS**2/4
ORDERS = count.ORDERS
PROFILE = {"quiet":(.25,.5,0.,0.),"open":(.5,2.,0.,0.),
           "converge":(1.,2.,-.8,0.),"drift":(.5,2.,0.,2.)}
MESH = {"low":(13,64,32768,4481),"fine":(16,144,65536,15121)}
PARTS = ["tests","pilot",*("_".join(map(str,v)) for v in
         product(count.WIDTHS,PROFILE,(0,5,10),(300,1000,3000),MESH))]
OBS = count.measurements()
FILES = ("fountain.py","fountain.md","test_fountain.py","coupled.py",
         "../../selection/count.py","../../selection/figure35.json","../../selection/pulse.py")


def sample(width,launch,power,seed):
    z = ndtri(np.clip(qmc.Sobol(d=5,scramble=True,seed=seed).random_base2(power-1),1.e-12,1-1.e-12))
    z = np.vstack((z,-z))
    s,v,rho,drift = PROFILE[launch]
    vel = v*(rho*z[:,1:3]+np.sqrt(1-rho*rho)*z[:,3:5])
    vel[:,0] += drift
    x = s*z[:,1:3]+PRE*vel
    return z[:,0]*width*.001,x*.001,vel*.001


def times(j,d):
    t = j*d
    return np.array([t,T-t,T+t,2*T-t])


def sequence(cloud,offset,d,steps,plane=False):
    v,pos,vel = cloud
    def beam(t):
        xy = pos+vel*t-[offset,0.]
        r = (xy*xy).sum(axis=1)
        return (np.ones_like(v) if plane else np.exp(-2*r/RADIUS**2)),p.K*r/(4*ZR)
    def event(t,width=60,factor=1.):
        g,phase = beam(t)
        a,b = op.propagate(v,np.pi*factor*g,width,steps)
        return a,b,g,phase
    sel = abs(event(-PRE,300)[1])**2
    a,b,_,s = event(0.,30,.5)
    _,m,_,h = event(T)
    e,f,_,z = event(2*T,30,.5)
    path1,path2 = -b*m.conj(),a*m
    phi = s-2*h+z
    dose = np.zeros_like(v)
    out = {}
    for j in range(45):
        if j:
            u,r,y,t = [event(time) for time in times(j,d)]
            path1 *= -u[1]*r[1].conj()
            path2 *= -y[1]*t[1].conj()
            dose += (u[2]+r[2]+y[2]+t[2])/2
            phi += u[3]-r[3]-y[3]+t[3]
        n = 2*j+2
        if n in ORDERS:
            signal = -4*sel*path1*path2.conj()*e*f
            total = sel*(abs(path1)**2+abs(path2)**2)
            assert np.max(abs(signal)-total)<1.e-9
            out[n] = signal,total,phi.copy(),dose.copy()
    return out


def envelope(v,signal,n,size):
    # v in mm/s. Sample the full complex Fourier transform on the delay axis.
    span = 192.
    u = v*(size/span)+size/2
    i = u.astype(int)
    assert np.min(i)>=0 and np.max(i)<size-1
    w = u-i
    def deposit(a):
        return np.bincount(i,weights=a*(1-w),minlength=size)+np.bincount(i+1,weights=a*w,minlength=size)
    bins = deposit(signal.real)+1j*deposit(signal.imag)
    y = np.fft.fftshift(abs(np.fft.fft(bins)))
    dt = (2*np.pi/span)*1.e9/(n*p.K/2)
    mid = size//2
    window = max(1,min(mid//2,int(100/dt)))
    j = int(y[mid-window:mid+window+1].argmax())+mid-window
    threshold = y[j]*np.exp(-.5)
    def root(a):
        ids = np.flatnonzero(a<threshold)
        if not len(ids):
            return None
        k = int(ids[0])
        return float(dt*(k-1+(a[k-1]-threshold)/(a[k-1]-a[k])))
    neg,pos = root(y[j::-1]),root(y[j:])
    return dict(peak=float(y[j]/abs(signal).sum()),delay=float((j-mid)*dt),
                width=(neg+pos)/2 if neg is not None and pos is not None else None,
                left=neg,right=pos)


def examine(width,launch,offset,spacing,opts,pilot=False):
    power,steps,size,seed = opts
    state = sample(width,launch,power,seed)
    data = sequence(state,offset*.001,spacing*1.e-6,steps)
    base = data[2][1].sum()
    assert base>0
    v = state[0]*1000
    results = {}
    for n,(sig,flux,phase,dose) in data.items():
        by_setting = {}
        for local,L in product((False,True),(55,65,75,85,95)):
            weight = np.exp(-(dose if local else n-2)/L)
            total = float(np.sum(flux*weight))
            velocity = float(np.sqrt(np.sum((v*v)*flux*weight)/total))
            for curv in ((0,1) if pilot else (0,1,-1,10,-10,100,-100)):
                wave = sig*weight*np.exp(1j*curv*phase)
                fit = envelope(v,wave,n,size)
                contrast = float(fit["peak"]*abs(wave).sum()/total)
                key = f"{'local' if local else 'fixed'}/{L}/{curv}"
                by_setting[key] = dict(count=total/base,contrast=contrast,zero=float(abs(wave.sum())/total),
                    width=velocity,delay=fit["delay"],time=fit["width"],left=fit["left"],right=fit["right"])
        results[str(n)] = by_setting
    return dict(predictions=results,selected=float(base/len(v)))


def trial(k):
    if k=="tests":
        return c.tests("fountain")
    if k=="pilot":
        return examine(2.,"open",0,300,(9,48,16384,908),True)
    w,profile,x,d,r = k.split("_")
    return examine(float(w),profile,int(x),int(d),MESH[r])


def evaluate(q,key):
    pulls,passed = {},[]
    for n in ORDERS:
        for name in ("contrast","count","time"):
            if name not in OBS[n]:
                continue
            tag = f"{n}/{name}"
            point = OBS[n][name]
            if abs(point.get("pull",1.e6))<=2:
                passed.append(tag)
            value = q[str(n)][key][name]
            pulls[tag] = count.compare(value,point) if value is not None else None
    worst = max(abs(z["pull"]) if z else 1.e6 for z in pulls.values())
    orig = max((abs(pulls[k]["pull"]) if pulls[k] else 1.e6 for k in passed),default=None)
    return dict(worst=worst,reference=orig,priority=passed,readings=pulls)


def reduce(rows):
    test = rows.pop("tests")
    pilot = rows.pop("pilot")
    best,groups,flags = {},{},[]
    for name in rows:
        if not name.endswith("_fine"):
            continue
        a,b = rows[name[:-4]+"low"]["predictions"],rows[name]["predictions"]
        tab = []
        for key in b["2"]:
            mode,loss,curve = key.split("/")
            s = evaluate(b,key)
            check = evaluate(a,key)
            errors = [abs(z["pull"]-check["readings"][k]["pull"]) for k,z in s["readings"].items()
                      if z is not None and check["readings"][k] is not None]
            drift = max(errors,default=1.e6)
            tab.append((s["worst"],key,s["reference"],drift))
            labels = [mode+"/all"]
            if abs(int(curve))<=1:
                labels.append(mode+"/physical")
                if loss=="75":
                    labels.append(mode+"/central")
                if loss=="75" and curve=="0":
                    labels.append(mode+"/flat")
            for label,metric in product(labels,("worst","reference")):
                tag = label+"/"+metric
                if s[metric] is not None and (tag not in best or s[metric]<best[tag]["fine"][metric]):
                    best[tag] = dict(job=name,key=key,low=check,fine=s,
                                     profiles={k:v[key] for k,v in b.items()},refinement=drift)
        groups[name] = dict(best=min(tab),all_count=sum(z[0]<=2 for z in tab),
                            reference_count=sum(z[2] is not None and z[2]<=2 for z in tab),
                            selected=rows[name]["selected"])
        if any(z[0]>=1.e6 for z in tab):
            flags.append(name)
    return dict(tests=test,flags=flags,pilot=pilot,measurements=OBS,groups=groups,best=best)


if __name__=="__main__":
    c.dispatch("world-fountain",PARTS,FILES,trial,reduce)
