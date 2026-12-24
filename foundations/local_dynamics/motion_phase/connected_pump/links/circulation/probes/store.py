"""An adjacent, immobile mode with reversible, phase-selective contact.
Both propagators see exactly the same return, optical phase and detector.
"""
import numpy as np
from .... import pump, trials
from ..tube import camera
from . import maps, balance

THETA = np.pi/12
# Band midpoint of the nominal untrapped cell at the first degeneracy of bare sites.
STORE_E = float(np.linalg.eigvalsh(pump.matrices("fast",np.array([.25]),96,0.,1.)[0])[:2].mean())
METHODS = ("wave","local")
PHASES = tuple("noise"+str(i) for i in range(8))


def start(ms,wait,cfg,depths,offset):
    z = maps.setup(ms,wait,cfg,offset,depths)
    z.update(oldB=np.zeros_like(z["old"]),nowB=np.zeros_like(z["now"]),
             dark=np.zeros_like(z["wave"]),energy=STORE_E+offset)
    return z


def couple(z,angle):
    c,s = np.cos(angle),np.sin(angle)
    for a,b in (("wave","dark"),("old","oldB"),("now","nowB")):
        x,y = z[a],z[b]
        z[a],z[b] = c*x-s*y,s*x+c*y


def idle(a,b,h,steps):
    # Exact power of the two-sample recurrence for the nonpropagating rail.
    angle = np.arcsin(h)
    u,v = np.exp(-1j*angle),-np.exp(1j*angle)
    pos = (b-v*a)/(u-v)
    neg = a-pos
    p,q = np.exp(-1j*angle*steps)*pos,((-1)**steps)*np.exp(1j*angle*steps)*neg
    return p+q, u*p+v*q


def advance(z,a,b,duration,elapsed,noise,previous,endpoint):
    count = round(duration/z["tick"])*z["L"]
    budget = balance.advance(z,a,b,duration,elapsed,noise,previous,endpoint)
    if z["active"]:
        z["dark"] *= np.exp(-1j*z["energy"]*duration*pump.RATE)
        z["oldB"],z["nowB"] = idle(z["oldB"],z["nowB"],z["dt"]*z["energy"],count)
    return budget


def moments(a,b,n):
    if a is b:
        density = np.sum(abs(a)**2,axis=1)
        links = (a[:-1].conj()*a[1:]).sum(1)
    else:
        density = np.einsum("ij,ij->i",a.conj(),b).real
        links = .5*(np.einsum("ij,ij->i",a[:-1].conj(),b[1:])+
                     np.einsum("ij,ij->i",b[:-1].conj(),a[1:]))
    return density,links.real,n*float(links.imag.sum())


def ledger(z,phi):
    # Signed action and its H and P moments. Impulse units hbar/d.
    v = z["static"]-z["depths"][1]*np.cos(np.pi*(z["x"]-phi))**2
    J,n = z["J"],z["n"]
    out = {}
    for method in METHODS:
        if method=="wave":
            a = b = z["wave"].T
            u = w = z["dark"].T
        else:
            a,b,u,w = [z[k][1:-1] for k in ("old","now","oldB","nowB")]
        d,links,p = moments(a,b,n)
        if z["active"]:
            h,_,pd = moments(u,w,n)
            mass = h.sum()
        else:
            pd,mass = 0.,0.
        energy_a = 2*J*(d.sum()-links.sum())+d@v
        # Central difference momentum has a computable Dirichlet wall force.
        trap = -n*(links@np.diff(z["trap"]))
        optical = -n*(links@np.diff(v-z["trap"]))
        wall = n*J*(d[0]-d[-1])
        out[method] = dict(d=d,total=d.sum()+mass,stored=mass,E=energy_a+mass*z["energy"],
              P=p+pd,storeP=pd,storeE=mass*z["energy"],F=np.array([trap,optical,wall]))
    return v,out


def intensity(z,method):
    if method=="wave":
        return np.sum(abs(z["wave"])**2+abs(z["dark"])**2,axis=0)
    return .5*sum((abs(z[k][1:-1])**2).sum(1) for k in ("old","now","oldB","nowB"))


def run(ms,wait,arm,cfg,*,cycles=1,depths=(30.,30.),offset=0.,samples=1):
    if arm not in ("bare","store","flip","quarter","reverseTag",*PHASES):
        raise ValueError(arm)
    noise = np.pi*int(arm[-1])/4 if arm in PHASES else None
    z = start(ms,wait,cfg,depths,offset)
    z["active"] = arm not in ("bare",*PHASES)
    kick = {"flip":np.pi,"quarter":np.pi/2,"reverseTag":-np.pi/2}.get(arm,0.)
    elapsed = 0.
    v,initial = ledger(z,0.)
    current = initial
    clouds = {m:[intensity(z,m)] for m in METHODS}
    logs = {m:dict(work=0.,pulse_work=0.,pulse_impulse=0.,impulse=np.zeros(3),
                   norm_error=0.,hold_energy_error=0.,events=[]) for m in METHODS}
    for cycle in range(cycles):
        for a,b,length in maps.path(ms,5,wait,1):
            ticks = round(length/z["tick"])
            pieces = min(ticks,samples)
            for i in range(pieces):
                lo,hi = i*ticks//pieces,(i+1)*ticks//pieces
                start_phi = a+(b-a)*lo/ticks
                end_phi = a+(b-a)*hi/ticks
                span = z["tick"]*(hi-lo)
                phi = end_phi
                if noise is not None:
                    phi += .007*np.sin(np.pi*phi)**2*np.sin(2*np.pi*(elapsed+span)+noise)
                end_v = z["static"]-z["depths"][1]*np.cos(np.pi*(z["x"]-phi))**2
                budget = advance(z,start_phi,end_phi,span,elapsed,noise,v,end_v)
                elapsed += span
                next_v,next_q = ledger(z,phi)
                for m,r in logs.items():
                    x,y = current[m],next_q[m]
                    r["work"] += budget[m][0]
                    r["impulse"] += budget[m][1]
                    r["norm_error"] = max(r["norm_error"],abs(y["total"]-1))
                    if a==b and noise is None:
                        r["hold_energy_error"] = max(r["hold_energy_error"],abs(y["E"]-x["E"]))
                v,current = next_v,next_q
            if a==b or not z["active"]:
                continue
            port = int(round(20*b))
            if port in (4,14):
                couple(z,THETA)
            elif port in (6,16):
                couple(z,-THETA)
            elif port==5 and kick:
                for key in ("dark","oldB","nowB"):
                    z[key] *= np.exp(1j*kick)
            else:
                continue
            v,after = ledger(z,b)
            for m,r in logs.items():
                x,y = current[m],after[m]
                r["pulse_work"] += y["E"]-x["E"]
                r["pulse_impulse"] += y["P"]-x["P"]
                r["events"].append(dict(cycle=cycle,port=port,time=elapsed,stored=y["stored"],
                    returned=x["stored"]-y["stored"],store_energy=y["storeE"],store_momentum=y["storeP"],
                    work=y["E"]-x["E"]))
                if cycle==0 and port==6:
                    r["first_return"] = x["stored"]-y["stored"]
            current = after
        for m in METHODS:
            clouds[m].append(intensity(z,m))
    for m,r in logs.items():
        y = current[m]
        fit = camera.observe(z["x"],np.asarray(clouds[m]),3.,0.)
        px = np.array(fit["fitted_centres_px"])
        positions = (px[1:]-px[0])/camera.PIXEL
        dp = y["P"]-initial[m]["P"]
        de = y["E"]-initial[m]["E"]
        r.update(image=float(positions[-1]/cycles),slope=trials.fitted(positions),
                 positions=positions.tolist(),width=fit["width_px"],stored=y["stored"],
                 dE=de,dP=dp,energy_residual=de-r["work"]-r["pulse_work"],
                 impulse_residual=dp-sum(r["impulse"])-r["pulse_impulse"],
                 impulse=r["impulse"].tolist(),store_energy=y["storeE"],store_momentum=y["storeP"])
        if r["norm_error"]>2.e-7 or abs(r["pulse_impulse"])>1.e-7:
            raise ArithmeticError("lost action or contact momentum")
    return dict(logs,ms=ms,wait=wait,arm=arm,cycles=cycles,tail=z["tail"],
                store_energy=STORE_E,angle=THETA,depths=list(depths),elapsed=elapsed)
