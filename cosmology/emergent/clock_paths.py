"""Comparisons of physical phase at reunion and after an external mass perturbation."""
import json
import sys
import unittest
from . import scalar_inertia as inert, cancellation as p, carrier as c, dressed as d
import numpy as np
from numba import njit
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

NAME = "recurring-cosmos-paths-run"
RECIPE = p.r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**inert.SOURCES,"paths_grid":sha(RECIPE),
           **{k:sha(p.r.HERE/k) for k in ("clock_paths.md","clock_paths.py","test_clock_paths.py")}}
LEVELS = dict(inert.LOAD,equal=inert.m.INFERRED)


def release(a,v,L,load,n):
    x,z,h,dot,r = inert.moving(a[0],load,L,n,v,True)
    _,z2,h2,dot2,r2 = inert.moving(a[1],load,L,n,-v,True)
    s = c.State(n,c.OMEGA**2*load,0.,x,np.stack([z,z2]),h+h2,dot+dot2)
    s.unit = np.exp(2j*np.pi*x/L)
    return s,[r,r2]


def read(s):
    rho = np.sum(abs(s.z)**2,axis=1)
    moment = np.sum(rho*s.unit,axis=1)/rho.sum(axis=1)
    pos = np.angle(moment)*len(s.x)/(s.n*2*np.pi)
    # Six-point interpolation on the periodic ring.
    cell = pos*s.n
    centre = np.floor(cell).astype(int)
    delta = cell-centre
    z = np.zeros(2,complex)
    for k in range(-2,4):
        coeff = np.ones(2)
        for j in range(-2,4):
            if k!=j:
                coeff *= (delta-j)/(k-j)
        indexes = (centre+k+len(s.x)//2)%len(s.x)
        z += coeff*s.z[np.arange(2),:,indexes].sum(axis=1)
    return pos,z,float(min(abs(moment)))


def phase_trace(signal):
    z = np.array(signal).T
    phi = -np.unwrap(np.angle(z),axis=1)
    phi -= phi[:,0,None].copy()
    if np.min(abs(z))<1.e-6 or np.max(abs(np.diff(phi)))>np.pi/2 or np.min(np.diff(phi))<=0:
        raise ArithmeticError("carrier lost")
    return phi


def meeting(t,pos,phase,reference,L):
    gap = pos[0]-pos[1]
    crossings = np.flatnonzero(gap>=L)
    if not len(crossings):
        raise ArithmeticError("no crossing before deadline")
    i = int(crossings[0])
    stop = float(np.interp(L,gap[i-1:i+1],t[i-1:i+1]))
    end = np.array([np.interp(stop,t,z) for z in phase])
    def normalize(w):
        return float(end[0]/w[0]-end[1]/w[1])
    def rate(stride):
        return (4*phase[:,stride]-phase[:,2*stride])/(2*t[stride])
    arrival = []
    null = t+pos[1]
    if np.min(np.diff(null[:i+1]))<=0:
        raise ArithmeticError("ambiguous reception")
    for frac in (.125,.25,.375):
        send = frac*stop
        start = np.interp(send,t,phase[0])
        second = np.interp(start+2*np.pi,phase[0],t)
        out = np.array([send,second])
        incoming = np.interp(out+np.interp(out,t,pos[0]),null[:i+1],t[:i+1])
        if incoming[-1]>=stop or np.min(incoming-out)<=0:
            continue
        cycles = np.interp(incoming,t,phase[1])/(2*np.pi)
        arrival.append(dict(sent=out.tolist(),received=incoming.tolist(),
            factor=float(np.diff(incoming)[0]/np.diff(out)[0]),cycles=float(cycles[1]-cycles[0])))
    return dict(time=stop,arrival=arrival,phase=end.tolist(),rate=rate(1).tolist(),
        normalized=normalize(rate(1)),coarser=normalize(rate(2)),isolated=normalize(reference))


def path(L,level,v,n):
    a = (.60,.60) if level=="equal" else p.BASE
    s,ref = release(a,v,L,LEVELS[level],n)
    t = np.arange(int(4*(1.12*L/(2*abs(v))+8))+1)*.25
    q0,E0 = c.charge(s),sum(c.energy(s)[:2])
    track,z,visibility = [],[],[]
    for i in range(len(t)):
        if i:
            c.advance(s,n//4)
        x,line,mag = read(s)
        track.append(x)
        z.append(line)
        visibility.append(mag)
    pos = np.sign(v)*L/(2*np.pi)*np.unwrap(2*np.pi*np.array(track).T/L,axis=1)
    row = dict(visibility=min(visibility),charge=float(max(abs(c.charge(s)-q0))),
               energy=sum(c.energy(s)[:2])-E0,reference=ref)
    try:
        if min(visibility)<.5:
            raise ArithmeticError("poor localization")
        phi = phase_trace(z)
        row.update(meeting(t,pos,phi,ref,L))
        row["track"] = np.column_stack((t,pos.T,phi.T))[::32].tolist()
    except ArithmeticError as e:
        row["lost"] = str(e)
    return row


@njit
def step(z,f,pi,n,kap,start,count,T,amplitude):
    for j in range(start,start+count):
        u = (j+.5)/(n*T)
        b = amplitude*np.sin(np.pi*u)**2*np.cos(4*np.pi*u) if u<1 else 0.
        correction = .5*c.OMEGA**2*b/n
        for k in range(len(f)):
            pi[k] += correction
            f[k] += b
        c.kernel(z,f,pi,n,kap,0.,1)
        for k in range(len(f)):
            f[k] -= b
            pi[k] += correction


def pulse(L,level,T,n,b):
    s,w,_ = d.prepare(p.BASE,0.,LEVELS[level],L,n,tol=1.e-10)
    q,E0 = c.charge(s),sum(c.energy(s)[:2])
    f0,z0 = s.phi.copy(),s.z.copy()
    t = np.arange(4*(T+128)+1)*.25
    mid = len(s.x)//2
    signal,flux,points = [],[],[]
    for i,x in enumerate(t):
        if i:
            if b and x<=T:
                step(s.z,s.phi,s.pi,n,s.kappa,(i-1)*(n//4),n//4,T,b)
            else:
                c.advance(s,n//4)
        signal.append(s.z[:,:,mid].sum(axis=1))
        faces = mid+n*np.array([-16,16,-32,32])
        g = .5*n*((s.phi[faces+1]-f0[faces+1])-(s.phi[faces-1]-f0[faces-1]))
        flux.append(-c.SPEED**2*(g*s.pi[faces])*np.array([-1,1,-1,1])/s.kappa if s.kappa else np.zeros(4))
        if i%16==0:
            strength = np.sum(abs(s.z)**2,axis=1)
            overlap = abs(np.sum(z0.conj()*s.z,axis=(1,2)))/(n*q)
            points.append(dict(t=float(x),width=(q/strength[:,mid]).tolist(),overlap=overlap.tolist(),
                field=float(s.phi[mid]),energy=sum(c.energy(s)[:2])-E0 if x>=T else None))
    f = np.array(flux).reshape(len(t),2,2)
    def energy(x):
        return ((x[:-1]+x[1:]).sum(axis=(0,2))*.125).tolist()
    phi = phase_trace(signal)
    slope = np.gradient(phi,t,axis=1,edge_order=2)/w[:,None]
    relative = slope[0]-slope[1]
    phase = phi[0]/w[0]-phi[1]/w[1]
    return dict(net=energy(f),outward=energy(np.maximum(0.,f)),energy=sum(c.energy(s)[:2])-E0,
        charge=float(max(abs(c.charge(s)-q))),phase=float(phase[-1]),cut=float(phase[T*4]),
        recovery=float(relative[-1]),signal=relative[::4].tolist(),track=points)


def trial(key):
    kind,L,level,parameter,action,n = key.split("_")
    if kind=="path":
        v = float(parameter)*(1 if action=="right" else -1)
        return path(int(L),level,v,int(n))
    return pulse(int(L),level,int(parameter),int(n),float(action))


def summary():
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    flags = [k for k,x in data.items() if "lost" in x or x["charge"]>1.e-7]
    recovery,reunions = {},{}
    for key,v in data.items():
        kind,L,level,param,action,n = key.split("_")
        if kind=="path":
            if "lost" not in v:
                reunions.setdefault("_".join((L,level,param,action)),{})[n] = {
                    k:v[k] for k in ("time","normalized","coarser","isolated","visibility","arrival")}
            continue
        if float(action)<=0:
            continue
        T = int(param)
        rows = [data[f"pulse_{L}_{level}_{param}_{a}_{n}"] for a in (action,"-"+action,"0")]
        if any("lost" in x for x in rows):
            continue
        plus,minus,zero = rows
        def odd(k):
            return float((plus[k]-minus[k])/(2*float(action)))
        curve = (np.array(plus["signal"])-minus["signal"])/(2*float(action))
        recovery.setdefault("_".join((L,level,param,action)),{})[n] = dict(
            during=float(np.max(abs(curve[:T+1]))),after=float(np.max(abs(curve[T:]))),
            last=float(np.max(abs(curve[-32:]))),cut=odd("cut"),phase=odd("phase"),
            baseline=zero["phase"],energy=.5*(plus["energy"]+minus["energy"])-zero["energy"],
            flux=(.5*(np.array(plus["net"])+minus["net"])-zero["net"]).tolist())
    test = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_clock_paths"))
    if not test.wasSuccessful():
        flags.append("tests")
    return dict(tests=test.testsRun,flags=flags,sources=SOURCES,inputs=inputs,rows=data,
                recovery=recovery,reunions=reunions)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        try:
            row = trial(key)
        except ArithmeticError as exc:
            row = dict(lost=str(exc))
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=row))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
