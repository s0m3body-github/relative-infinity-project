"""Independent momentum slopes at fixed stationary scalar energy."""
from . import scalar_inertia as old, scheduled
from . import carrier as c, cancellation as p, composition as m
from math import cos,sin
from numba import njit
import numpy as np

SPEEDS = {"half":.5,"six":.6,"root":2**(-.5),"eight":.8,"one":1.}
PRED = dict(zip(SPEEDS,(4.6408e-5,1.8051e-5,0.,-1.0155e-5,-2.3214e-5)))
LOAD = dict(inferred=m.INFERRED,middle=.05,old=.5,forecast=p.AT)
TYPES = {f"{a:.2f}":(a,) for a in p.TYPES}
TYPES.update(pair=(.60,.85),mixed=(.45,.75))


def constants(s,load):
    w = c.OMEGA*(s/c.SPEED)
    return w,load*w*w


def sample(angles,load,L,n,v,s):
    w,kappa = constants(s,load)
    gamma = 1/np.sqrt(1-v*v)
    g = p.Grid(L*gamma,160)
    mu = w/(gamma*np.sqrt(s*s-v*v))
    left,right = np.cosh(mu*g.x),np.cosh(mu*(g.H-g.x))
    g.green = -mu/np.sinh(mu*g.H)*(right[:,None]*g.I*left+left[:,None]*(g.W-g.I)*right)
    sol = g.solve(angles,load)
    x = np.arange(-L*n//2,L*n//2)/n
    t = 2*np.log1p(abs(x)*gamma/4)/np.log1p(g.H/4)-1
    def interp(arr):
        z = np.fft.rfft(np.r_[arr[::-1],arr[1:-1]]).real/(len(arr)-1)
        z[[0,-1]] *= .5
        return np.polynomial.chebyshev.chebval(t,z)
    field = interp(sol.h)
    grad = c.motion.derivative(field,1/n)
    R = float(grad@grad/(n*kappa))
    field_energy = .5*((v*v+s*s)*R+field@field/(n*load))
    E,P,S = field_energy,v*R,0.
    pressure = -field[0]**2/(2*load)
    q = []
    for A,B,omega in zip(sol.A,sol.B,sol.w):
        wave = interp(A)+1j*np.sign(x)*interp(B)
        spin = np.exp(1j*gamma*v*omega*x)*np.array([np.sqrt(gamma*(1+v))*wave,
                                                    np.sqrt(gamma*(1-v))*wave.conj()])
        fields = c.motion.fields(spin,1/n,0.,1+field,1.)
        E += fields["E"].sum()/n
        P += fields["P"].sum()/n
        S += fields["weight"].sum()/n
        q.append(float(fields["Q"].sum()/n))
        pressure += 2*(omega-1-field[0])*A[-1]**2+A[-1]**4
    return dict(E=float(E),P=float(P),source=float(S),G=s*s*R,scalar=v*R,
                Q=sum(q),charge=max(abs(x-4*y) for x,y in zip(q,angles)),
                boundary=float(L*pressure),tail=sol.edge,frequency=sol.w.tolist())


def boost(angles,load,L,n,s,rest=None):
    if rest is None:
        rest = sample(angles,load,L,n,0.,s)
    pairs = [[sample(angles,load,L,n,sign*v,s) for sign in (1,-1)] for v in old.SPEEDS]
    def derivative(k):
        a,b,d = [(x[k]-y[k])/(2*v) for v,(x,y) in zip(old.SPEEDS,pairs)]
        first,last = (4*b-a)/3,(4*d-b)/3
        return [a,b,d,first,last,(16*last-first)/15]
    slopes = derivative("P")
    M = slopes[-1]
    E,S,B,G = (rest[k] for k in ("E","source","boundary","G"))
    return dict(E=E,S=S,M=M,G=G,boundary=B,ratio=S/M,weight=S/E,raw=M-S,
        closure=M-E-B-(1/s**2-1)*G,static=S-E+B-G,
        corrected=M-S-2*B-(1/s**2-2)*G,scalar_slope=derivative("scalar")[-1],
        slopes=slopes,signed=[[r["P"] for r in pair] for pair in pairs],
        parity=max(abs(x["P"]+y["P"]) for x,y in pairs),tail=rest["tail"],
        speed_error=abs(slopes[-2]-slopes[-3]),
        charge=max(r["charge"] for pair in pairs for r in pair))


@njit
def evolve(z,f,pi,n,kap,s,w,count,sub):
    dt = 1/n
    b = .5*dt
    h = dt/sub
    tmp = np.empty_like(z)
    size = len(f)
    for _ in range(count):
        for i in range(size):
            a = b*(1+f[i])
            ca,si = cos(a),complex(0.,-sin(a))
            for j in range(len(z)):
                u,v,_r = c.phase(z[j,0,i],z[j,1,i],b)
                u,v,mix = c.change(u,v,ca,si)
                pi[i] -= b*kap*mix
                tmp[j,0,(i+1)%size],tmp[j,1,i-1] = u,v
        for _k in range(sub):
            for i in range(size):
                pi[i] += .5*h*(s*s*n*n*(f[(i+1)%size]+f[i-1]-2*f[i])-w*w*f[i])
            for i in range(size):
                f[i] += h*pi[i]
            for i in range(size):
                pi[i] += .5*h*(s*s*n*n*(f[(i+1)%size]+f[i-1]-2*f[i])-w*w*f[i])
        for i in range(size):
            a = b*(1+f[i])
            ca,si = cos(a),complex(0.,-sin(a))
            for j in range(len(z)):
                u,v,mix = c.change(tmp[j,0,i],tmp[j,1,i],ca,si)
                pi[i] -= b*kap*mix
                u,v,_r = c.phase(u,v,b)
                z[j,0,i],z[j,1,i] = u,v


def location(state,free,s,w):
    n = state.n
    f,v = state.phi-free.phi,state.pi-free.pi
    grad = c.motion.derivative(f,1/n)
    energy = (v*v+(s*grad)**2+(w*f)**2)/(2*state.kappa)
    terms = c.motion.fields(state.z[0],1/n,0.,1+state.phi,1.)
    def centre(density):
        return float(state.x@density/density.sum())
    em = terms["E"]
    pm = float(terms["P"].sum()/n)
    ph = float(-v@grad/(n*state.kappa))
    return dict(full=centre(em+energy),internal=centre(em+energy-free.phi*terms["weight"]),
        matter=centre(em),amount=centre(terms["Q"]),P=pm+ph,Pm=pm,Ph=ph,
        Q=float(terms["Q"].sum()/n),E=float((em+energy).sum()/n))


def force(angle,s,n,slope):
    w,kap = constants(s,m.INFERRED)
    def run(sign):
        a,b = old.launch(angle,m.INFERRED,384,n,sign*slope)
        a.kappa = kap
        rows = [location(a,b,s,w)]
        for t in range(4,49,4):
            evolve(a.z,a.phi,a.pi,n,kap,s,w,4*n,2)
            evolve(b.z[:0],b.phi,b.pi,n,0.,s,w,4*n,2)
            rows.append(location(a,b,s,w))
        return rows
    pos,neg = run(1),run(-1)
    def odd(t,k):
        return (neg[t//4][k]-pos[t//4][k])/(2*slope)
    motion = {}
    for t in (8,16,24,32,40):
        obs = dict(charge=(odd(t,"P")-odd(0,"P"))*w/sin(w*t))
        for h in (4,8):
            den = cos(w*t)*2*(1-cos(w*h))/w**2
            obs["acc"+str(h)] = {k:(odd(t+h,k)+odd(t-h,k)-2*odd(t,k))/den for k in old.OBS}
        motion[str(t)] = obs
    return dict(positive=pos,negative=neg,motion=motion,
                charge=max(abs(r["Q"]-4*angle) for r in pos+neg))


def trial(key):
    kind,shape,law,L,n = key.split("_")
    L,n = int(L),int(n)
    if kind=="force":
        return {k:force(float(shape),SPEEDS[law],n,old.SLOPE[k]) for k in ("weak","faint")}
    args = TYPES[shape],LOAD[law],L,n
    rest = sample(*args,0.,.5)
    return {k:boost(*args,s,rest) for k,s in SPEEDS.items()}


def reduce(rows,flags):
    out,tests,force_results = {},{},{}
    for key,v in rows.items():
        kind,shape,law,L,n = key.split("_")
        if "lost" in v:
            continue
        if kind=="boost":
            if any(max(abs(r["closure"]),abs(r["static"]),r["charge"],r["parity"])>1.e-6
                   for r in v.values()):
                flags.append(key)
            if shape!="0.60":
                continue
            group = {name:rows.get(f"boost_{name}_{law}_{L}_{n}",{}) for name in TYPES}
            for speed in SPEEDS:
                sub = {k:x[speed] for k,x in group.items() if speed in x}
                if "0.85" not in sub:
                    continue
                a,b = sub["0.60"],sub["0.85"]
                delta = a["ratio"]-b["ratio"]
                singles = [r["ratio"] for k,r in sub.items() if len(TYPES[k])==1]
                row = dict(delta=delta,energy=a["weight"]-b["weight"],
                    spread=max(singles)-min(singles),count=len(sub),
                    unit=max(abs(r["ratio"]-1) for r in sub.values()),
                    boundary=max(abs(2*r["boundary"]/r["M"]) for r in sub.values()),
                    corrected=max(abs(r["corrected"]/r["M"]) for r in sub.values()),
                    speed_error=max(r["speed_error"] for r in sub.values()))
                out.setdefault(f"{law}_{L}_{speed}",{})[n] = row
                if law=="inferred" and L=="384":
                    tests.setdefault(speed,{})[n] = dict(predicted=PRED[speed],observed=delta,
                        residual=delta-PRED[speed],first=a["ratio"],second=b["ratio"])
        elif shape=="0.60":
            pair = [rows.get(f"{tag}_{obj}_{label}_{L}_{n}",{}) for tag,label in
                    (("force",law),("boost","inferred")) for obj in ("0.60","0.85")]
            x,y,a,b = pair
            if law not in a or law not in b or "weak" not in y:
                continue
            for slope in ("weak","faint"):
                both = {}
                for t,u in x[slope]["motion"].items():
                    r = y[slope]["motion"][t]
                    d = {tag:{k:u[tag][k]-r[tag][k] for k in old.OBS} for tag in ("acc4","acc8")}
                    d["impulse"] = u["charge"]/a[law]["M"]-r["charge"]/b[law]["M"]
                    both[t] = d
                force_results.setdefault(f"{law}_{slope}",{})[n] = both
    for series in list(out.values())+list(tests.values()):
        if "96" in series and "48" in series:
            series["change"] = {k:abs(x-series["48"][k]) for k,x in series["96"].items()}
    return dict(forecast=tests,groups=out,gradient=force_results)


if __name__=="__main__":
    scheduled.study("speed","scalar_speed",old.SOURCES,trial,reduce)
