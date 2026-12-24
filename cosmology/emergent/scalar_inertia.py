"""Travelling self-field inertia and the response of extended bodies to an incident gradient."""
import json
import sys
import unittest
from . import composition as m, cancellation as p, carrier as c, dressed as d
import numpy as np
from numba import njit
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

NAME = "recurring-cosmos-inertia-run"
RECIPE = p.r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**p.SOURCES,**d.SOURCES,"inertia_grid":sha(RECIPE),
           **{k:sha(p.r.HERE/k) for k in ("scalar_inertia.md","scalar_inertia.py","test_scalar_inertia.py",
                                                "composition.py","composition_results.json")}}
LOAD = {"forecast":p.AT,"inferred":m.INFERRED,"old":.5,"passive":0.}
SLOPE = {"previous":.0003,"weak":.000075,"faint":.00001875}
SPEEDS = (.02,.01,.005)
OBS = ("full","internal","matter","amount")


def moving(a,load,L,n,v,return_fields=False):
    # Use the matter rest coordinate for the travelling solution, at the original lab circumference.
    gamma = 1/np.sqrt(1-v*v)
    g = p.Grid(L*gamma,160)
    mu = c.OMEGA/(gamma*np.sqrt(c.SPEED**2-v*v))
    left,right = np.cosh(mu*g.x),np.cosh(mu*(g.H-g.x))
    g.green = -mu/np.sinh(mu*g.H)*(right[:,None]*g.I*left+left[:,None]*(g.W-g.I)*right)
    sol = g.solve((a,),load)
    x = np.arange(-L*n//2,L*n//2)/n
    t = 2*np.log1p(abs(x)*gamma/4)/np.log1p(g.H/4)-1
    def interp(arr):
        z = np.fft.rfft(np.r_[arr[::-1],arr[1:-1]]).real/(len(arr)-1)
        z[[0,-1]] *= .5
        return np.polynomial.chebyshev.chebval(t,z)
    field = interp(sol.h)
    wave = interp(sol.A[0])+1j*np.sign(x)*interp(sol.B[0])
    z = np.exp(1j*gamma*v*sol.w[0]*x)*np.array([np.sqrt(gamma*(1+v))*wave,
                                                np.sqrt(gamma*(1-v))*wave.conj()])
    fields = c.motion.fields(z,1/n,0.,1+field,1.)
    grad = c.motion.derivative(field,1/n)
    if return_fields:
        return x,z,field,-v*grad,float(sol.w[0]/gamma)
    # h_t = -v h_x in lab coordinates.
    norm = load*c.OMEGA**2
    R = float(grad@grad/(n*norm)) if load else 0.
    scalar_energy = (.5*((v*v+c.SPEED**2)*R+field@field/(n*load))) if load else 0.
    pressure = -field[0]**2/(2*load) if load else 0.
    return dict(E=float(fields["E"].sum()/n+scalar_energy),
                P=float(fields["P"].sum()/n+v*R),matter=float(fields["P"].sum()/n),
                Q=float(fields["Q"].sum()/n),source=float(fields["weight"].sum()/n),
                field=float(scalar_energy),scalar=v*R,R=R,pressure=float(pressure),
                tail=float(abs(wave[0])),omega=float(sol.w[0]))


def boost(a,load,L,n):
    rest = moving(a,load,L,n,0.)
    pairs = [[moving(a,load,L,n,sg*v) for sg in (1,-1)] for v in SPEEDS]
    def derivative(k):
        raw = [(x[k]-y[k])/(2*v) for v,(x,y) in zip(SPEEDS,pairs)]
        return raw+[(4*b-a)/3 for a,b in zip(raw,raw[1:])]
    slopes = derivative("P")
    M = slopes[-1]
    return dict(rest=rest,pairs=pairs,slopes=slopes,inertia=M,scalar_inertia=derivative("scalar")[-1],
        analytic=rest["E"]+L*rest["pressure"]+(1-c.SPEED**2)*rest["R"],
        speed_error=abs(slopes[-2]-M),
        ratio=rest["source"]/M,weight=rest["source"]/rest["E"],
        parity=max(abs(x["P"]+y["P"]) for x,y in pairs),
        charge_error=max(abs(row["Q"]-4*a) for pair in pairs for row in pair))


def launch(a,load,L,n,slope):
    s,_,_ = d.prepare((a,),0.,load,L,n,0.,1.e-10)
    f = slope*np.sign(s.x)*np.minimum(abs(s.x),L/2-abs(s.x))
    inc = c.State(n,0.,0.,s.x,np.zeros_like(s.z),f,np.zeros_like(f))
    s.phi += f
    return s,inc


@njit
def passive(f,q,n,count,w):
    for _ in range(count):
        for i in range(len(f)):
            q[i] += .5/n*(.25*n*n*(f[(i+1)%len(f)]+f[i-1]-2*f[i])-w*w*f[i])
        for i in range(len(f)):
            f[i] += q[i]/n
        for i in range(len(f)):
            q[i] += .5/n*(.25*n*n*(f[(i+1)%len(f)]+f[i-1]-2*f[i])-w*w*f[i])


def location(s,f):
    field = s.phi-f.phi
    vel = s.pi-f.pi
    grad = c.motion.derivative(field,1/s.n)
    energy = ((vel**2+(c.SPEED*grad)**2+(c.OMEGA*field)**2)/(2*s.kappa) if s.kappa else 0.)
    terms = c.motion.fields(s.z[0],1/s.n,0.,1+s.phi,1.)
    p = float(terms["P"].sum()/s.n)
    ph = float(-np.sum(vel*grad)/(s.kappa*s.n)) if s.kappa else 0.
    def centre(w):
        return float(np.sum(s.x*w)/np.sum(w))
    e = terms["E"]
    return dict(full=centre(e+energy),internal=centre(e+energy-f.phi*terms["weight"]),
        matter=centre(e),amount=centre(terms["Q"]),P=p+ph,Pm=p,Ph=ph,Q=float(terms["Q"].sum()/s.n),
        E=float((e+energy).sum()/s.n),edge=float(terms["Q"][abs(s.x)>s.x[-1]-8].sum()/s.n))


def run(s,f,T):
    records = {"0":location(s,f)}
    for t in range(4,T+1,4):
        c.advance(s,4*s.n)
        passive(f.phi,f.pi,s.n,4*s.n,c.OMEGA)
        records[str(t)] = location(s,f)
    return records


def gradient(a,load,L,n,slope):
    plus,minus = [run(*launch(a,load,L,n,k*slope),48) for k in (1,-1)]
    def odd(t,k):
        return (minus[str(t)][k]-plus[str(t)][k])/(2*slope)
    motion = {}
    for t in (8,16,24,32,40):
        w = c.OMEGA
        displacement = (1-np.cos(w*t))/w**2
        impulse = np.sin(w*t)/w
        entry = dict(shift={k:(odd(t,k)-odd(0,k))/displacement for k in OBS},
                    charge=(odd(t,"P")-odd(0,"P"))/impulse)
        for h in (4,8):
            den = np.cos(w*t)*2*(1-np.cos(w*h))/w**2
            entry["acc"+str(h)] = {k:(odd(t+h,k)+odd(t-h,k)-2*odd(t,k))/den for k in OBS}
        motion[str(t)] = entry
    return dict(positive=plus,negative=minus,motion=motion,
        charge_error=max(abs(z["Q"]-4*a) for y in (plus,minus) for z in y.values()))


def trial(key):
    angle,law,L,kind,n = key.split("_")
    inputs = (float(angle),LOAD[law],int(L),int(n))
    if kind=="boost":
        return boost(*inputs)
    return gradient(*inputs,SLOPE[kind])


def summary():
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    flags,reports = [],{}
    for key,v in data.items():
        a,law,L,kind,n = key.split("_")
        if "lost" in v or v["charge_error"]>1.e-7:
            flags.append(key)
        elif kind=="boost" and (abs(v["analytic"]-v["inertia"])>1.e-6 or v["parity"]>1.e-9):
            flags.append(key+" boost")
        if a!="0.60" or kind=="boost":
            continue
        def get(angle,label):
            return data[f"{angle}_{law}_{L}_{label}_{n}"]
        x,y = get("0.60",kind),get("0.85",kind)
        left,right = get("0.60","boost"),get("0.85","boost")
        if any("lost" in w for w in (x,y,left,right)):
            continue
        row = dict(weight=left["weight"]-right["weight"],inertial=left["ratio"]-right["ratio"])
        for t in x["motion"]:
            u,v = x["motion"][t],y["motion"][t]
            diff = {tag:{k:u[tag][k]-v[tag][k] for k in OBS} for tag in ("shift","acc4","acc8")}
            diff["impulse"] = u["charge"]/left["inertia"]-v["charge"]/right["inertia"]
            row[t] = diff
        reports.setdefault(f"{law}_{L}_{kind}",{})[n] = row
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_scalar_inertia"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(tests=tests.testsRun,flags=flags,sources=SOURCES,inputs=inputs,rows=data,reports=reports)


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
