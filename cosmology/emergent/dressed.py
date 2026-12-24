"""Stationary reciprocal preparations at fixed individual amount and external offset."""
import json
from math import sin,cos
import sys
import unittest
import numpy as np
from scipy.integrate import solve_bvp
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import universal as u, carrier as c

NAME = "recurring-cosmos-dressed-run"
RECIPE = u.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**u.SOURCES, "dressed_grid":sha(RECIPE),
           **{k:sha(u.HERE/k) for k in ("dressed.md","dressed.py","test_dressed.py","force_results.json")}}
SHAPES = {"first":(.60,),"second":(.85,),"both":(.60,.85)}
RADII = (8,16,24)


def prepare(angles,eta,load,length,n,b=0.,tol=1.e-9):
    half = length//2
    x = np.arange(8*half+1)/8
    alpha = np.asarray(angles)
    m,g = 1.+b,1.+eta*b
    kap = load*c.OMEGA**2
    guess = [np.zeros_like(x),np.zeros_like(x)]
    for a in angles:
        v = c.profile(x,a,m,g)[0]
        guess.extend([v.real,v.imag,2*a*np.tanh(m*np.sin(a*g)*x)])

    def equation(x,y,w):
        h,p = y[:2]
        mass,strength = m+h,g+eta*h
        drive = c.OMEGA**2*h
        dy = np.empty_like(y)
        for i,rate in enumerate(w):
            j = 2+3*i
            A,B = y[j:j+2]
            D = A*A+B*B
            dy[j] = -(mass+strength*D+rate)*B
            dy[j+1] = (rate+strength*D-mass)*A
            dy[j+2] = 2*D
            drive += kap*(2*(A*A-B*B)-eta*D*D)
        dy[0],dy[1] = p,drive/c.SPEED**2
        return dy

    def boundary(left,right,w):
        return np.r_[left[1],right[1],left[3::3],right[3::3],left[4::3],right[4::3]-2*alpha]

    result = solve_bvp(equation,boundary,x,np.array(guess),p=m*np.cos(alpha*g),
                       tol=tol,max_nodes=24000)
    if not result.success:
        raise ArithmeticError(result.message)
    pts = np.arange(-half*n,half*n)/n
    data = result.sol(abs(pts))
    z = np.zeros((2,2,len(pts)),complex)
    for i in range(len(angles)):
        a,beta = data[2+3*i:4+3*i]
        z[i,0] = a+1j*np.sign(pts)*beta
        z[i,1] = z[i,0].conj()
    state = c.State(n,kap,eta,pts,z,data[0]+b,np.zeros_like(pts))
    if (np.min(result.p)<=0 or np.min(1+state.phi)<=0
            or np.min(1+eta*state.phi)<=0):
        raise ArithmeticError("nonpositive branch")
    return state,result.p,float(np.max(result.rms_residuals))


def source(s):
    v,w = s.z[:,0],s.z[:,1]
    return np.sum(2*(v.conj()*w).real-s.eta*abs(v*w)**2,axis=0)


def initial_error(s,angles):
    return float(np.max(abs(c.charge(s)[:len(angles)]-4*np.array(angles))))


def background(s,b):
    # The applied offset enters the matter coefficients only.
    mass = c.energy(s)[0]
    h = s.phi-b
    field = 0. if not s.kappa else float(np.sum(
        (c.OMEGA*h)**2+(c.SPEED*c.motion.derivative(h,1./s.n))**2)/(2*s.n*s.kappa))
    return mass,field


def static(angles,eta,load,length,step,tol):
    rows = []
    for b in (-step,0.,step):
        s,w,err = prepare(angles,eta,load,length,96,b,tol)
        m,e = background(s,b)
        rows.append(dict(b=b,omega=w.tolist(),E=m+e,field=e,source=float(source(s).sum()/s.n),
                         centre=float(s.phi[len(s.x)//2]),charge=initial_error(s,angles),residual=err))
    lo,mid,hi = rows
    clock = (np.log(hi["omega"])-np.log(lo["omega"]))/(2*step)
    diff = (hi["E"]-lo["E"])/(2*step)
    return dict(rows=rows,weight=diff/mid["E"],clock=clock.tolist(),
                ratio=float(clock[1]-clock[0]) if len(clock)==2 else None,
                identity=diff-mid["source"],charge=max(row["charge"] for row in rows))


def window(x,n,r):
    a,b = len(x)//2-r*n,len(x)//2+r*n
    return float((x[a+1:b].sum()+.5*(x[a]+x[b]))/n)


def quiet(s,omega):
    z0 = s.z.copy()
    signal = []
    first = len(s.x)//2
    for i in range(97):
        if i:
            c.advance(s,s.n//4)
        signal.append(s.z[:len(omega),:,first].sum(axis=1))
    phase = -np.unwrap(np.angle(signal),axis=0)
    if np.min(np.diff(phase,axis=0))<=0. or np.min(abs(np.asarray(signal)))<1.e-6:
        raise ArithmeticError("quiet clock lost")
    final = np.exp(1j*24*omega[:,None,None])*s.z[:len(omega)]
    return dict(phase_error=((phase[-1]-phase[0])/24-omega).tolist(),
                shape_error=float(np.max(abs(final-z0[:len(omega)]))))


def response(s,slope):
    n = s.n
    m0,field0 = background(s,0.)
    f = slope*np.sign(s.x)*np.maximum(0.,np.minimum(abs(s.x),64.-abs(s.x)))
    wave = c.State(n,0.,s.eta,s.x,np.zeros_like(s.z),f,np.zeros_like(f))
    s.phi = s.phi+f
    start = u.moments(s)
    terms = []
    def grad(arr):
        return c.motion.derivative(arr,1./n)
    for i in range(97):
        if i:
            for case in (s,wave):
                c.advance(case,n//4)
        src = source(s)
        h,p = s.phi-wave.phi,s.pi-wave.pi
        g = grad(h)
        mom = -p*g/s.kappa
        force = -src*g
        stress = (p*p+(c.SPEED*g)**2-(c.OMEGA*h)**2)/(2*s.kappa)
        row = dict(incident=float(-(src*grad(wave.phi)).sum()/n),
                   reaction=float(force.sum()/n),full=float(mom.sum()/n))
        k = len(g)//2
        for radius in RADII:
            j = str(radius)
            row["field"+j] = window(mom,n,radius)
            row["exterior"+j] = row["reaction"]-window(force,n,radius)
            row["stress"+j] = float(stress[k+n*radius]-stress[k-n*radius])
        terms.append(row)
    end = u.moments(s)
    def integral(k,stride=1):
        return u.integral([row[k] for row in terms[::stride]],.25*stride)
    dp = end["P"]-start["P"]
    gain = dp+terms[-1]["full"]
    out = dict(matter=dp/m0,retained=dp/(m0+field0),combined=gain/(m0+field0),
               incident=integral("incident")/(m0+field0),
               closure=(gain-integral("incident"))/(m0+field0),
               X=end["X"]-start["X"],amount=end["amount"]-start["amount"])
    for radius in RADII:
        j = str(radius)
        inside = dp+terms[-1]["field"+j]
        outward = integral("stress"+j)
        outside = integral("exterior"+j)
        norm = m0+field0
        out["inside"+j] = inside/norm
        out["outward"+j] = outward/norm
        out["exterior"+j] = outside/norm
        out["error"+j] = (inside+outward-outside-integral("incident"))/norm
        out["sampling"+j] = (outward-integral("stress"+j,2))/norm
    return out


def trial(key):
    shape,law,level,L,label,res = key.split("_")
    angles,eta,load,length = SHAPES[shape],u.ETAS[law],float(level),int(L)
    if res=="static":
        step,tol = (.001,1.e-9) if label=="fine" else (.002,1.e-7)
        return static(angles,eta,load,length,step,tol)
    s,w,err = prepare(angles,eta,load,length,int(res))
    result = dict(omega=w.tolist(),residual=err,charge=initial_error(s,angles))
    if label=="quiet":
        result.update(quiet(s,w))
    else:
        slope = u.SLOPES[label]
        runs = []
        for sign in (1,-1):
            body = c.State(s.n,s.kappa,eta,s.x,s.z.copy(),s.phi.copy(),s.pi.copy())
            runs.append(response(body,sign*slope))
            result["charge"] = max(result["charge"],initial_error(body,angles))
        t = 24
        shift = (1-cos(c.OMEGA*t))/c.OMEGA**2
        pulse = sin(c.OMEGA*t)/c.OMEGA
        result.update(plus=runs[0],minus=runs[1],normalized={
            k:(runs[1][k]-runs[0][k])/(2*slope*(shift if k in ("X","amount") else pulse)) for k in runs[0]})
    return result


def summary():
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    old = json.loads((u.HERE/"force_results.json").read_bytes())
    if old["sources"]!=u.SOURCES:
        raise ValueError("unmatched controls")
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    flags,contrasts,statics = [],{},{}
    for key,row in data.items():
        if "lost" in row or row["charge"]>1.e-6 or abs(row.get("identity",0.))>1.e-4:
            flags.append(key)
        shape,law,level,L,label,res = key.split("_")
        if shape!="first":
            continue
        tag = "_".join((law,level,L))
        if res=="static":
            x,y,z = [data[f"{a}_{tag}_{label}_static"] for a in SHAPES]
            if any("lost" in a for a in (x,y,z)):
                continue
            statics[tag+"_"+label] = dict(weight=x["weight"]-y["weight"],
                independent=y["clock"][0]-x["clock"][0],colocated=z["ratio"])
        elif res=="96" and label!="quiet":
            prefix = tag+"_"+label
            levels = {}
            for n in c.MESH:
                a,b = [data[f"{s}_{prefix}_{n}"] for s in ("first","second")]
                if "lost" in a or "lost" in b:
                    break
                x,y = a["normalized"],b["normalized"]
                levels[str(n)] = {k:x[k]-y[k] for k in x}
            if len(levels)==3:
                levels["change"] = {k:abs(v-levels["48"][k]) for k,v in levels["96"].items()}
                if level=="0.5" and L=="128":
                    levels["original"] = old["contrasts"][f"{law}_live_{label}"]["fine"]
                contrasts[prefix] = levels
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_dressed"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(tests=tests.testsRun,flags=flags,sources=SOURCES,inputs=inputs,rows=data,
                static=statics,contrasts=contrasts)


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
