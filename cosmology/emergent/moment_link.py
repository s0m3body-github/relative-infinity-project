"""Independent fixed-charge frequency and force-profile derivatives."""
import json
import numpy as np
from scipy.integrate import solve_bvp, cumulative_trapezoid
from rip_queue.data import sha
from . import scheduled, carrier

ANGLES = dict(A=.60,B=.85,C=1.29877495384,X=.40,D=1.,F=1.15)
PROBES = ("uniform","curvature","32","64","128")


def bare(a):
    s = np.sin(a)
    B = (np.pi**2/3-a*a)/(8*s*s)
    return B,-B-a/(4*s*np.cos(a))


def weight(key,x):
    if key=="uniform":
        return np.ones_like(x)
    if key=="curvature":
        return x*x/2
    return np.cosh(x/int(key))


def solve(a,kind,H,tol,key="uniform",drive=0.,seed=None):
    mu,alpha = .25,0. if kind=="bare" else .0375
    power = 0 if kind=="omit" else 2
    def rhs(x,y,w):
        A,B,Q,h,p = y
        b = drive*weight(key,x)
        D,m = A*A+B*B,np.exp(b+h)
        return np.vstack((-B*(m+w[0]+D), A*(w[0]-m+D), D, p,
            mu**2*np.exp(power*b)*h+alpha*2*m*(A*A-B*B)))
    def bound(l,r,w):
        return np.array([l[1],l[2],l[4],r[1],r[2]-a,r[4]+mu*r[3]])
    if seed is None:
        x = np.arange(8*H+1)/8
        m = np.exp(-alpha/mu*np.sin(a))
        z = carrier.profile(x,a,m,1.)[0]
        h = -alpha/mu*np.sin(a)*np.exp(-mu*x)
        init = np.vstack((z.real,z.imag,cumulative_trapezoid(abs(z)**2,x,initial=0.),h,-mu*h))
        w = [m*np.cos(a)]
    else:
        x,init,w = seed.x,seed.y,seed.p
    s = solve_bvp(rhs,bound,x,init,p=w,tol=tol,max_nodes=40000)
    if not s.success or s.p[0]<=0:
        raise ArithmeticError(s.message)
    return s


def measure(s,kind):
    nodes,weights = np.polynomial.legendre.leggauss(7)
    d = np.diff(s.x)
    x = (s.x[:-1]+(nodes[:,None]+1)*d/2).ravel()
    W = (weights[:,None]*d).ravel()  # two halves
    A,B,Q,h,p = s.sol(x)
    w,D,m = s.p[0],A*A+B*B,np.exp(h)
    V,G = .25**2*h*h/.0375,p*p/.0375  # exactly zero when h is disabled
    E = W@(2*w*D+D*D+.5*(V+G))
    M = W@(2*(w*D+A*A*(w-m+D)+B*B*(m+w+D))+G)
    j = 2*m*(A*A-B*B)+(V if kind=="full" else 0.)
    return dict(E=E,M=M,Q=2*W@D,w=w,source={k:W@(weight(k,x)*j) for k in PROBES})


def trial(key):
    label,kind,mesh = key.split("_")
    H,tol,da,db = (80,4.e-9,6.e-4,2.e-5) if mesh=="coarse" else (112,2.e-10,3.e-4,1.e-5)
    a = ANGLES[label]
    z = solve(a,kind,H,tol)
    base = measure(z,kind)
    w = base["w"]
    out = {k:float(base[k]) for k in ("w","Q","M","E")}
    if kind=="bare":
        out["closed"] = list(map(float,bare(a)))
    for k in PROBES:
        out[k] = dict(ratio=float(base["source"][k]/base["M"]),steps=[])
    for factor in (1.,.5):
        h = factor*da
        minus,plus = [measure(solve(a+i*h,kind,H,tol,seed=z),kind) for i in (-1,1)]
        dE = plus["E"]-minus["E"]
        out["work_error"] = float(dE/(8*h)-w)
        for k in PROBES:
            e = db*factor
            f,g = [np.log(solve(a,kind,H,tol,k,i*e,z).p[0]) for i in (-1,1)]
            y = (g-f)/(2*e)
            pred = (plus["source"][k]-minus["source"][k])/dE
            out[k]["steps"].append([float(y),float(pred)])
    for k in PROBES:
        d = out[k]
        lo,hi = np.array(d["steps"])
        C,K = (4*hi-lo)/3
        d.update(clock=float(C),dEB=float(K),residual=float(C-K),
                 change=float(max(abs(hi-lo))))
    return out


def integrals(t,L):
    x,y = np.asarray(t)/384,(np.asarray(t)+2*L)/384
    return (384*(np.arctan(np.sinh(y))-np.arctan(np.sinh(x))),
            384*(np.sinh(y)-np.sinh(x)))


def windows():
    def read(name):
        return json.loads((scheduled.AREA/name).read_bytes())
    old = read("order_audit_results.json")["series"]
    fall = read("scale_release_results.json")["rows"]
    rise = {a["parameters"]["part"]:a["row"]["rise"] for a in read("potential_sign_inputs.json")}
    result = {}
    for pair in ("AB","XY"):
        for L in (48,96):
            tag = f"{pair}_{L}_off"
            ts = np.arange(0.,577.-2*L,16.)
            profiles = np.array(integrals(ts,L))
            ideal = profiles/profiles[:,0,None]
            def normalized(n):
                y = np.array([rise[tag+"_"+str(n)]["radar"],fall[f"{pair}_{L}_rolling_off_{n}"]["radar"]])
                return y/y[:,0,None]
            p,q = normalized(16),normalized(32)
            obs = (4*q-p)/3
            diff = obs-ideal
            check = [old[tag+"_"+name]["growth"]["value"] for name in ("rise","fall")]
            if not np.allclose(obs[:,-1]-1,check,rtol=0.,atol=2.e-12):
                raise ArithmeticError("historical protocol")
            result[tag] = dict(ideal=ideal[:,-1].tolist(),measured=obs[:,-1].tolist(),
                ideal_product=float(np.prod(ideal[:,-1])),product=float(np.prod(obs[:,-1])),
                product_residual=float(np.prod(obs[:,-1])-np.prod(ideal[:,-1])),
                mesh=float(np.max(abs(p-q))),max_error=float(np.max(abs(diff))),
                residuals=diff.tolist())
    return result


def reduce(rows,flags):
    panels,changes = {},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        if abs(v["M"]-v["E"])>1.e-6 or abs(v["Q"]-4*ANGLES[k[0]])>1.e-7:
            flags.append(k+" equilibrium")
        if max(abs(v[t]["residual"]) for t in PROBES)>2.e-6:
            flags.append(k+" derivative")
        if "closed" in v and max(abs(v["curvature"][f]-a) for f,a in zip(("ratio","clock"),v["closed"]))>1.e-6:
            flags.append(k+" profile")
        if k.endswith("_fine"):
            old = rows[k.replace("_fine","_coarse")]
            if "lost" not in old:
                changes[k] = max(abs(v[t][f]-old[t][f]) for f in ("ratio","clock","dEB") for t in PROBES)
    for kind in ("bare","full","omit"):
        for label in ("B","C"):
            a,b = (rows[f"{j}_{kind}_fine"] for j in ("A",label))
            if "lost" in a or "lost" in b:
                continue
            def gap(key,field):
                return b[key][field]-a[key][field]
            panels[kind+label] = dict(dK=gap("curvature","clock"),dB=gap("curvature","ratio"),
                leading64=gap("curvature","ratio")/64**2,finite64=gap("64","ratio"),
                finite_clock64=gap("64","clock"),uniform=gap("uniform","ratio"))
    return dict(pairs=panels,changes=changes,windows=windows())


if __name__=="__main__":
    scheduled.study("moment-link","moment_link",{k:sha(scheduled.AREA/k) for k in (
        "crossed_forecast.md","carrier.py","potential_sign_inputs.json","scale_release_results.json",
        "order_audit_results.json")},trial,reduce)
