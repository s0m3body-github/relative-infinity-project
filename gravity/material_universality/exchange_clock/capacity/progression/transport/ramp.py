"""State-dependent Karski transport, continued motional phase and two inverse pulses."""
from functools import lru_cache
from itertools import product
import sys
import unittest

import numpy as np
from scipy.constants import hbar, k as boltzmann, atomic_mass
from scipy.linalg import expm

from rip_queue.science import evidence, verdict
from . import protocol
from .. import vibration as v

# Times in us, lengths in m, angular frequencies in radians per us.
MASS = 132.90545196*atomic_mass
WAVELENGTH = 865.9e-9
WAIST = 20.e-6
DEPTH = 80.e-6*boltzmann
OMEGA_RAD = np.sqrt(4*DEPTH/(MASS*WAIST**2))*1.e-6
F_DEPTH = np.sqrt(2*DEPTH/MASS)/WAVELENGTH*1.e-6
APPARATUS = {"walk":(18.5,2.,12.,.115), "paper_frequency":(18.5,2.,12.,.120),
             "depth":(18.5,2.,12.,float(F_DEPTH)), "paper_ramp":(19.,2.,12.5,.120)}
MODELS = ("phase","linear","smoothed","no_squeeze")
LAWS = (("off",0.),)+tuple(product(("spin","shared"),(.005,.02,.035,.05)))
BIASES = (0.,-.015,.015)
GRID = tuple(product(APPARATUS,MODELS,LAWS,BIASES))
PHASES = np.arange(32)*2*np.pi/32
LEVELS = ((12,64),(20,64),(20,128),(28,128))
BINS = ("1D","1E","1G",*v.t.s.PANELS,"long","short")


def spec(i):
    name,model,(law,load),bias = GRID[i]
    ramp,settle,pulse,frequency = APPARATUS[name]
    return dict(apparatus=name,model=model,law=law,load=load,bias=bias,
                ramp=ramp,settle=settle,pulse=pulse,frequency=frequency)


def path(u,s):
    # Fig 4.5a and eq 4.30b: the mixed potential lags the linear one at u<1/2.
    return u if not s else .5+np.arctan2(-4*np.cos(np.pi*u),3*np.sin(np.pi*u))/np.pi


def ramp_fraction(t,ramp,blur):
    if not blur:
        return np.clip(t/ramp,0.,1.)
    def primitive(x):
        return (np.maximum(x,0.)**2-np.maximum(x-ramp,0.)**2)/(2*ramp)
    return (primitive(t)-primitive(t-blur))/blur


def displacement(omega):
    return WAVELENGTH/4*np.sqrt(MASS*omega*1.e6/(2*hbar))


def rates(q,n):
    number = np.arange(n)
    spin = 1/(1+q["load"]*number) if q["law"]!="off" else np.ones(n)
    motional = spin if q["law"]=="shared" else np.ones(n)
    return spin,motional


def transport(q,n,parts):
    """Propagate in the instantaneous well basis. The radial label is conserved."""
    length,settle = q["ramp"],q["settle"]
    blur = settle if q["model"]=="smoothed" else 0.
    h = (length+blur)/parts
    grid = np.linspace(0,length+blur,parts+1)
    u = ramp_fraction(grid,length,blur)
    mid = ramp_fraction(grid[:-1]+.5*h,length,blur)
    omega = 2*np.pi*q["frequency"]
    number = np.arange(n)
    _,clock = rates(q,n)
    osc = (number+.5)*omega*clock
    b = np.diag(np.sqrt(np.arange(1,n)),1)
    shift = b.T-b
    squeeze = b.T@b.T-b@b
    operators = []
    for spin in (0,1):
        mixed = spin and q["model"]!="flat"
        def frequency(x):
            return (1-(7/16)*np.sin(np.pi*x)**2*mixed)**.25
        scale = frequency(mid)
        depth_scale = .5*(1+scale**2)
        depth_phase = DEPTH/hbar*1.e-6*(1-depth_scale)
        radial = float(h*OMEGA_RAD*np.sum(np.sqrt(depth_scale)-1))
        dx = np.diff(path(u,spin))*(1-2*spin)
        drift = -dx*displacement(omega*scale)
        strain = np.diff(np.log(frequency(u)))/4
        phases = h*(scale[:,None]*osc+depth_phase[:,None])
        if q["model"] in ("phase","flat"):
            op = np.diag(np.exp(1j*phases.sum(axis=0)))
        else:
            op = np.eye(n,dtype=complex)
            for x,z,p in zip(drift,strain,phases,strict=True):
                generator = x*shift+1j*np.diag(p)
                if q["model"]!="no_squeeze":
                    generator += z*squeeze
                op = expm(generator)@op
        op = np.exp(1j*(settle-blur)*osc)[:,None]*op
        if np.max(abs(op.conj().T@op-np.eye(n)))>2.e-10:
            raise ArithmeticError("non-unitary shift")
        operators.append(op)
    return np.array(operators),radial


def moments(depth,step,mean,offset):
    # r counts spin-1 shifts. Each of the two unbounded radial numbers is geometric.
    r = np.arange(depth+1)
    diff = r[:,None]-r[None,:]
    z = np.exp(1j*step*diff)
    return (np.exp(1j*offset[:,None,None]*diff)*z/(1+mean*(1-z))**2).reshape(len(offset),-1)


def read(y,matrix):
    # Contract over final motional states and the incoherent input columns.
    z = y.reshape(*y.shape[:2],-1)
    gram = z @ z.conj().swapaxes(1,2)
    return (matrix @ gram.reshape(len(z),-1).T).real


def run(q,n,parts):
    op,radial = transport(q,n,parts)
    spin,osc = rates(q,n)
    weights = (1.2/2.2)**np.arange(n)
    weights /= weights.sum()
    parity = (-1.)**np.arange(n)
    back = op*parity[:,None]*parity[None,:]
    a,b = (back[k]@op[k] for k in range(2))
    axial = abs(np.sum(weights*np.sum(b*a.conj(),axis=0)))
    z = np.exp(2j*radial)
    ramsey = axial*abs(z/(1+200*(1-z))**2)
    free = (2*(q["ramp"]+q["settle"])/196.)**2*np.expm1(2/3)
    info = dict(axial_levels=n,parts=parts,ground=[protocol.transitions(m,weights) for m in op],
                radial_phase=radial,ramsey_axial=float(axial),ramsey=float(ramsey),
                ramsey_static=float(ramsey/(1+free)**1.5),tail=float((1.2/2.2)**n))

    def initial(psi):
        return ((np.array(psi)/np.linalg.norm(psi))[:,None,None]*
                np.diag(np.sqrt(weights)))[None,None].astype(complex)

    def coin(y,scale):
        angle = scale*.75*np.pi*(1+q["bias"])*spin
        c,s = np.cos(angle)[:,None],np.sin(angle)[:,None]
        phase = np.exp(2j*np.pi*q["frequency"]*(np.arange(n)+.5)*osc*q["pulse"]*abs(scale))
        p,l = y[:,:,0],y[:,:,1]
        return np.stack((c*p+s*l,c*l-s*p),axis=2)*phase[:,None]

    def move(y,k):
        # On the half-site grid even and odd sites alternate. Retain only occupied parity.
        m = len(y)
        out = np.zeros((m+1,m+1,2,n,n),complex)
        for i in (0,1):
            j = int(k*(1-2*i)>0)
            out[j:j+m,i:i+m,i] = (op if k==1 else back)[i] @ y[:,:,i]
        return out

    @lru_cache(None)
    def kernel(depth):
        return moments(depth,radial,200.,PHASES)

    errors = []
    def stats(x):
        errors.append(float(np.max(abs(x.sum(axis=1)-1))))
        errors.append(float(max(0.,-x.min())))
        k = 2*np.arange(x.shape[1])-(x.shape[1]-1)
        return np.sqrt(np.maximum(0.,x@(k*k)-(x@k)**2))
    rows,widths = {},[]
    for name,total,psi in (("1D",24,(1,1j)),("1E",6,(0,1))):
        y = initial(psi)
        for i in range(total):
            y = move(coin(y,-1),(-1)**i)
            if i+1 in v.STEPS and name=="1D":
                widths.append(stats(read(y,kernel(i+1))))
            if i==5:
                rows[name] = read(y,kernel(6))
                if name=="1D":
                    turn = y
                    for key,vect in v.t.s.PANELS.items():
                        u,w = np.asarray(vect).conj()/np.linalg.norm(vect)
                        rows[key] = read(u*y[:,:,0]+w*y[:,:,1],kernel(6))
    for name,scale in zip(v.OUT,(1.,-1/3)):
        y = turn
        for i in reversed(range(6)):
            y = coin(move(y,-(-1)**i),scale)
        rows[name] = read(y,kernel(12))
        stats(rows[name])

    # The intentionally randomized walk has a short pulse, the reported long wait,
    # and complete dephasing at each pulse and shift as in the archived diagnostic.
    x = np.zeros((1,2,n))
    x[0] = .5*weights
    angle = .25*np.pi*(1+q["bias"])*spin
    c,s = np.cos(angle)**2,np.sin(angle)**2
    for i in range(24):
        p = x*c+x[:,::-1]*s
        x = np.zeros((len(p)+1,2,n))
        for k in range(2):
            j = int((i+k)%2==0)
            x[j:j+len(p),k] = p[:,k] @ (abs(op[k])**2).T
        values = np.tile(x.sum(axis=(1,2)),(len(PHASES),1))
        if i+1 in v.STEPS:
            widths.append(stats(values))
        if i==5:
            rows["1G"] = values
    info["norm"] = max(errors)
    if info["norm"]>2e-9:
        raise ArithmeticError("walk norm")
    return rows,np.array(widths).T,info

def assess(rows,widths):
    scores = []
    for j in range(len(PHASES)):
        z = {k:a[j] for k,a in rows.items()}
        s = v.summary(z,widths[j])
        c = protocol.compare(z["long"])
        scores.append(dict(centre=s[7],kept=s[11],centre_ok=bool(s[12]),
                           five_ok=bool(s[13]),missed=c["missed"],scores=s))
    return scores


def packet(i,resolutions=LEVELS):
    q = spec(i)
    reports = []
    for n,steps in resolutions:
        rows,w,info = run(q,n,steps)
        reports.append(dict(info=info,score=assess(rows,w),
                            widths=w.tolist(),panels={k:z.tolist() for k,z in rows.items()}))
    return dict(block=i,setting=q,reports=reports)


def differences(a,b):
    def maxgap(key):
        return float(np.max(abs(np.array(a["panels"][key])-b["panels"][key])))
    return dict(long=maxgap("long"),all_bins=max(map(maxgap,BINS)),
                widths=float(np.max(abs(np.array(a["widths"])-b["widths"]))),
                ramsey=abs(a["info"]["ramsey_static"]-b["info"]["ramsey_static"]))


def candidate(data,j):
    i = data["block"]
    z = data["reports"][-1]
    result = z["score"][j]
    observed = {key:v.t.OBS["4B" if key in v.OUT else key] for key in BINS}
    signed = {key:(z["panels"][key][j]-observed[key]).tolist() for key in BINS}
    lost = []
    for key in (*[k for k in BINS if k not in v.OUT],"long"):
        panel = "4B" if key=="long" else key
        for ix in np.flatnonzero(v.KEEP[panel] & (abs(np.array(signed[key]))>2*v.BAR[panel]+1e-13)):
            lost.append([panel,int(ix)-len(signed[key])//2])
    if len(lost)+result["kept"]!=21:
        raise ValueError("lost list disagrees")
    return dict(block=i,setting=data["setting"],phase=float(PHASES[j]),lost=lost,
                signed=signed,width_signed=(z["widths"][j]-v.t.WIDTH).tolist(),
                return_check=protocol.compare(z["panels"]["long"][j]),score=result,info=z["info"],
                resolution=[a["score"][j] for a in data["reports"]])


def reduce(packets,expected=None):
    todo = set(range(len(GRID)) if expected is None else expected)
    group = {}
    checks = []
    direct = []
    joint = []
    for params,files in packets:
        data = files["ramp.json"]
        i = int(params["block"])
        if i not in todo or data["block"]!=i or data["setting"]!=spec(i):
            raise ValueError("altered grid")
        todo.remove(i)
        reports = data["reports"]
        if [(a["info"]["axial_levels"],a["info"]["parts"]) for a in reports]!=list(LEVELS):
            raise ValueError("resolution missing")
        q = data["setting"]
        z = reports[-1]
        info = z["info"]
        gaps = [differences(a,b) for a,b in zip(reports,reports[1:])]
        checks.append(dict(block=i,gaps=gaps,nominal=z["score"][0],info=info))
        if q["bias"]==0 and q["law"]=="off" or (q["bias"]==0 and q["apparatus"]=="walk"):
            direct.append(candidate(data,0))
        family = "/".join(q[k] for k in ("apparatus","model","law"))
        if len(z["score"])!=len(PHASES):
            raise ValueError("missing phase")
        for j,s in enumerate(z["score"]):
            if s["kept"]==21 and s["centre_ok"]:
                joint.append([i,j,s["missed"],[a["score"][j]["kept"] for a in reports],
                              [a["score"][j]["centre_ok"] for a in reports]])
            for mode in ("nominal","forward"):
                if mode=="nominal" and (q["bias"]!=0 or j!=0):
                    continue
                group.setdefault(family+"/"+mode,[]).append((data,j,s))
    if todo or not checks:
        raise ValueError("missing packets")
    chosen = {}
    for family,choices in group.items():
        choices.sort(key=lambda t:(t[0]["block"],t[1]))
        rms = np.array([s["scores"][:2] for a,j,s in choices])
        # Normalize by the minima on forward data alone. No reversal in selection.
        floors = rms.min(axis=0)
        if np.any(floors<=0):
            raise ValueError("invalid calibration")
        penalty = (rms/floors).max(axis=1)
        ix = int(penalty.argmin())
        d,j,_ = choices[ix]
        chosen[family] = dict(count=len(choices),minimum=floors.tolist(),relative=float(penalty[ix]),
            ties=int(np.sum(penalty<=penalty[ix]+1e-12)),choice=candidate(d,j))
    return dict(chosen=chosen,direct=direct,joint=joint,checks=checks,
                reference=protocol.curves(),ramsey_reference=protocol.RAMSEY)


if __name__=="__main__":
    block = sys.argv[1]
    if block=="test":
        from . import test_ramp
        if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_ramp)).wasSuccessful():
            raise AssertionError("ramp tests")
        i = GRID.index(("walk","linear",("shared",.05),0.))
        small = packet(i)
        result = reduce([(dict(block=i),{"ramp.json":small})],[i])
        evidence("preview",result)
    elif block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("walk-ramp")
        evidence("ramp",dict(reduce(packets),inputs=hashes))
    else:
        evidence("ramp",packet(int(block)))
    verdict("diagnostic")
