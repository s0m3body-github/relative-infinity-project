"""Separate stationary dressing from the field induced by an incident perturbation."""
from types import SimpleNamespace
import numpy as np
from scipy.linalg import lu_factor,lu_solve
from rip_queue.data import sha
from . import scheduled, moment_response as m

MU = m.p.c.OMEGA/m.p.c.SPEED


def kernel(g,gamma,opened):
    l = np.cosh(gamma*g.x)
    if opened:
        r = np.exp(-gamma*(g.H-g.x))
        denom = gamma*np.exp(gamma*g.H)
    else:
        r = np.cosh(gamma*(g.H-g.x))
        denom = gamma*np.sinh(gamma*g.H)
    return -g.mu**2/denom*(r[:,None]*g.I*l+l[:,None]*(g.W-g.I)*r)


def grid(H,order,d,symmetric):
    g = m.p.Grid(2*H,order)
    if symmetric:
        scale = np.log1p(H/4)/2
        g.I *= H/2/((4+g.x)*scale)
        g.W = g.I[-1]
        g.x = H/2*(1-np.cos(np.pi*np.arange(g.n)/order))
    g.mu = MU/d
    g.green = kernel(g,g.mu,False)
    return g


def strength(level,d):
    a = m.m.INFERRED
    return dict(none=0.,weak=a,old=.5,central=a*d,source=a*d*d)[level]


def drive(g,s,j,nu):
    P,H,R,c = m.system(g,s,j)
    Y = lu_solve(lu_factor(P-nu**2*H),R)
    return (c*Y[2*g.n],Y[-1],4*(s.A[j,:,None]*Y[:g.n]-s.B[j,:,None]*Y[g.n:2*g.n]))


def report(g,k,nu,load,F,G,free,bound,apart,centre):
    P = np.arange(g.n)
    if apart:
        P = P[::-1]
    slope = bound[1][0][P]-bound[0][0]
    bare = float((free[1][0][P]-free[0][0])@F)
    dressed = float(slope@F)
    Y = bound[0][2]+bound[1][2][P,:][:,P]
    op = g.eye-load*G@Y
    h = lu_solve(lu_factor(op),F)
    diff = slope@h
    return dict(k=k,nu=nu,load=load,centre=centre,bare=bare,incident=dressed,
        dressing=dressed-bare,feedback=float(diff.real)-dressed,full=float(diff.real),
        imag=float(diff.imag),amplitude=float(abs(diff)),residual=float(np.max(abs(op@h-F))),
        gauge=max(float(abs(bound[0][1]@h)),float(abs(bound[1][1]@h[P]))))


def open_case(pair,level,d,ratio,order):
    g = grid(192*d,order,d,False)
    load = strength(level,d)
    f,k0 = m.on_shell(ratio)
    nu,k = f/d,k0/d
    with np.errstate(over="ignore"):
        s = g.solve(m.PAIRS[pair],load)
        ref = g.solve(m.PAIRS[pair],0.)
    bound = [drive(g,s,j,nu) for j in (0,1)]
    free = [drive(g,ref,j,nu) for j in (0,1)]
    return report(g,k,nu,load,np.cos(k*g.x),kernel(g,-1j*k,True),free,bound,False,
                  [float(s.h[0])]*2)


def equilibrium(g,angles,load,apart):
    P = np.arange(g.n)
    if apart:
        P = P[::-1]
    field = np.zeros(g.n)
    starts = [None,None]
    for _ in range(60):
        b = []
        source = np.zeros(g.n)
        for j,a in enumerate(angles):
            view = field if j==0 else field[P]
            item = g.solve((a,),0.,offset=view,seed=starts[j])
            starts[j] = item.y
            rho = 2*(item.A[0]**2-item.B[0]**2)
            source += rho if j==0 else rho[P]
            b.append(SimpleNamespace(A=item.A,B=item.B,w=item.w,h=view))
        updated = load*(g.green@source)
        if max(abs(updated-field))<2.e-14:
            return b
        field = updated
    raise ArithmeticError("static scalar iteration")


def closed_case(pair,level,H,mode,order):
    g = grid(H,order,1,True)
    angles = m.PAIRS[pair]
    load = strength(level,1)
    k,nu = (np.pi/48,.01) if mode else (0.,0.)
    G = kernel(g,np.sqrt(g.mu**2-2*nu**2),False)
    ref = equilibrium(g,angles,0.,False)
    free = [drive(g,r,0,nu) for r in ref]
    out = {}
    for key in ("together","apart"):
        apart = key=="apart"
        z = equilibrium(g,angles,load,apart)
        bound = [drive(g,r,0,nu) for r in z]
        out[key] = report(g,k,nu,load,np.cos(k*g.x),G,free,bound,apart,[float(r.h[0]) for r in z])
    out["shift"] = out["apart"]["full"]-out["together"]["full"]
    return out


def trial(key):
    mode,pair,level,u,v = key.split("_")
    def run(order):
        if mode=="open":
            return open_case(pair,level,int(u),float(v),order)
        return closed_case(pair,level,int(u),int(v),order)
    n = 160 if mode=="open" else 208
    return dict(coarse=run(n),fine=run(n+64))


def reduce(rows,flags):
    out,spacing = {},{}
    for key,data in rows.items():
        if "lost" in data:
            continue
        mode,pair,level,u,v = key.split("_")
        a,b = data["coarse"],data["fine"]
        def compare(p,q):
            if max(q["gauge"],q["residual"])>1.e-8:
                flags.append(key+" gauge or residual")
            return dict(**q,change=float(np.hypot(p["full"]-q["full"],p["imag"]-q["imag"])))
        label = f"{pair}_{level}_{v}"
        if mode=="open":
            out.setdefault(label,{})[u] = compare(a,b)
        else:
            spacing.setdefault(label,{})[u] = dict(together=compare(a["together"],b["together"]),
                apart=compare(a["apart"],b["apart"]),shift=b["shift"],change=abs(a["shift"]-b["shift"]))
    for label,table in out.items():
        for d,row in table.items():
            parent = str(int(d)//2)
            if parent not in table and parent=="1" and any(w in label for w in ("central","source")):
                ref = out[label.replace("central","weak").replace("source","weak")].get(parent)
            else:
                ref = table.get(parent)
            if ref and row["amplitude"]>4*max(row["change"],1.e-13):
                row["suppression"] = ref["amplitude"]/row["amplitude"]
    return dict(incident=out,spacing=spacing)


if __name__=="__main__":
    scheduled.study("clock-gap","clock_gap",{**m.f.SOURCES,**{k:sha(scheduled.AREA/k) for k in (
        "extended_forecast.md","moment_response.py","scalar_speed.py")}},trial,reduce)
