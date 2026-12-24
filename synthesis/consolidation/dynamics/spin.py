"""A common equilibrium for frame dragging, orbit advance and spin power."""
from math import exp,pi,sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import newton
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.relativity.action import timing as clock
from . import transfer as t
from . import material as m

LAYERS = ("1024","4096","16384")
LAWS = ("stress","bare","unloaded")
MESH = ("depth","surface")
MASS = np.linspace(1.336,1.339,9)


def background(gas,H):
    # Independent areal integration including the usual rigid Hartle solution.
    # x is areal radius in central density units, d = x d(w)/dx.
    ec,pc,_ = gas.at(H)
    length = m.eos.C/sqrt(4*pi*m.eos.G*m.RHO*ec)
    z = 2.e-6
    x = z*sqrt(2*H/(1/3+pc/ec))
    w2 = .4*(1+pc/ec)
    y0 = (x,x**3/3,1+w2*x*x,2*w2*x*x)
    def rhs(z,values):
        x,mu,w,d = values
        e,p,_ = gas.at(H*(1-z*z))
        e,p = e/ec,p/ec
        q = 1-2*mu/x
        dx = 2*H*z*q/(mu/x**2+p*x)
        return dx,e*x*x*dx,d*dx/x,(-3*d+x*x*(e+p)*(d+4*w)/q)*dx/x
    stops = [1.]
    if H>gas.threshold:
        split = sqrt(1-gas.threshold/H)
        if split>z:
            stops.insert(0,split)
    solutions = []
    for stop in stops:
        sol = solve_ivp(rhs,(z,stop),y0,rtol=3e-12,atol=1.e-15,method="DOP853",
                        max_step=.025,dense_output=True)
        if not sol.success:
            raise ArithmeticError("missing rotating surface")
        z,y0 = stop,sol.y[:,-1]
        solutions.append(sol.sol)
    R,M,w,d = map(float,y0)
    factor = m.eos.C**2/m.eos.G*length**3/1e38
    def fields(z):
        query = np.maximum(2.e-6,z)
        if len(solutions)==1:
            return solutions[0](query)[:2]
        split = np.searchsorted(query,stops[0])
        pieces = [solution(x)[:2] for solution,x in zip(solutions,(query[:split],query[split:])) if x.size]
        return np.hstack(pieces)
    return dict(radius=R,mass=M*length/m.eos.SUN,km=R*length/1000,surface=sqrt(1-2*M/R),
                reference=factor*R**3*d/(6*w+2*d),factor=factor,fields=fields,gas=gas,H=H)


def interior(name,axis,target):
    gas = t.gas(name)
    root = t.find(gas,target,axis)
    if root is None:
        raise ArithmeticError("missing saved mass bracket")
    h = root["base"]["h"]
    z = newton(lambda u:background(gas,u)["mass"]-target,h,x1=h*1.00001,tol=5.e-12,maxiter=15)
    row = background(gas,z)
    row.update(old_radius_error=abs(root["km"]/row["km"]-1),orbit_mass_error=abs(row["mass"]/target-1))
    return row


def exchange(row,law,n,mesh="depth"):
    # Unit central relative rotation. The local flux fixes the next shell.
    u = np.linspace(0.,1.,2*n+1)
    if mesh=="surface":
        u = u*(1.55-.55*u)
    r,mass = row["fields"](u)
    mass[0] = 0.
    h = row["H"]*(1-u*u)
    f = row["surface"]*np.exp(-h)
    g = np.sqrt(1-2*mass/r)
    cell = slice(1,None,2)
    x = r[cell]
    dm = np.diff(mass[::2])
    if not np.all(dm>0):
        raise ArithmeticError("nonpositive layer")
    p = np.array([a[1]/a[0] for a in map(row["gas"].at,h[cell])])
    weight = (2/3)*x**2*dm/g[cell]
    if law!="bare":
        weight *= 1+p
    if law!="unloaded":
        weight /= f[cell]
    link = 2*(f[2::2]/g[2::2])*(x**-3-np.r_[x[1:]**-3,0.])
    # The last coefficient is the surface value and includes the vacuum exterior.
    omega,J,work = 1.,0.,0.
    for I,L in zip(weight,link,strict=True):
        J += I*omega
        work += I*omega*omega+L*J*J
        omega += L*J
    return dict(inertia=float(row["factor"]*J/omega),work=float(abs(work/(omega*J)-1)),
                shift=float(1-1/omega))


def archive():
    modules = [clock,clock.o,clock.radial,clock.transfer,clock.figure,clock.o.rotation]
    contour = Path(clock.__file__).with_name("contours.json")
    return dict(**t.archive(),timing_files={v.__name__:sha(Path(v.__file__)) for v in modules},
                contours=sha(contour),spin_solver=sha(Path(__file__)))


def run(name,axis,law,layers):
    n = int(layers)
    mesh = "depth" if axis=="count" else "surface"
    rows = []
    for target in MASS:
        source = interior(name,axis,float(target))
        r = exchange(source,law,n,mesh)
        rows.append(dict(r,**{k:source[k] for k in ("mass","km","reference","old_radius_error","orbit_mass_error")}))
    tab = np.polynomial.Chebyshev.fit(MASS[::2],[r["inertia"] for r in rows[::2]],4)
    error = float(max(abs(tab(MASS[1::2])-np.array([r["inertia"] for r in rows[1::2]]))))
    models = {}
    for branch in clock.MODELS:
        try:
            models[branch] = clock.model(tab,branch)
        except (ValueError,ArithmeticError) as e:
            models[branch] = dict(unresolved=str(e))
    return dict(inputs=archive(),parameters=dict(name=name,axis=axis,law=law,layers=layers),
                models=models,mesh=mesh,rows=rows,interpolation=error,
                mismatch=max(abs(r["inertia"]/r["reference"]-1) for r in rows))


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
