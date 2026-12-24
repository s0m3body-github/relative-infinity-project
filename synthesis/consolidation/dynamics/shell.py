"""Two variations of one fixed-count mass. Units are the background surface radius and c."""
from functools import lru_cache
import json
from math import exp, pi, sqrt
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal
from gravity.compact_binary.strong_fall.support.elastic import matter as eos
from .. import balance
from rip_queue.data import sha

SOURCE = Path(__file__).resolve().parents[1]/"profiles.json"
PROFILE = json.loads(SOURCE.read_text())["groups"]["1"]["profiles"]
GAS = balance.MATERIALS
MESH = ("uniform","outer")
LEVELS = ("160","320","640","1280")
LAWS = ("boost","bare","extra")
SHAPES = ("tilt","breathing","node","surface")


def anchors(gas,offset):
    stars = PROFILE[gas+"/"+offset]
    if not all(v["resolved"] for v in stars):
        raise ValueError("unresolved parent profile")
    return stars


def hashes():
    return {f.name:sha(f) for f in (SOURCE,Path(__file__),Path(eos.__file__),balance.INPUT)}


def response(q,law):
    return {"boost":1.0,"bare":q,"extra":1/q}[law]


def frame(compact,rate,v,law):
    k = response(1-compact,law)
    g = sqrt(1-compact+k*rate**2)
    gp,up = (g-v*rate)/sqrt(1-v*v),(rate-v*g)/sqrt(1-v*v)
    return gp**2-(1-compact)-k*up**2


def background(gas,star):
    # Scale m by radius, e and p by 4 pi G R^2 / c^4. Rebuild the entire
    # interior using the independently returned isotropic solve as boundary data.
    R = star["radius_m"]
    depth = star["depth"]
    delta,rho = eos.scale(gas)
    scale = 4*pi*eos.G*rho*(R/eos.C)**2
    strength = eos.MATERIALS[gas]
    def material(h):
        x = eos.momentum(gas,max(h,0.))
        e,p = eos.gas(gas,x)
        sound = (delta*x*x/(3*sqrt(1+x*x))+strength*x**3)*exp(-h)
        return x,scale*e,scale*p,sound
    _,ec,pc,_ = material(depth)
    def rhs(r,y):
        m,h = y
        _,e,p,_ = material(h*depth)
        return r*r*e,-(m/r**2+r*p)/((1-2*m/r)*depth)
    a = 1e-7
    sol = solve_ivp(rhs,(a,1.),(ec*a**3/3,1-.5*(ec/3+pc)*a*a/depth),
                    rtol=2e-12,atol=[depth*1e-15,1e-14],method="DOP853",
                    dense_output=True,max_step=.025)
    error = max(abs(sol.y[0,-1]*R/(star["mass"]*eos.SUN)-1),abs(sol.y[1,-1]))
    if not sol.success or error>2e-7:
        raise ArithmeticError(("mismatched equilibrium",gas,error))
    def fields(r):
        r = np.atleast_1d(r)
        m,h = sol.sol(np.maximum(r,a))
        m = np.where(r<a,ec*r**3/3,m)
        h = np.clip(depth*h,0.,depth)
        x,e,p,s = np.array([material(t) for t in h]).T
        q = 1-2*m/r
        f = star["surface_clock"]*np.exp(-h)
        g = (m/r**2+r*p)/q
        return m,x,e,p,s,q,f,g
    return dict(R=R,star=star,scale=scale,error=float(error),gas=gas,fields=fields)


def operators(bg,n,mesh):
    # Linear displacement elements for mass variations. The independent
    # reference interpolates r^2 xi/f in the cubic volume coordinate.
    u = np.linspace(0.,1.,n+1)
    if mesh=="outer":
        u = u*(1.4-.4*u)
    elif mesh!="uniform":
        raise ValueError(mesh)
    h = np.diff(u)
    a,b = u[:-1],u[1:]
    stiff = np.zeros((3,n))
    ref = np.zeros((3,n))
    mass = {k:np.zeros(n+1) for k in LAWS}
    mw = np.zeros(n+1)
    def addmass(d,j,left,right):
        d[:-1] += j*left
        d[1:] += j*right
    def add(k,j,left,right):
        k[0] += j*left**2
        k[1] += j*right**2
        k[2] += j*left*right
    def assemble(arr):
        diag = arr[1].copy()
        diag[:-1] += arr[0,1:]
        return diag,arr[2,1:].copy()
    pts,weights = np.polynomial.legendre.leggauss(4)
    for z,weight in zip(pts,weights):
        t = .5*(z+1)
        r = a+h*t
        dr = h*weight/2
        _,_,e,p,s,q,f,g = bg["fields"](r)
        w = e+p
        l = 1/np.sqrt(q)
        A = dr*f*l*r**2
        # The second derivative of the angular shell volume is kept explicit.
        left,right = 1-t,t
        div = 2/r-g
        add(stiff,A*w*s,div*left-1/h,div*right+1/h)
        add(stiff,-A*(w*(2*g/r+g*g)+2*p/r**2),left,right)
        cross = -A*4*p/(r*h)
        stiff[0] -= cross*left
        stiff[1] += cross*right
        stiff[2] += .5*cross*(left-right)
        for k in LAWS:
            addmass(mass[k],A*w*response(q,k)/(f*f*q),left,right)
        # Standard pulsation operator in zeta, separate interpolation and weights.
        dz = 3*r*r/(b**3-a**3)
        v = (r**3-a**3)/(b**3-a**3)
        base = dr*l*f**3*w/r**2
        add(ref,base*s,-dz,dz)
        add(ref,-base*(g*g+4*g/r-2*p/q),1-v,v)
        addmass(mw,dr*w*l**3*f/r**2,1-v,v)
    mid = .5*(a+b)
    _,_,_,_,s,q,f,g = bg["fields"](mid)
    return dict(n=n,mesh=mesh,u=u,mid=mid,dr=h,force=assemble(stiff),
                mass={k:v[1:] for k,v in mass.items()},ref=assemble(ref),
                mw=mw[1:],s=s,q=q,g=g,f=f,seconds=bg["R"]/eos.C)


def normalized(op,m):
    a,b = op
    if np.min(m)<=0:
        raise ArithmeticError("nonpositive inertia")
    return a/m,b/np.sqrt(m[:-1]*m[1:])


def modes(op,m):
    return eigh_tridiagonal(*normalized(op,m),select="i",select_range=(0,3),
                            eigvals_only=True,lapack_driver="stebz",tol=2e-12)


def spectrum(grid,law):
    y = modes(grid["force"],grid["mass"][law])
    ref = modes(grid["ref"],grid["mw"])
    error = abs(y-ref)/np.maximum(abs(ref),1e-12)
    speed = grid["s"]/response(grid["q"],law)
    return dict(square=y.tolist(),reference=ref.tolist(),diff=error.tolist(),
                signed_hz=(np.sign(y)*np.sqrt(abs(y))/(2*pi*grid["seconds"])).tolist(),
                sound2=float(max(speed)))


def shape(name,r):
    a,b,c = {"tilt":(1.,-.6,0.),"breathing":(1.,0.,0.),
             "node":(.55,-1.,0.),"surface":(0.,0.,1.)}[name]
    return r*(a+b*r*r+c*r**4),a+3*b*r*r+5*c*r**4


def perturb(bg,name,step,samples=512):
    # Directly reintegrate the nonlinear mass of three displaced states. No
    # linearized potential, eigenvalue or stellar pressure-work identity enters.
    # Uniform RK4 uses endpoint data apart from a negligible central ball.
    gas,scale = bg["gas"],bg["scale"]
    grid = np.linspace(1e-8,1.,2*samples+1)
    m,x,e,p,s,q,f,g = bg["fields"](grid)
    xi,dx = shape(name,grid)
    amp = (step,-step,0.)
    def rhs(i,d):
        r = grid[i]
        out = []
        for j,h in enumerate(amp):
            y = r+h*xi[i]
            J = (y/r)**2*(1+h*dx[i])
            vel = step*xi[i]/f[i] if j==2 else 0.
            S = 1-2*(m[i]+d[j])/y+vel**2
            moved = x[i]*(sqrt(S/q[i])/J)**(1/3)
            out.append(r*r*(J*scale*eos.gas(gas,moved)[0]-e[i]))
        return np.array(out)
    d = np.zeros(3)
    err = 0.
    dt = grid[2]-grid[0]
    target = -p*grid**2*xi
    for i in range(0,2*samples,2):
        a = rhs(i,d)
        b = rhs(i+1,d+a*(.5*dt))
        c = rhs(i+1,d+b*(.5*dt))
        w = rhs(i+2,d+c*dt)
        d += dt/6*(a+2*b+2*c+w)
        err = max(err,abs((d[0]-d[1])/(2*step)-target[i+2]))
    # Compare against a separately integrated quadratic form.
    from scipy.integrate import simpson
    L = grid**2*f/np.sqrt(q)
    div = dx+(2/grid-g)*xi
    curvature = (e+p)*(s*div*div-(2*g/grid+g*g)*xi**2)-p*(2*(xi/grid)**2+4*xi*dx/grid)
    elastic = simpson(L*curvature,x=grid)
    kinetic = simpson(L*(e+p)*(xi/f)**2/q,x=grid)
    strain = (d[0]+d[1])/step**2
    cost = 2*d[2]/step**2
    return dict(first_error=float(err/max(abs(target))),strain=float(strain),
                strain_error=float(abs(strain-elastic)/max(abs(elastic),1.e-14)),
                kinetic=float(cost),kinetic_error=float(abs(cost/kinetic-1)),
                kinetic_integral=float(kinetic),strain_integral=float(elastic))
