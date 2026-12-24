"""Direct spherical equilibria. Solve the same boundary problem in two coordinates."""
from math import atanh, exp, expm1, sqrt, tanh

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from .laws import pieces

GAMMAS = {"soft":1.5, "middle":5/3, "stiff":2.}
# log of central enthalpy per unit rest mass, dimensionless
BANDS = {"dilute":(.000004,.000008,.000016,.005,.01,.015),
         "light":(.02,.025,.03,.035,.04,.05),
         "medium":(.06,.08,.10,.12,.14,.16),
         "dense":(.18,.20,.24,.28,.32,.36)}


def solve(name,gamma,depth,method):
    """Match vacuum by shooting on the surface load. Density units are central."""
    if not (1.5<=gamma<=2 and 0<depth<=.36 and method in ("radius","enthalpy")):
        raise ValueError("outside the frozen polytrope grid")
    n,k = pieces(name)
    power = 1/(gamma-1)
    radial = method=="radius"
    eps = 2.e-8 if radial else 2.e-10
    tol = 2.e-10 if radial else 3.e-12
    central = expm1(depth)

    def integrate(surface):
        base = 2*n*atanh(surface/(2*n)) if n else surface

        def local(y):
            z = max(0.,y)*depth
            chi = base+z
            t = tanh(chi/(2*n)) if n else 0.
            u = 2*n*t if n else chi
            tension = (1-t*t)**k
            a = 1/(1-t*t)
            b = a*(1-k*t/n) if n else 1.
            density = (expm1(z)/central)**power
            # f h^3, in volume elements where 4 pi rho_c L^2 = depth.
            factor = exp(2*chi)*tension**3*density
            p = factor*expm1(z)/(power+1)
            e = factor+power*p
            return u,a,e,3*p,a*e+3*b*p

        uc,ac,ec,pc,dc = local(1.)
        x0 = sqrt(6*eps/(dc*ac))
        v0 = dc*x0**3/3
        start = (ec*x0**3/3,pc*x0**3/3,depth*dc*dc*x0**5/90,
                 v0*uc**2,uc*pc*x0**3/3)
        if radial:
            def zero(x,state):
                return state[0]
            zero.terminal=True
            zero.direction=-1

            def rhs(x,state):
                y,v = state[:2]
                u,a,e,p,d = local(y)
                xx = x*x
                return (-a*v/xx,xx*d,xx*e,xx*p,depth*v*v/(2*xx),u*u*xx*d,u*xx*p)

            sol = solve_ivp(rhs,(x0,25.),(1-eps,v0,*start),events=zero,
                            rtol=tol,atol=tol*.001,method="DOP853",max_step=.15)
            if not sol.success or not len(sol.t_events[0]):
                raise ArithmeticError(("surface not found",name,gamma,depth,surface,sol.message))
            x = float(sol.t[-1])
            _,v,*record = map(float,sol.y[:,-1])
        else:
            # z=1-y, X=x^2, j=v/x, dx/dz=x/(A j)
            def rhs(z,state):
                xx,j = state[:2]
                u,a,e,p,d = local(1-z)
                inv = 1/(a*j)
                dx = sqrt(xx)*inv
                vol = dx*xx
                return (2*xx*inv,(xx*d-j)*inv,e*vol,p*vol,
                        depth*j*j*dx/2,u*u*d*vol,u*p*vol)

            sol = solve_ivp(rhs,(eps,1.),(x0*x0,v0/x0,*start),
                            rtol=tol,atol=tol*.0001,method="DOP853",max_step=.03)
            if not sol.success:
                raise ArithmeticError(("enthalpy surface",sol.message))
            xx,j,*record = map(float,sol.y[:,-1])
            x = sqrt(xx)
            v = j*x
        return depth*v/x-surface,x,v,record,uc

    surface = brentq(lambda trial:integrate(trial)[0],0.,.85,xtol=3e-14)
    mismatch,x,v,values,uc = integrate(surface)
    e,p,inner,m,j = values
    field = inner+depth*v*v/(2*x)
    w = (field+e)/v
    moment = 1+(2*k*j-m)/(4*n*n*v) if n else 1.
    # Mass/length on one K=1 scale per polytrope, shared by every law.
    rho = (central/(power+1))**power
    length = sqrt(depth/(4*3.141592653589793*rho))
    return dict(depth=depth,surface=surface,center=uc,charge=depth*v*length,
                coordinate_radius=x*length,central_density=rho,
                work_ratio=w, moment_ratio=moment,excess_ppm=(1/w-1)*1e6,
                moment_error=w-moment,virial_error=(field-p)/v,boundary_error=mismatch,
                charge_mean_u2=m/v,stress_moment=j/v)


def run(name,gas,band,method):
    return dict(name=name,gas=gas,band=band,method=method,
                rows=[solve(name,GAMMAS[gas],value,method) for value in BANDS[band]])
