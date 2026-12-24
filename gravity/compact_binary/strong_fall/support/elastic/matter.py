"""A filled momentum sphere, optional local pair energy and a matched exterior."""
from math import asinh,exp,expm1,log10,log1p,pi,sqrt,tanh,atanh
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from .. import laws

C=299792458.
G=6.67430e-11
HBAR=6.62607015e-34/(2*pi)
NEUTRON=1.67492750e-27
ELECTRON=9.10938371e-31
HELIUM=2*1.66053907e-27   # rest mass per electron, including its rest energy
SUN=1.3271244e20/C**2
AXES=("radius","enthalpy")
MATERIALS={"free":0.,"rep025":.25,"rep1":1.,"rep2":2.,"rep4":4.,"rep8":8.,"rep16":16.,"helium":0.}
MODELS=("once1","fixed64","once64",*laws.RINGS,"every64","limit","tov")
MASSES={"neutron":(1.4378,.0013),"helium":(.19751,.00015)}
GRAVITY=(5.82,.05)


def scale(material):
    m,b=(ELECTRON,HELIUM) if material=="helium" else (NEUTRON,NEUTRON)
    return m/b,b*(m*C/HBAR)**3/(3*pi*pi)


def depth(material,x):
    delta,_=scale(material)
    return log1p(delta*x*x/(sqrt(1+x*x)+1)+MATERIALS[material]*x**3)


def momentum(material,d):
    if d<=0:
        return 0.
    h=expm1(d)
    delta,_=scale(material)
    a=h/delta
    v=sqrt(a*(2+a))
    rep=MATERIALS[material]
    if rep==0.:
        return v
    v=min(v,(h/rep)**(1/3))
    # Convex chemical potential. Start above the positive root.
    for _ in range(16):
        w=sqrt(1+v*v)
        step=(delta*v*v/(1+w)+rep*v**3-h)/(delta*v/w+3*rep*v*v)
        v-=step
        if abs(step)<3.e-15*v:
            return v
    raise ArithmeticError("density inversion")


def gas(material,x):
    """Dimensionless mass energy density and pressure. x is p_F / mc."""
    delta,_=scale(material)
    w=sqrt(1+x*x)
    if x<.10:
        # Integral of t^4/sqrt(1+t^2). Avoid subtracting equal leading terms.
        coefficient=1.
        total=.2
        for j in range(1,9):
            coefficient*=-(2*j-1)*x*x/(2*j)
            total+=coefficient/(5+2*j)
        kinetic=total*x**5
    else:
        kinetic=(x*w*(2*x*x-3)+3*asinh(x))/8
    n=x**3
    pair=.5*MATERIALS[material]*n*n
    pressure=delta*kinetic+pair
    energy=n*(1+delta*x*x/(w+1))-delta*kinetic+pair
    return energy,pressure


def solve(law,material,xcenter,axis):
    """Central momentum as initial data. Shoot to the isolated scalar boundary."""
    if axis not in AXES or law not in MODELS or xcenter<=0:
        raise ValueError("outside declared family")
    gr=law=="tov"
    n,k=(0,0) if gr else laws.pieces(law)
    radial=axis=="radius"
    eps=2.e-8 if radial else 2.e-10
    tol=3.e-10 if radial else 4.e-12
    D=depth(material,xcenter)
    scale_e=gas(material,xcenter)[0]
    length=C*sqrt(D/(4*pi*G*scale(material)[1]*scale_e))

    def integrate(surface):
        base=(2*n*atanh(surface/(2*n))) if n else surface
        def local(y):
            z=D*max(y,0.)
            e,p=gas(material,momentum(material,z))
            if gr:
                return 0.,1.,e/scale_e,p/scale_e,e/scale_e,1.
            chi=base+z
            t=tanh(chi/(2*n)) if n else 0.
            u=2*n*t if n else chi
            T=(1-t*t)**k
            a=1/(1-t*t)
            b=a*(1-k*t/n) if n else 1.
            volume=exp(2*chi)*T**3/scale_e
            e*=volume
            p*=volume
            return u,a,e,p,a*e+3*b*p,exp(4*chi)*T*T

        uc,ac,ec,pc,dc,wc=local(1.)
        central=dc/3+pc if gr else ac*dc/3
        r0=sqrt(2*eps/central)
        v0=dc*r0**3/3
        field0=D*dc**2*r0**5/90
        initial=(ec*r0**3/3,pc*r0**3,field0,uc*uc*v0,uc*pc*r0**3,
                 wc*(ec+pc)*r0**3/3,wc*field0)
        def coefficients(r,v,y):
            u,a,e,p,d,w=local(y)
            rr=r*r
            if gr:
                gradient=(v+rr*r*p)/(rr*(1-2*D*v/r))
            else:
                gradient=a*v/rr
            F=D*v*v/(2*rr)
            return gradient,rr*d,(rr*e,rr*3*p,F,u*u*rr*d,3*u*rr*p,w*rr*(e+p),w*F)

        if radial:
            def edge(r,y):
                return y[0]
            edge.terminal=True
            edge.direction=-1
            def ode(r,state):
                gradient,source,terms=coefficients(r,state[1],state[0])
                return (-gradient,source,*terms)
            sol=solve_ivp(ode,(r0,200.),(1-eps,v0,*initial),method="DOP853",
                          rtol=tol,atol=tol*.0001,max_step=.14,events=edge)
            if not sol.success or not len(sol.t_events[0]):
                raise ArithmeticError(("missing surface",law,material,xcenter,surface))
            r=float(sol.t[-1])
            _,v,*record=map(float,sol.y[:,-1])
        else:
            def ode(z,state):
                rr,j=state[:2]
                r=sqrt(rr)
                gradient,source,terms=coefficients(r,j*r,1-z)
                dr=1/gradient
                return (2*r*dr,(source-j)*dr/r,*(t*dr for t in terms))
            sol=solve_ivp(ode,(eps,1.),(r0*r0,v0/r0,*initial),method="DOP853",
                          rtol=tol,atol=tol*.0001,max_step=.025)
            if not sol.success:
                raise ArithmeticError(("enthalpy surface",law,material,xcenter,sol.message))
            rr,j,*record=map(float,sol.y[:,-1])
            r=sqrt(rr)
            v=j*r
        return D*v/r-surface,r,v,record,uc

    if gr:
        surface=0.
    else:
        # No equilibrium with negative surface load is used.
        surface=brentq(lambda trial:integrate(trial)[0],0.,.86,xtol=2.e-14)
    mismatch,r,v,terms,uc=integrate(surface)
    mass_length=D*v*length
    coord=r*length
    if gr:
        surface=mass_length/coord
        h=1.
        f=sqrt(1-2*surface)
        grav=C*C*surface/(coord*f)
    else:
        f,h,a,_=laws.field(law,surface)
        grav=C*C*surface*a/(coord*h)
    row=dict(x=xcenter,depth=D,mass=mass_length/SUN,radius_m=h*coord,
             optical_logg=log10(100*grav),surface=surface,
             spin_fraction=2*pi*coord*h/(.00273258863244*f*C))
    if gr:
        return dict(row,closed=1.,moment=1.,work=1.)
    e,p,inner,m,j,adv_m,adv_inner=terms
    outer=D*v*v/(2*r)
    field=inner+outer
    def exterior(u):
        fc,hc,*_=laws.field(law,u)
        return (hc/fc)**2
    adv_outer=v*.5*quad(exterior,0,surface,epsabs=1e-14)[0]
    return dict(row,center=uc,exterior=outer/v,interior=inner/v,work=(e+field)/v,
        moment=1+(2*k*j-m)/(4*n*n*v) if n else 1.,
        material_inertia=(e+p/3)/v,field_inertia=2*field/(3*v),
        closed=(e+p/3+2*field/3)/v,stationary=(adv_m+2*(adv_inner+adv_outer)/3)/v,
        pressure=p/v,energy=e/v,virial_error=(field-p)/v,boundary_error=mismatch,
        moment_error=(e+field)/v-(1+(2*k*j-m)/(4*n*n*v) if n else 1.))
