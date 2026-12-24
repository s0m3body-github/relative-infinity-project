"""Static spherical stationarity in mean and difference variables. No evolution of the constraint."""
from math import exp, log, log10, pi, sqrt, tanh, isfinite
import json
from pathlib import Path
import sys
from scipy.integrate import solve_ivp
from scipy.optimize import root, brentq
from gravity.compact_binary.strong_fall.support.elastic import matter
from rip_queue.data import sha
from rip_queue.science import evidence, verdict

HERE = Path(__file__).parent
INPUT = HERE/"anchors.json"
DATA = json.loads(INPUT.read_text())
KAPPA = ("0","1","-1","0.5","0.99","0.999","1.001","1.01","1.5")
MATERIALS = ("rep4","rep8","rep16","rep2","rep1","helium")
METHODS = ("radial","fine")
OFFSETS = ("0","-1","1")


def defect(k,moment,q):
    return (k-1)*moment/q


def fall(star,companion):
    return 1.e6*(companion["inertia"]/star["inertia"]-1.)


def profile(k,gas,depth,base,method):
    # Set C(0)=1 and renormalize both fields, radius and mass together at infinity.
    if not (0<depth<2 and -.1<base<5 and method in METHODS):
        raise ValueError("outside profile domain")
    x = matter.momentum(gas,depth)
    e0 = matter.gas(gas,x)[0]
    length = matter.C*sqrt(depth/(4*pi*matter.G*matter.scale(gas)[1]*e0))
    dc = tanh(depth*(1+base)/2)
    # c,d denote (C-1)/depth and D/depth. q,v are the two enclosed integrals.
    def terms(y,c,d):
        C,D = 1+depth*c,depth*d
        psi,chi = C+D,C-D
        if min(psi,chi)<=0:
            raise ValueError("nonpositive clock")
        e,p = matter.gas(gas,matter.momentum(gas,depth*max(0.,y)))
        a,b = psi**5*e/e0,chi*psi**4*(e+6*p)/e0
        return C,D,(a+b)/2,(a-b)/2,chi*a,3*chi*psi**5*p/e0
    _,_,A,B,E,S = terms(1.,0.,dc/depth)
    gradient = (A-k*dc*B)/(3*(1-dc*dc))
    radial = method=="radial"
    tol = 2.e-10 if radial else 2.e-12
    eps = 2.e-8 if radial else 2.e-10
    start = sqrt(2*eps/gradient)
    vol = start**3/3
    w0 = (-k*B*start**2/12,dc/depth-A*start**2/12,A*vol,B*vol,
          E*vol,S*vol,depth*(A*A-k*B*B)*start**5/90,dc*B*vol)

    def gradients(r,y,c,d,q,v,*unused):
        C,D,a,b,e,s = terms(y,c,d)
        rr = r*r
        g = (C*q-k*D*v)/(rr*(C*C-D*D))
        return g,(-k*v/(2*rr),-q/(2*rr),rr*a,rr*b,rr*e,rr*s,
                  depth*(q*q-k*v*v)/(2*rr),rr*D*b)

    if radial:
        def edge(r,w):
            return w[0]
        edge.terminal = True
        edge.direction = -1
        def rhs(r,w):
            g,values = gradients(r,*w)
            return (-g,*values)
        sol = solve_ivp(rhs,(start,160.),(1-eps,*w0),method="DOP853",events=edge,
                        rtol=tol,atol=tol*1.e-4,max_step=.11)
        if not sol.success or not len(sol.t_events[0]):
            raise ArithmeticError("missing radial boundary")
        r = float(sol.t[-1])
    else:
        # Near the centre the enthalpy deficit is quadratic in r. Use its square root
        # as coordinate so the leading radius and enclosed flux go as z and z^3.
        def rhs(z,w):
            g,values = gradients(w[0],1.-z*z,*w[1:])
            if g<=0:
                raise ArithmeticError("nonmonotone enthalpy")
            dr = 2*z/g
            return (dr,*(u*dr for u in values))
        sol = solve_ivp(rhs,(sqrt(eps),1.),(start,*w0),method="DOP853",
                        first_step=sqrt(eps)*.1,rtol=tol,atol=tol*1.e-4,max_step=.032)
        if not sol.success:
            raise ArithmeticError("missing enthalpy boundary")
        r = float(sol.y[0,-1])
    c,d,q,v,e,s,inside,moment = (float(y) for y in sol.y[1:,-1])
    C,D = 1+depth*c,depth*d
    infinity = C-depth*k*v/(2*r)
    psi,chi = C+D,C-D
    f = chi/psi
    # r_physical = r*length*infinity^2 and psi_physical = psi/infinity.
    areal = length*r*psi*psi
    mass = q*depth*length*infinity/matter.SUN
    gravity = matter.C**2*depth*(C*q-k*D*v)/(r*r*(C*C-D*D)*length*psi**2)
    field = inside+depth*(q*q-k*v*v)/(2*r)
    # Volume and sixth-power factors cancel under normalization of C.
    # Work, pressure, field work and integral D*B are invariant, but the
    # asymptotic charge (a fifth-power source) gains one factor of C_infinity.
    charge = infinity*q
    work = (e+field)/charge
    inertia = (e+s/3+2*field/3)/charge
    logg = log10(100*gravity)
    return dict(mass=mass,depth=depth,x=x,base=base,radius_m=areal,
                optical_logg=logg,logg_z=(logg-matter.GRAVITY[0])/matter.GRAVITY[1] if gas=="helium" else None,
                spin_fraction=2*pi*areal/(.00273258863244*f*matter.C),surface_clock=f,
                mean_center=1/infinity,exterior_mean=k*v/q,clock_charge=2*r*d/q,
                work=work,inertia=inertia,virial_error=(field-s)/charge,
                moment=moment/charge,moment_error=work-1-defect(k,moment,charge),
                clock_error=log(f)/depth+base)


def fit(k,gas,offset,method):
    rows = []
    for index,seed in enumerate(DATA["seeds"][gas][offset]):
        target = seed["target"]
        def residual(guess):
            v = profile(k,gas,exp(guess[0]),float(guess[1]),method)
            return (v["mass"]/target-1,v["clock_charge"]-1)
        start = (log(seed["depth"]),-.5*log(1-2*seed["surface"])/seed["depth"])
        try:
            ans = root(residual,start,tol=5.e-11,options={"eps":1.e-12})
            row = profile(k,gas,exp(ans.x[0]),float(ans.x[1]),method)
            def nearby(factor):
                # Vary central enthalpy with vacuum matching restored before testing the slope.
                depth = row["depth"]*factor
                def boundary(b):
                    return profile(k,gas,depth,b,method)["clock_charge"]-1
                base = brentq(boundary,row["base"]-.02,row["base"]+.02,xtol=5.e-12)
                return profile(k,gas,depth,base,method)["mass"]
            slope = (nearby(1.0001)-nearby(.9999))/(.0002*target)
            row.update(target=target,index=index,rising=slope>0,derivative=slope,
                       root_message=ans.message,mass_error=row["mass"]-target)
            if k in (0,1):
                prior = DATA["reference"]["tov" if k else "once1"][gas]["branches"][offset][index]
                row["control_error"] = max(abs(row[q]/prior[q]-1)
                    for q in ("depth","mass","radius_m","optical_logg","spin_fraction"))
                row["control_error"] = max(row["control_error"],abs(row["inertia"]-prior["closed"]))
            diagnostics = [row["mass_error"],row["clock_charge"]-1,row["clock_error"],
                           row["virial_error"],row["moment_error"],row.get("control_error",0.)]
            row["resolved"] = bool(all(isfinite(t) and abs(t)<2.e-7 for t in diagnostics)
                                    and row["rising"]==seed["rising"])
        except (ValueError,ArithmeticError,RuntimeError) as err:
            row = dict(index=index,resolved=False,error=str(err),target=target)
        rows.append(row)
    if not rows:
        raise ValueError("no prior mass branch")
    return rows


def run(kappa,gas,offset,method):
    result = dict(inputs=sha(INPUT),parameters=dict(kappa=kappa,gas=gas,offset=offset,method=method),
                  stars=fit(float(kappa),gas,offset,method))
    evidence("profile",result)
    verdict("diagnostic")


if __name__=="__main__":
    run(*sys.argv[1:])
