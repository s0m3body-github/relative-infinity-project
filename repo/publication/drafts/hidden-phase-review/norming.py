"""Test translated waves with original Jost columns. Python 3.10+ and SciPy.

Use --method rk4 for the standard-library calculation. No fitted displacement.
"""
import argparse
import cmath as cm
import json
from itertools import product
from math import atan, cos, cosh, exp, log, sin, sinh, tan, tanh, sqrt
from pathlib import Path

# Angle, signed rapidity, laboratory centre at t=0, phase at the centre.
CASES = ((.25,.08,3.75,.41),(.25,-.08,3.75,.41),(.25,0.,3.75,.41),
         (.25,.08,-4.25,-.92),(.25,.08,0.,0.),(.19,.045,-2.,1.1),
         (.30,.105,2.,-.3),(.55,.48,1.25,2.4),(.38,-.31,-1.75,-1.2))
# Cutoff in decay lengths, RK4 steps per decay length, DOP853 relative tolerance.
LEVELS = ((10,96,2e-11),(18,96,2e-11),(26,96,2e-11),(26,256,2e-13))


def score(rows):
    if [(r["case"],r["level"]) for r in rows] != list(product(range(len(CASES)),range(len(LEVELS)))):
        raise ValueError("incomplete or misordered study")
    tests = []
    for r in rows:
        a,h,x0,_ = CASES[r["case"]]
        for name in ("rk4","dop853"):
            val = r[name]
            if r["level"] != len(LEVELS)-1:
                continue
            tol = 2e-7 if name=="rk4" else 2e-9
            tests.append((r["case"],name,all([
                val["root_residual"] < tol,
                val["corrected_field_error"] < tol,
                val["lower_residue_error"] < tol,
                abs(val["corrected"]-x0) < tol,
                abs(val["reciprocal"]-x0) < tol,
                abs(val["old"]-x0-h/(cosh(h)*sin(a))) < tol,
                val["old_field_error"] > .01,
                (abs(val["old"]-x0) > .05) if h else abs(val["old"]-x0)<tol,
            ])))
    return dict(passed=all(t[-1] for t in tests),checks=tests)


def wave(case, alternate):
    a,h,x0,phase = CASES[case]
    k = sin(a)*cosh(h)
    def field(x):
        y = x-x0
        theta = phase+cos(a)*sinh(h)*y
        if alternate:
            scale = sin(a)*cm.exp(1j*theta)
            return (scale*exp(h/2)/cm.cosh(k*y-1j*a/2),
                    -scale*exp(-h/2)/cm.cosh(k*y+1j*a/2))
        # Travelling solution in paper section 2, second field sign changed.
        f = atan(tan(a/2)*tanh(k*y))
        amp = sqrt(2*tan(a/2)*sin(a)/(1+(tan(a/2)*tanh(k*y))**2))/cosh(k*y)
        return (exp(h/2)*amp*cm.exp(1j*(theta+f)),
                -exp(-h/2)*amp*cm.exp(1j*(theta-f)))
    return field


def diagonal(lam):
    return .25j*(lam**2-lam**-2)


def columns(field, lam, width, match, count, tol, lower):
    """Original spatial equation. Strip the two free exponentials before propagation."""
    d = diagonal(lam)
    dd = .5j*(lam+lam**-3)
    def solve(left):
        start = -width if left else width
        first = left != lower
        sign = 1 if first else -1
        state = (complex(first),complex(not first))
        if tol:
            state += (0j,0j)
        def rhs(x,z):
            u,v = field(x)
            h = .25j*(abs(u)**2-abs(v)**2)
            a,b = h+(1-sign)*d, -h-(1+sign)*d
            p = .5j*(u.conjugate()/lam-lam*v.conjugate())
            q = .5j*(u/lam-lam*v)
            ret = (a*z[0]+p*z[1],q*z[0]+b*z[1])
            if not tol:
                return ret
            dp = -.5j*(u.conjugate()/lam**2+v.conjugate())
            dq = -.5j*(u/lam**2+v)
            return ret+(a*z[2]+p*z[3]+(1-sign)*dd*z[0]+dp*z[1],
                        q*z[2]+b*z[3]+dq*z[0]-(1+sign)*dd*z[1])
        if tol:
            from scipy.integrate import solve_ivp
            sol = solve_ivp(rhs,(start,match),state,method="DOP853",rtol=tol,atol=.01*tol)
            if not sol.success:
                raise ArithmeticError(sol.message)
            return tuple(map(complex,sol.y[:,-1]))
        step = (match-start)/count
        u,v = state
        for j in range(count):
            x = start+j*step
            c = step/2
            k,l = rhs(x,(u,v))
            m,n = rhs(x+c,(u+c*k,v+c*l))
            p,q = rhs(x+c,(u+c*m,v+c*n))
            r,s = rhs(x+step,(u+step*p,v+step*q))
            u += step*(k+2*m+2*p+r)/6
            v += step*(l+2*n+2*q+s)/6
        return u,v
    L,R = solve(True),solve(False)
    side = -1 if lower else 1
    ratio = sum(R[j].conjugate()*L[j] for j in (0,1))/sum(abs(z)**2 for z in R[:2])
    gamma = cm.exp(side*2*d*match)*ratio
    det = lambda u,v: side*(u[0]*v[1]-u[1]*v[0])
    derivative = det(L[2:],R)+det(L,R[2:]) if tol else None
    return det(L,R),gamma,derivative


def scatter(case,level,method):
    a,h,x0,phase = CASES[case]
    k = sin(a)*cosh(h)
    cutoff,n,tol = LEVELS[level]
    w = cm.exp(h+1j*a)
    lam = -1/cm.sqrt(w)
    alt = method=="dop853"
    field = wave(case,alt)
    match = .37/k if alt else 0.
    def at(s,lower):
        return columns(field,-1/cm.sqrt(s),cutoff/k,match,n*cutoff,tol if alt else None,lower)
    def derivative(s,lower):
        val,gamma,dl = at(s,lower)
        if alt:
            return val,gamma,dl*(-1/cm.sqrt(s))**3*(-.5)
        step = 1e-4
        def value(j):
            return at(s+j*step,lower)[0]
        dw = (value(-2)-8*value(-1)+8*value(1)-value(2))/(12*step)
        return val,gamma,dw
    F,gamma,dw = derivative(w,False)
    G,eta,dlower = derivative(w.conjugate(),True)
    # No residue coefficient imposed while shooting. Different column multipliers
    # give the two direct residues, including the reflected one at conjugate w.
    direct = gamma/(lam*dw)
    lower = lam.conjugate()*eta/dlower
    corrected = direct/w
    C = gamma/(-2*dw/lam**3)
    def shift(s,c):
        return log(abs(s)*abs(c)**2/(4*s.imag**2))/(2*k)
    def error(c):
        def at_x(x):
            q = c*cm.exp(-2*diagonal(lam)*x)
            z = w*abs(q)**2/(4*w.imag**2)
            u,v = field(x)
            return max(abs(u+q/(1+z)),abs(v-q/(w*(1+z.conjugate()))))
        return max(at_x(x0+j/(4*k)) for j in range(-24,25))
    def pair(z):
        return [z.real,z.imag]
    return dict(root_residual=max(abs(F),abs(G)),gamma=pair(gamma),
                alpha_w_prime=pair(dw),direct=pair(direct),lower=pair(lower),
                lower_residue_error=abs(lower+corrected.conjugate()),
                corrected=shift(w,corrected),old=shift(w,direct),
                reciprocal=shift(1/w,2*C),
                corrected_field_error=error(corrected),old_field_error=error(direct))


def run(case,level):
    return dict(case=case,level=level,rk4=scatter(case,level,"rk4"),
                dop853=scatter(case,level,"dop853"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case",type=int,choices=range(len(CASES)))
    parser.add_argument("--method",choices=("rk4","dop853","both"),default="both")
    parser.add_argument("--all-levels",action="store_true")
    parser.add_argument("--archive",action="store_true",help="check the saved fine results without propagation")
    args = parser.parse_args()
    saved = json.loads((Path(__file__).parent/"data/norming.json").read_text())
    if not score(saved)["passed"]:
        raise ArithmeticError("archived controls")
    if args.archive:
        print("Archived tests passed")
        return
    for row in saved:
        i,j = row["case"],row["level"]
        if args.case is not None and i!=args.case or not args.all_levels and j!=len(LEVELS)-1:
            continue
        for method in ("rk4","dop853"):
            if args.method not in ("both",method):
                continue
            val = scatter(i,j,method)
            print(i,j,method,"input",CASES[i][2],"old",val["old"],"corrected",val["corrected"])
            for key,ref in row[method].items():
                obs = val[key]
                if isinstance(ref,list):
                    ref,obs = complex(*ref),complex(*obs)
                if abs(obs-ref) > 5e-9*(1+abs(ref)):
                    raise ArithmeticError((i,j,method,key,obs,ref))


if __name__=="__main__":
    main()
