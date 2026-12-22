"""Compare the explicit left Jost column with propagation at other spectral points.

Python 3.10+ and SciPy. Uses the archived direct-scattering experiment as a
second check on the pole, proportionality coefficient and derivative.
"""
import cmath as cm
import json
from math import atan, cos, cosh, sin, sinh, tan, tanh
from pathlib import Path
import norming


def run(case):
    from scipy.integrate import solve_ivp
    a,h,s,phase = norming.CASES[case]
    k = sin(a)*cosh(h)
    w = cm.exp(h+1j*a)
    lam0 = -1/cm.sqrt(w)
    gamma = -1j*cm.exp(1j*phase+2*norming.diagonal(lam0)*s)
    derivative = cm.exp(-1j*a)/(w-w.conjugate())
    c = gamma/(lam0*derivative*w)
    expected = dict(gamma=gamma,alpha_w_prime=derivative,direct=w*c,lower=-c.conjugate())
    saved = json.loads((Path(__file__).parent/"data/norming.json").read_text())
    if not norming.score(saved)["passed"]:
        raise ArithmeticError("archived controls")
    row, = [r for r in saved if r["case"]==case and r["level"]==len(norming.LEVELS)-1]
    result = {name:max(abs(complex(*row[name][key])-val) for key,val in expected.items())
              for name in ("rk4","dop853")}
    field = norming.wave(case,False)
    for name,lam in (("pole",lam0),("real",-1.27),("imaginary",.81j),("interior",-.93+.19j)):
        d = norming.diagonal(lam)
        def explicit(x):
            u,v = field(x)
            f = atan(tan(a/2)*tanh(k*(x-s)))
            base = cm.exp(-1j*(a/2+f))/(1-lam**2*w.conjugate())
            return base*(1+lam**2*u/v), -lam*base*u
        def rhs(x,p):
            u,v = field(x)
            t = .25j*(abs(u)**2-abs(v)**2)
            return (t*p[0]+.5j*(u.conjugate()/lam-lam*v.conjugate())*p[1],
                    .5j*(u/lam-lam*v)*p[0]-(t+2*d)*p[1])
        xs = [s+j/(2*k) for j in range(-18,19)]
        sol = solve_ivp(rhs,(s-35/k,xs[-1]),[1+0j,0j],method="DOP853",
                        t_eval=xs,atol=2e-14,rtol=3e-13)
        if not sol.success:
            raise ArithmeticError(sol.message)
        result[name] = max(float(abs(obs-val)) for x,col in zip(xs,sol.y.T,strict=True)
                           for obs,val in zip(col,explicit(x),strict=True))
    return result


def compare(rows):
    if len(rows)!=len(norming.CASES):
        raise ValueError("case count")
    worst = {k:max(row[k] for row in rows) for k in rows[0]}
    return dict(maxima=worst,passed=all(val<1e-8 for val in worst.values()))


if __name__=="__main__":
    result = compare([run(i) for i in range(len(norming.CASES))])
    print(json.dumps(result,indent=2))
    if not result["passed"]:
        raise ArithmeticError("explicit column")
