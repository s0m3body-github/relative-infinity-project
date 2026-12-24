"""Signed response of newly prepared bare clocks at fixed, independently varied charges."""
from rip_queue.data import sha
from . import scheduled, clock_digits as d, moment_tangent as mt
D = d.D
MULT = ("0.5","0.95","1","1.05","2")


def angles(h):
    return D(".60")+h/4,D("1.2987749538375275")+h/4


def slope(a):
    s,c = d.cs(a)
    return (-1/(4*s*c)+a*(c*c-s*s)/(4*s*s*c*c)+a/(4*s*s)+(d.PI**2/3-a*a)*c/(4*s**3))/4


def trial(key):
    level,sign,p,kind = key.split("_")
    prec,order,steps = d.LEVELS[level]
    with d.context(prec):
        h = D(dict(plus=1,minus=-1,zero=0)[sign])*D(10)**(-int(p))
        a,b = angles(h)
        exact = d.K(b)-d.K(a)
        result = dict(shift=float(h),exact=float(exact))
        if kind=="equilibrium":
            H,tol = (80,7.e-9) if level=="low" else (112,3.e-10)
            sols = [mt.m.solve(float(i),"bare",H,tol) for i in (a,b)]
            vals = [float(mt.tangent(s,"bare","curvature",tol).p[0]/s.p[0]) for s in sols]
            result.update(charges=[float(mt.m.measure(s,"bare")["Q"]) for s in sols],
                          coefficients=vals,measured=vals[1]-vals[0],error=vals[1]-vals[0]-float(exact))
        else:
            nu = D(".2290")*abs(h).sqrt()*D(kind)
            y = d.shoot(b,D(0),nu,steps,order)-d.shoot(a,D(0),nu,steps,order)
            result.update(nu=float(nu),response=float(y),quartic=float((y-exact*nu**2)/nu**4),
                          leading=float(-D("2.0464752521")*h*nu**2+D("39.02501904")*nu**4))
        return result


def reduce(rows,flags):
    with d.context(68):
        a,b = angles(D(0))
        left,right = slope(a),slope(b)
        ref = dict(left=float(left),right=float(right),difference=float(right-left),
                   crossover=float(((left-right)/D("39.02501904")).sqrt()),
                   printed=float(d.K(b)-d.K(a)),root=str(d.angle("C")))
    panels = {}
    for p in (3,4,5,6):
        for sign in ("plus","minus"):
            tag = f"{sign}_{p}"
            def entry(level,k):
                return rows[f"{level}_{tag}_{k}"]
            try:
                q = entry("high","equilibrium")
                high = [entry("high",x)["response"] for x in MULT]
                low = [entry("low",x)["response"] for x in MULT]
                panel = dict(measured=q["measured"],analytic=q["exact"],
                    linear=q["shift"]*ref["difference"],mesh=q["measured"]-entry("low","equilibrium")["measured"],
                    signed=high,resolution=max(abs(x-y) for x,y in zip(high,low)),
                    quartic=entry("high","1")["quartic"])
                panels[tag] = panel
                if abs(q["error"])>2.e-8 or (sign=="plus" and not high[1]<0<high[3]) or (
                        sign=="minus" and min(high)<=0):
                    flags.append(tag+" response")
            except KeyError:
                flags.append(tag+" incomplete")
    return dict(reference=ref,panels=panels)


if __name__=="__main__":
    scheduled.study("charge-shift","charge_shift",{k:sha(scheduled.AREA/k) for k in (
        "turning_forecast.md","moment_link.py","moment_tangent.py","carrier.py","clock_digits.py")},trial,reduce)
