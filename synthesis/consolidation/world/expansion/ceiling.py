"""Audit the two small controls and bound elastic heat without a response-time grid."""
from fractions import Fraction as F
import unittest
from rip_queue.science import verdict,evidence
from rip_queue.data import sha
from . import elastic as e

# Classical Boole rule integrates the density times squared speed times r² exactly.
def bulk(mode):
    rows = []
    for line in (e.r.HERE/"prem.nd").read_text().splitlines():
        if line.strip() in ("inner-core","outer-core","mantle",""):
            continue
        d,p,t,rho,_,_ = map(F,line.split())
        rows.append((F(e.R)-1000*d,1000*p,1000*t,1000*rho))
    def K(z):
        r,p,t,d = z
        return d*(p*p-4*t*t/3)
    integral = F(0)
    for u,v in zip(rows,rows[1:]):
        if u[0]==v[0]:
            continue
        for i,w in enumerate((7,32,12,32,7)):
            def value(a,b):
                return ((4-i)*a+i*b)/4
            z = tuple(value(a,b) for a,b in zip(u,v))
            k = K(z) if mode=="speeds" else value(K(u),K(v))
            integral += (u[0]-v[0])*w*z[0]**2*k/90
    return 3*integral/F(e.R)**3


def audit():
    prior = e.r.read(e.r.HERE/"elastic_results.json")
    tests = e.run("tests")
    flags = [] if tests["tests"]==4 and not tests["error"] and prior["flags"]==["tests"] else ["controls"]
    if prior["missed"]:
        flags.append("original predictions")
    # Work in Julian years. Bound pi above in both the cosmological conversion
    # and elastic energy, then assume the largest past H in the specified family.
    pi = F(22,7)
    high = max(F(str(x))+2*F(str(y)) for x,y in e.r.H0.values())
    h = high*e.r.YEAR*pi/(F("149597870.7")*648000*10**6)
    oldest = h/(1-F(3,2)*h*4*10**9)
    rows = {}
    for mode in ("speeds","moduli"):
        k = bulk(mode)
        bound = 12*pi*F(e.R)**3*k*oldest/(1000*e.r.YEAR*10**12)
        # Additional refinement beyond the archived mesh. Preserve its flag.
        fine = e.trial(mode,512)
        base = prior["rows"][mode+"-256"]
        change = max(abs(v/base["b"][key]-1) for key,v in fine["b"].items())
        error = abs(fine["K"]["uniform"]/float(k)-1)
        if max(fine["error"],change,error)>1.e-8 or bound>=51:
            flags.append(mode)
        rows[mode] = dict(K=str(k),upper_TW=float(bound),exact=str(bound),replay=fine,
                          difference=change,uniform_error=error)
    return dict(flags=flags,tests=tests,previous=prior["flags"],inputs=e.SOURCES,
                archive=sha(e.r.HERE/"elastic_results.json"),code=sha(e.r.HERE/"ceiling.py"),
                H_max=str(oldest),rows=rows)


if __name__=="__main__":
    result = audit()
    evidence("summary",result)
    verdict("gap" if result["flags"] else "diagnostic")
