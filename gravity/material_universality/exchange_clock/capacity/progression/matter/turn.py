"""Match two circumferences, integrate one radial period and compare to an independent series."""
import math
import sys
import unittest
from fractions import Fraction
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from gravity.orbits.finite_schwarzschild_orbit import advance_turns, s2_semilatus
from gravity.orbits.mercury import orbit
from rip_queue.science import evidence, verdict
from . import action


def advance(name,p,e,rtol,*,model=action):
    # Measure distance in the areal semilatus rectum and time in its Kepler units.
    # Convert the two requested circumferences to isotropic coordinates.
    def convert(R):
        return .5*(R-1/p+math.sqrt(R*(R-2/p)))
    rp,ra=[convert(1/(1+k*e)) for k in (1,-1)]
    def conserved(r,v):
        u=1/(p*r)
        s=v*v/p
        _,_,M,_=model.flow(name,u,s)
        h=(1+u/2)**2
        fm=-u/(1+u/2)
        q=s*(h/(1+fm))**2
        t=q/(1+math.sqrt(1-q))
        extra=(fm*{"gr":0.,"add":t,"smooth":t*t}[name] if model is action
               else model.excess(name,fm,t))
        # E minus rest energy evaluated without subtracting two numbers near one.
        return np.array([p*((fm-extra-(1+fm)*t)/(1+extra)+s*M),M*r*v])
    def equations(v):
        return conserved(rp,v[0])-conserved(ra,v[1])
    fit=root(equations,[1+e,1-e],tol=1.e-12)
    if max(abs(equations(fit.x)))>1.e-11 or min(fit.x)<=0:
        raise ArithmeticError("turning velocity match")
    def rhs(t,state):
        x,y,v,w=state
        r=math.hypot(x,y)
        F,G,*_=model.flow(name,1/(p*r),(v*v+w*w)/p)
        d=G*(x*v+y*w)/p
        return (v,w,(-F*x+d*v)/r**3,(-F*y+d*w)/r**3)
    def apsis(t,state):
        x,y,v,w=state
        return x*v+y*w
    period=2*math.pi/(1-e*e)**1.5
    sol=solve_ivp(rhs,(0,1.3*period),[rp,0.,0.,fit.x[0]],events=apsis,method="DOP853",
                  max_step=period/128,rtol=rtol,atol=rtol*.01)
    if not sol.success or len(sol.y_events[0])!=3:
        raise ArithmeticError("missed radial extremum")
    _,outer,inner=sol.y_events[0]
    error=max(abs(math.hypot(*outer[:2])/ra-1),abs(math.hypot(*inner[:2])/rp-1))
    return dict(turns=math.atan2(inner[1],inner[0])/(2*math.pi),radius_error=error,
                speed_peri=fit.x[0],speed_apo=fit.x[1])


def compare(p,e,rtol):
    lo,hi,_=advance_turns(str(p),str(e),"1e-17")
    rows={name:advance(name,float(p),float(e),rtol) for name in action.LAWS}
    return dict(rows=rows,series_turns=[float(lo),float(hi)],
                product_control_turns=max(abs(rows["gr"]["turns"]-float(x)) for x in (lo,hi)))


def report():
    s2e=Fraction("0.884649")
    s2p=s2_semilatus(Fraction("4.261e6"),Fraction("8.2467"),Fraction("125.058"),s2e)
    out={}
    for system,p,e,units in (("Mercury",orbit.P,orbit.E,orbit.UNITS),("S2",s2p,s2e,21600)):
        a,b=[compare(p,e,rtol) for rtol in (2e-12,5.e-14)]
        rows={}
        for name in action.LAWS:
            t=b["rows"][name]["turns"]
            rows[name]=dict(advance=t*float(units),leading=float((2 if name=="add" else 3)*units/p),
                    shift=abs(t-a["rows"][name]["turns"])*float(units),
                    fraction=t/b["rows"]["gr"]["turns"])
        out[system]=dict(p=float(p),e=float(e),rows=rows,coarse=a,fine=b,
                         product_error=b["product_control_turns"]*float(units))
    return out


if __name__=="__main__":
    from . import test_turn
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_turn)).wasSuccessful():
        raise AssertionError("independent turning point test")
    evidence("turn",report())
    verdict("diagnostic")
