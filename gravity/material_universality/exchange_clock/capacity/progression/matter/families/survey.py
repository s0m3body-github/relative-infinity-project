"""An advance, two laser products and a test of the material response away from Earth."""
import math
import unittest
from fractions import Fraction

import numpy as np
from rip_queue.science import evidence, verdict
from ... import clock_transfer as laser
from .. import turn
from . import law as m


def instruments(name):
    data={}
    for site,q in zip(("Heidelberg","Darmstadt"),laser.drift.instruments(0,0,0,0)[:2]):
        def correction(y):
            t=2*math.sinh(y/2)**2/math.cosh(y)
            return m.excess(name,-laser.A/(1+laser.A),t)
        d0,d1=correction(q["y0"]),correction(q["y1"])
        pred=1.e9*(d0-d1)/(1+d1)
        data[site]=laser.clocks.reading(pred,q["observed"],q["sigma"])
    return data


def response(name):
    # Positive denominators, transverse and longitudinal kinetic coefficients.
    # Sign of longitudinal coefficient after multiplying by positive factors.
    t=np.linspace(.001,.99,990)[None,:]
    z=1-t
    f=np.array([.99,.9,.8,.7,.6,1/math.sqrt(3),.55,.5,.4,.3,.2,.1,.05])[:,None]
    D,d,dd,_,_=m.denominator(name,f,t)
    N=D+z*d
    q=t*(2-t)
    C=N*(D-2*q*z*d)+q*z*z*D*dd
    mask=(D<=0)|(N<=0)|(C<=0)
    fail=[]
    for i in range(len(f)):
        if mask[i].any():
            j=int(np.flatnonzero(mask[i])[0])
            fail.append(dict(f=float(f[i,0]),T=float(t[0,j]),beta=float(math.sqrt(q[0,j])),
                             D=float(D[i,j]),N=float(N[i,j]),C=float(C[i,j])))
    return fail


def row(name):
    earth=instruments(name)
    data=dict(lithium=earth,kinetic_failures=response(name),
              relay=m.relay(name,.7,.8,.42),orbits={})
    if name.removeprefix("negative-") in m.LOOPS:
        traces=[]
        for f,t in ((.7,.41),(.2,.8),(.1,.9)):
            trace=m.loop(name,f,t,256)
            target=m.denominator(name,f,t)[0]
            vals=trace["ticks"]
            traces.append(dict(f=f,T=t,radius=trace["radius"],start=vals[:10],end=vals[-1],
                               settled=1/target if target>0 else None,
                               residual=abs(vals[-1]*target-1) if trace["radius"]<1 else None))
        data["traces"]=traces
    se=Fraction("0.884649")
    sp=turn.s2_semilatus(Fraction("4.261e6"),Fraction("8.2467"),Fraction("125.058"),se)
    for tag,p,e,units in (("mercury",turn.orbit.P,turn.orbit.E,turn.orbit.UNITS),
                          ("s2",sp,se,21600)):
        a,b=[turn.advance(name,float(p),float(e),tol,model=m) for tol in (2e-12,5e-14)]
        measure=b["turns"]*float(units)
        change=abs(b["turns"]-a["turns"])*float(units)
        data["orbits"][tag]=dict(advance=measure,change=change,closure=b["radius_error"])
    return data


if __name__=="__main__":
    from . import test_family
    from .. import test_turn, test_action
    suite=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(x)
                             for x in (test_family,test_turn,test_action))
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("independent material and turn checks")
    evidence("survey",{name:row(name) for name in m.ALL})
    verdict("diagnostic")
