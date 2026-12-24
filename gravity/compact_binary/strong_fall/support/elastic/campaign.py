"""Solve the same stellar material before any comparison with differential fall."""
from functools import lru_cache
import sys
from scipy.optimize import brentq
from rip_queue.science import evidence,verdict
from .. import links,laws,sky
from . import matter as m

GRID=(.002,.005,.01,.02,.035,.05,.075,.1,.125,.15,.18,.21,.25,.30,.36,.42,.48,.56,.64,.72,.82,.92,1.02,1.12)
WHITE=(.06,.12,.18,.24,.30,.36,.42,.48,.54,.60,.70,.85,1.,1.2,1.5)
BRACKETS=(-1,0,1)


def sequence(law,material,axis):
    white=material=="helium"
    center,sigma=m.MASSES["helium" if white else "neutron"]
    xs=WHITE if white else [m.momentum(material,d) for d in GRID]
    @lru_cache(None)
    def calculate(x):
        return m.solve(law,material,x,axis)
    samples=[calculate(x) for x in xs]
    roots={}
    for shift in BRACKETS:
        target=center+shift*sigma
        fits=[]
        for l,r in zip(samples,samples[1:]):
            if (l["mass"]-target)*(r["mass"]-target)>0:
                continue
            x=brentq(lambda v:calculate(v)["mass"]-target,l["x"],r["x"],xtol=2.e-12)
            star=calculate(x)
            if abs(star["mass"]-target)>1e-7:
                raise ArithmeticError("unresolved mass")
            fits.append(dict(star,rising=r["mass"]>l["mass"],target=target,
                 optical_z=(star["optical_logg"]-m.GRAVITY[0])/m.GRAVITY[1] if white else None))
        roots[str(shift)]=fits
    return dict(law=law,material=material,axis=axis,samples=samples,roots=roots)


def optics(law):
    # Compare only the five new laws. Previous nominal calibrations remain frozen.
    forecast=sky.forecast(law)
    f=forecast["record"]
    gates={}
    for degree in (4,5,6,7,8,10,12):
        scope=links.domain(law,degree)
        u=scope["ray"]
        if not scope["through_ray"]:
            gates[str(degree)]=dict(possible=False)
            continue
        r=links.rates(law,degree,u)
        cases={}
        for mode in links.MEMORY:
            forward=links.renewal(degree,r,mode)
            back=1/r["speed"]
            cases[mode]=dict(forward=forward,back=back,signed=forward-back)
        gates[str(degree)]=dict(possible=True,rates=r,steps=cases)
    return dict(law=law,shade=forecast["shadow_delta"],priors=forecast["priors"],
       variants=forecast["variants"],s2={k:v["tail_on_gr_errors"] for k,v in f["s2"].items()},
       mercury_signed_beta=forecast["mercury_signed_beta"],direct_error=forecast["direct_error"],
       gates=gates)


if __name__=="__main__":
    if sys.argv[1]=="optics":
        evidence("optics",optics(sys.argv[2]))
    else:
        evidence("curve",sequence(*sys.argv[1:]))
    verdict("diagnostic")
