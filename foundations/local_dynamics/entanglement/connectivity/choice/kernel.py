"""Integrate the projected-direction order statistic before seeing the data."""
from functools import lru_cache
import math
import numpy as np
from scipy.special import beta, betainc, roots_legendre
from ...batch import main
from ...bell import sign
from ..source import graph
from ..transfer import ion_series, trials


@lru_cache(None)
def rule(order):
    z,w = roots_legendre(order)
    return (z+1)/2,w/2


def correlation(theta,d,m,bins=0,order=64):
    """E[sgn(a.X) sgn(b.X)] after A selects max |a.X| in m directions."""
    if d<2 or m<1 or bins<0:
        raise ValueError("Invalid selector")
    theta=abs(math.remainder(theta,2*math.pi))
    if theta>math.pi/2:
        return -correlation(math.pi-theta,d,m,bins,order)
    if theta==0 or theta==math.pi/2:
        return float(theta==0)
    # x=|a.X|=sin(t). Above sin(theta) both signs necessarily match.
    def cdf(x):
        return betainc(.5,(d-1)/2,x*x)
    u,w=rule(order)
    if bins:
        edges=np.linspace(0,1,bins+1)
        low,high=edges[:-1],edges[1:]
        keep=low<math.sin(theta)
        left=np.arcsin(low[keep])[:,None]
        right=np.minimum(np.arcsin(high[keep]),theta)[:,None]
        # Uniform within a tied bin, irrespective of how many candidates tied.
        a,b=cdf(low[keep]),cdf(high[keep])
        factor=sum(a**j*b**(m-1-j) for j in range(m))[:,None]
    else:
        left,right=0.,theta
    # Square the distance from each upper endpoint to regularize the circle cut.
    t=right-(right-left)*u**2
    if not bins:
        factor=m*cdf(np.sin(t))**(m-1)
    density=2*np.cos(t)**(d-2)/beta(.5,(d-1)/2)
    if d==2:
        loss=1.
    else:
        z=np.minimum(1.,np.tan(t)/math.tan(theta))
        loss=betainc((d-2)/2,.5,np.maximum(0.,1-z*z))
    return float(1-np.sum(w*2*u*(right-left)*density*factor*loss))


def run(dimension,count,buckets):
    d,m,b=map(int,(dimension,count,buckets))
    series=graph()
    ns=sorted(set().union(*series.values()))
    vals={}
    errors={}
    for n in ns:
        t=math.pi/(2*n)
        vals[n]=correlation(t,d,m,b,96)
        errors[n]=abs(vals[n]-correlation(t,d,m,b,48))
    if max(errors.values())>1e-8:
        raise ArithmeticError("Unresolved projected direction integral")
    ions={k:ion_series(r,k!="minus",0,None,lever={n:n*vals[n] for n in r})
          for k,r in series.items()}
    def oriented(h,*_):
        return [-sign(i,j,h)*correlation(i*math.pi/2-(-1)**h*(2*j-1)*3*math.pi/4,d,m,b,96)
                for i in range(2) for j in range(2)]
    return dict(kernel=vals,refinement=errors,ions=ions,delft=trials(0,None,response=oriented))


def reduce(rows):
    if abs(rows["3","2","0"]["delft"]["expected"]-240)>1.e-6:
        raise ValueError("Missing singlet control")
    out={}
    for key,r in rows.items():
        d,m,b=key
        if d=="3" and m=="2" and b=="0":
            if max(abs(x-math.cos(math.pi/(2*int(n)))) for n,x in r["kernel"].items())>1e-10:
                raise ValueError("Spherical identity")
        if b=="1" and r["ions"]["plus"]["required"]<=1:
            raise ValueError("Local calibration should fail")
        out["/".join(key)] = dict(kernel=r["kernel"],error=max(r["refinement"].values()),
            delft={k:r["delft"][k] for k in ("required","expected","observed")},
            ions={k:{x:v[x] for x in ("required","missed","rms","common_bounds","training_residual")}
                  for k,v in r["ions"].items()})
    return dict(results=out,control=rows["3","2","0"],planar=rows["2","2","0"])


if __name__=="__main__":
    main(run,reduce)
