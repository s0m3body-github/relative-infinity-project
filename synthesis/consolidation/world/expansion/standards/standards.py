"""What redshift measures when the oscillator and light both evolve."""
from functools import lru_cache
from math import expm1, fsum, hypot, inf, log, sqrt
from cosmology.expansion_rate.acoustic import distances as d, records

ROWS,COV = d.observations()
CMB,PARAM_COV = d.calibration()
LOCAL,LOCAL_COV = d.local_calibration(CMB,PARAM_COV)
GIANT_COV = [row[:] for row in LOCAL_COV]
GIANT_COV[0][0] = hypot(1.22,1.33,.70)**2
INPUTS = {"microwave":(CMB,PARAM_COV),"local":(LOCAL,LOCAL_COV),
          "giant":([70.39,*CMB[1:]],GIANT_COV)}


def stretch(a,p,b):
    if a<=0:
        raise ValueError("positive history label required")
    return a**(-b)/a**(-p)


def radial(z,matter,p,q):
    # v * |dt/dz| times H0/c for the redshift-compatible branches.
    return (1+z)**(p+q)*d.radial_factor(z,matter)


@lru_cache(maxsize=512)
def transverse(z,matter,p,q,n):
    step = z/n
    return step*fsum(radial((i+.5)*step,matter,p,q) for i in range(n))


def predict(params,p,q,n):
    h,matter,ruler = params
    scale = float(d.LIGHT)/(h*ruler)
    predictions = []
    for z,kind,_ in ROWS:
        dh = radial(z,matter,p,q)
        dm = transverse(z,matter,p,q,n)
        value = {"DH":dh,"DM":dm,"DV":(z*dm**2*dh)**(1/3)}[kind]
        predictions.append(scale*value)
    return predictions


def score(name,p,q,n=d.CELLS):
    params,cov = INPUTS[name]
    h,matter,ruler = params
    pred = predict(params,p,q,n)
    step = 1.e-5
    high,low = [predict((h,matter+dx,ruler),p,q,n) for dx in (step,-step)]
    jac = [[-x/h,(r-l)/(2*step),-x/ruler] for x,r,l in zip(pred,high,low,strict=True)]
    extra = d.propagate(jac,cov)
    total = [[x+y for x,y in zip(a,b,strict=True)] for a,b in zip(COV,extra,strict=True)]
    observed = [row.value for row in ROWS]
    residual = [x-y for x,y in zip(pred,observed,strict=True)]
    chi = d.squared_residual(residual,total)
    return {"predicted":pred,"residual":residual,"chi2":chi,"pass":chi<=records.THRESHOLD,
            "sigma":[sqrt(row[i]) for i,row in enumerate(total)]}


def fit_normalization(p,q,n):
    shape = predict((float(d.LIGHT),CMB[1],1.),p,q,n)
    obs = [row.value for row in ROWS]
    invx,invy = zip(*d.solve(COV,list(zip(shape,obs,strict=True))))
    norm = d.dot(shape,invy)/d.dot(shape,invx)
    if norm<=0:
        raise ArithmeticError("nonpositive acoustic scale")
    residual = [norm*x-y for x,y in zip(shape,obs,strict=True)]
    return dict(inferred_scale=norm,chi2=d.squared_residual(residual,COV),residual=residual)


def future(s,a):
    if a<1:
        raise ValueError("future expansion from A = 1")
    return log(a) if s==1 else expm1((s-1)*log(a))/(s-1)


def remaining(s):
    return inf if s>=1 else 1/(1-s)
