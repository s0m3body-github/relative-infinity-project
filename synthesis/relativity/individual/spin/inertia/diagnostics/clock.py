"""Clock placement, night prediction and external acceleration as separate failure tests."""
import csv
from itertools import product
import io
import sys
import unittest

import astropy.units as u
from astropy.coordinates import SkyCoord,get_body_barycentric
from astropy.time import Time
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import gammainc

from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import spectroscopy as s

HERE=s.HERE
GAIA=s.previous.DATA/"gaia.csv"
SOURCE=dict(previous=s.SOURCE,files={k:sha(HERE/k) for k in
            ("clock.py","clock.md","test_clock.py","motion.csv","distance.tsv")},gaia=sha(GAIA))
with (HERE/"motion.csv").open() as fp:
    MOTION=list(csv.DictReader(fp))
with (HERE/"distance.tsv").open() as fp:
    CAT,=csv.DictReader(fp,delimiter="\t")
with GAIA.open() as fp:
    ARCHIVE=list(csv.DictReader(fp))
DIRECTION=SkyCoord(float(MOTION[0]["ra"])*u.deg,float(MOTION[0]["dec"])*u.deg)
N=DIRECTION.galactic.cartesian.xyz.value*np.array([-1.,1.,1.])
P=s.PERIODS["photo"]
KPC=3.085677581491367e19
C=299792458.
A0=220000.**2/(8*KPC)
BULGE=gammainc(.6,(8/1.9)**2)
TIMES=("raw","utc","tdb")
EPOCHS=list(product(TIMES,("early","photo","decay"),("quoted","extra15")))
DRIFTS=list(product(("optical","dr3","dr4","bias"),("none","flat","mw","height")))
GRID=dict(index=list(range(len(EPOCHS)+len(DRIFTS))))


def design(scale,epoch):
    elapsed=(s.T-(2455652.5980910-2450000))*86400
    dt=np.zeros(len(elapsed))
    if scale!="raw":
        hjd=Time(2450000,s.T,format="jd",scale=scale)
        n=DIRECTION.cartesian.xyz.value
        geo=hjd
        for _ in range(3):
            sun=get_body_barycentric("sun",geo)
            vec=get_body_barycentric("earth",geo)-sun
            geo=hjd-(n@vec.xyz.to_value(u.m)/C)*u.s
        dt=(geo.tdb.jd1-2450000+geo.tdb.jd2-s.T)*86400
        dt+=n@get_body_barycentric("earth",geo).xyz.to_value(u.m)/C
    p=s.PERIODS.get(epoch,P)
    cycles=(elapsed+dt)/p
    if epoch=="decay":
        pd=-9.8e-12
        cycles=np.log1p(cycles*pd)/pd
    phase=2*np.pi*(cycles-cycles[0])
    X=np.column_stack([np.ones(len(s.T)),np.sinc(90/p)*np.sin(phase),np.sinc(90/p)*np.cos(phase)])
    return X,dt


def predict(v,sd,X,day,target):
    train=s.DAY!=day
    w=sd[train]**-2
    z=X[train]
    y=v[train]
    if target is None:
        beta=np.linalg.lstsq(z/sd[train,None],y/sd[train],rcond=None)[0]
    else:
        def fixed(phase):
            ab=target*np.array([np.cos(phase),np.sin(phase)])
            return np.r_[np.average(y-z[:,1:]@ab,weights=w),ab]
        def loss(phase):
            return float(w@((y-z@fixed(phase))**2))
        t=np.linspace(0,2*np.pi,129)[:-1]
        vals=np.array([loss(q) for q in t])
        near=t[(vals<=np.roll(vals,1))&(vals<=np.roll(vals,-1))]
        best=min((minimize_scalar(loss,bounds=(q-.05,q+.05),method="bounded",
                                   options={"xatol":1.e-13}) for q in near),key=lambda q:q.fun)
        beta=fixed(best.x)
    residual=(v-X@beta)[~train]
    return dict(speed=float(np.linalg.norm(beta[1:])),chi2=float(sum((residual/sd[~train])**2)),
                observed_minus_prediction=residual.tolist())


def timing(scale,epoch,weight):
    X,dt=design(scale,epoch)
    sd=np.hypot(s.ERR,15 if weight=="extra15" else 0)
    beta=np.linalg.lstsq(X/sd[:,None],s.V/sd,rcond=None)[0]
    result={}
    for target in (None,621.89999,628.15):
        nights=[predict(s.V,sd,X,d,target) for d in np.unique(s.DAY)]
        result[str(target)]=dict(total=sum(q["chi2"] for q in nights),nights=nights)
    return dict(seconds=[float(dt.min()),float(dt.max())],speed=float(np.linalg.norm(beta[1:])),
                chi2=float(sum(((s.V-X@beta)/sd)**2)),reserved=result)


def force(pos,kind):
    if kind=="none":
        return np.zeros(3)
    r=np.linalg.norm(pos)
    if kind=="flat":
        return -A0*8*pos/r**2
    x,y,z=pos
    m=lambda a: np.log1p(a)-a/(1+a)
    f=(8/r)**2*(.05*gammainc(.6,(r/1.9)**2)/BULGE+.35*m(r/16)/m(.5))
    q=np.hypot(.28,z)
    disk=.60*(8**2+3.28**2)**1.5/(8*(x*x+y*y+(3+q)**2)**1.5)
    return -A0*(f*pos/r+disk*np.array([x,y,(3+q)*z/q]))


def galactic(d,kind):
    origin=np.array([8.,0.,.0208 if kind=="height" else 0.])
    return float((force(origin+d*N,kind)-force(origin,kind))@N*P*1.e12/C)


def shklovskii(d,x,y):
    return float(d*KPC*(x*x+y*y)*(np.pi/(180*3600000*31557600.))**2*P*1.e12/C)


def motion(setting,kind):
    if setting=="optical":
        t,e,x,a,y,b=[float(CAT[k]) for k in ("Dist","e_Dist","pmRA","e_pmRA","pmDE","e_pmDE")]
    else:
        index=int(setting!="dr3")
        row=MOTION[index]
        t,e,x,a,y,b=[float(row[k]) for k in
                     ("parallax","parallax_error","pmra","pmra_error","pmdec","pmdec_error")]
        if (row["source_id"]!=ARCHIVE[index]["source_id"] or
            t!=float(ARCHIVE[index]["parallax_mas"]) or e!=float(ARCHIVE[index]["error_mas"])):
            raise ValueError("astrometric inputs")
        if setting=="bias":
            t-=float(ARCHIVE[index]["tentative_bias_mas"])
    samples=[]
    for i,j,k in product(range(-2,3),repeat=3):
        d=t+i*e if setting=="optical" else 1/(t+i*e)
        g=galactic(d,kind)
        sh=shklovskii(d,x+j*a,y+k*b)
        samples.append(dict(indices=[i,j,k],distance=d,galactic=g,transverse=sh,net=g+sh))
    return dict(central=samples[62],low=min(samples,key=lambda v:v["net"]),
                high=max(samples,key=lambda v:v["net"]))


def score():
    original=dict(**SOURCE)
    original["files"]={**SOURCE["files"],
        "clock.py":"c4864aeb0d251368c29142d15cd094cbbe2d571d217910e6facbeb9aa6abb1a4",
        "test_clock.py":"4f916e30d6e9b6f7784c342ebc8ffd04c654491b31e402409c4a1e676883588f"}
    data,ids=collect("j0651-clock-trials",GRID,lambda v:v["sources"] in (SOURCE,original))
    parent=data[0,]["sources"]
    if any(v["sources"]!=parent for v in data.values()):
        raise ValueError("mixed clock implementations")
    log=io.StringIO()
    run=unittest.TextTestRunner(stream=log).run(unittest.defaultTestLoader.loadTestsFromName(
         __package__+".test_clock"))
    if not run.wasSuccessful():
        raise ValueError(log.getvalue()[-1600:])
    clocks={"/".join(k):data[i,]["row"] for i,k in enumerate(EPOCHS)}
    drifts={"/".join(k):data[i+len(EPOCHS),]["row"] for i,k in enumerate(DRIFTS)}
    gmax=2*A0*(.05/BULGE+.35+.6*(1+(3.28/8)**2)**1.5)*P*1.e12/C
    if (N[0]<=0 or gmax>=.004934 or any(v["low"]["net"] < -gmax for v in drifts.values())):
        raise ArithmeticError("external bound")
    return dict(sources=SOURCE,parent=parent,inputs=ids,tests=run.testsRun,epochs=clocks,motion=drifts,
                direction=N.tolist(),negative_limit=float(gmax),
                sampled_range=[min(v["low"]["net"] for v in drifts.values()),
                               max(v["high"]["net"] for v in drifts.values())])


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="score":
        evidence("summary",score())
    elif action=="trials":
        i=int(args[0])
        row=timing(*EPOCHS[i]) if i<len(EPOCHS) else motion(*DRIFTS[i-len(EPOCHS)])
        evidence("reading",dict(parameters=dict(index=i),sources=SOURCE,row=row))
    verdict("diagnostic")
