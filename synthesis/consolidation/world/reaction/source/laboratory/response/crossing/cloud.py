"""Integrate a finite tungsten sector along each trajectory before averaging fringes."""
from itertools import product

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ndtri
from scipy.stats import qmc
from . import common as c

p = c.p
FILES = ("cloud.py","test_cloud.py","cloud.md")
ORIGIN = {"axis":(0,0,0),"front":(5,0,0),"rear":(-5,0,0),"side":(0,5,0),
          "high":(0,0,5),"low":(0,0,-5),"clear":(-11.71,0,0)}
# Initial position RMS, velocity RMS, cross correlation, flight before splitter, transverse drift.
CLOUD = {"cold":(0,0,0,0,0),"launch":(.25,2.,0.,.38,0.),"focus":(1.,2.,-.8,.38,0.),
         "long":(.5,2.,0.,1.,0.),"drift":(.5,2.,0.,.38,2.)}
HISTORY = ("corrected","coast","fixed","trace")
METHOD = {"first":(4,10,28,256),"fine":(6,16,48,2048)}
SEED = (119,451)
PARTS = ["_".join(v) for v in product(METHOD,HISTORY,ORIGIN,list(CLOUD)[1:],map(str,SEED))]


def source(radial,angular):
    u,w = leggauss(radial)
    theta,q = leggauss(angular)
    theta *= np.deg2rad(85.)
    r = p.INNER+(u+1)*(p.OUTER-p.INNER)*.5
    weight = (w*r)[:,None]*q
    return (np.outer(r,np.cos(theta)).ravel(),np.outer(r,np.sin(theta)).ravel(),
            (weight/weight.sum()).ravel())


def field(x,y,z,src):
    # The integral along the 30 mm thickness is twice atanh(height/(d1+d2)).
    u,v,w = src
    r2 = (x[...,None]-u)**2+(y[...,None]-v)**2
    return potential(r2,z,w)


def potential(r2,z,w):
    a = np.sqrt(r2+(z[...,None]+p.HEIGHT/2)**2)
    a += np.sqrt(r2+(z[...,None]-p.HEIGHT/2)**2)
    np.divide(p.HEIGHT,a,out=a)
    np.arctanh(a,out=a)
    return (a@w)*(2/p.HEIGHT)


def paths(history,panels):
    times = np.array(p.gauss4(-p.T,0.,panels)+p.gauss4(0.,p.T,panels)).T
    tracks = []
    for h in c.H:
        params = (.138784,.26737,0.) if history=="trace" else c.d.settings(history,h)
        _,s,m,sep = np.array(list(p.time_samples(h,panels,*params))).T
        a = m+np.array([0.,1.,-1.])[:,None]*s
        tracks.append([[a+i*s/c.SCALE[:,None]-j*sep for i in (1,-1)] for j in (0,1)])
    return times[0]+p.T,times[1]*(-p.RECOIL_MASS*p.G*p.MASS/p.HBAR),np.array(tracks)


def launches(key,count,seed):
    if key=="cold":
        return np.zeros((count,3)),np.zeros((count,3))
    sigma,v,rho,wait,drift = CLOUD[key]
    seq = qmc.Sobol(d=6,scramble=True,seed=seed).random_base2(int(np.log2(count))-1)
    g = ndtri(np.clip(seq,1.e-12,1-1.e-12))
    z = np.vstack((g,-g))
    u = v*(rho*z[:,:3]+np.sqrt(1-rho*rho)*z[:,3:])
    start = z[:,:3]*sigma+wait*u
    u[:,0] += drift
    return start*.001,u*.001


def integrate(history,position,key,seed,radial,angular,panels,count):
    t,w,track = paths(history,panels)
    a,b,mass = source(radial,angular)
    begin,velocity = launches(key,count,seed)
    assert len(begin)==count
    xyz = begin+np.array(ORIGIN[position])*.001
    out = np.empty((count,2,6,3))
    step = max(1,640000//(len(t)*len(a)))
    for offset in range(0,count,step):
        sl = slice(offset,offset+step)
        x,y,z = (xyz[sl,:,None]+velocity[sl,:,None]*t).transpose(1,0,2)
        r2 = (x[...,None]-a)**2+(y[...,None]-b)**2
        for i,j,k in product(range(6),range(2),range(3)):
            hi,lo = track[i,j,:,k]
            out[sl,j,i,k] = (potential(r2,z+hi,mass)-potential(r2,z+lo,mass))@w
    return out,begin+velocity*(2*p.T),velocity


def detect(raw,weights):
    on = (np.exp(1j*raw)*weights[:,:,None,None]).mean(axis=0)
    off = weights.mean(axis=0)
    assert np.min(np.abs(off))>1.e-10
    change = np.angle(on/off[:,None,None])
    return (change[0]-change[1])*c.SCALE


def read(history,position,key,seed,grid):
    raw,end,v = integrate(history,position,key,seed,*grid)
    one = np.ones((len(v),2))
    beam = np.sum(end[:,:2]**2,axis=1)
    models = dict(open=one,wide=one*np.exp(-beam[:,None]/(2*.005**2)),
                  tight=one*np.exp(-beam[:,None]/(2*.00175**2)),
                  velocity=one*np.exp(-v[:,2:3]**2/(2*.001**2)))
    for sign,label in ((-1,"left"),(1,"right")):
        mask = np.exp(-(beam+.002**2-2*sign*.002*end[:,0])/(2*.002**2))
        models[label] = one*mask[:,None]
        models[label+"near"] = np.column_stack((mask,one[:,0]))
        models[label+"phase"] = one*np.exp(1j*sign*end[:,:1]/.004)
        models[label+"curve"] = one*np.exp(1j*sign*beam[:,None]/(.005**2))
    return {name:dict(phase=detect(raw,weights).tolist(),throughput=abs(weights).mean(0).tolist(),
                      coherence=abs(weights.mean(0)).tolist()) for name,weights in models.items()}


def trial(k):
    grid,h,pos,kind,seed = k.split("_")
    return read(h,pos,kind,int(seed),METHOD[grid])


def compare(rows):
    results = {}
    for h,pos,kind in product(HISTORY,ORIGIN,list(CLOUD)[1:]):
        tag = "_".join((h,pos,kind))
        sets = [[rows[f"{grid}_{tag}_{seed}"] for seed in SEED] for grid in METHOD]
        for gate in sets[0][0]:
            coarse,fine = np.array([[r[gate]["phase"] for r in repeats] for repeats in sets])
            value = fine.mean(0)
            s = c.score(value)
            results[tag+"/"+gate] = dict(worst=s["worst"],all=s["all"],lost=s["lost"],
                upper=float(value[5,1]),switch=s["switch"][8],split=float(abs(fine[0]-fine[1]).max()),
                refine=float(abs(coarse.mean(0)-value).max()),
                min_coherence=float(min(min(q[gate]["coherence"]) for q in sets[1])))
    best = {}
    for gate in ("open","wide","tight","velocity","all"):
        for region in ("axis","inside","any"):
            keys = [k for k in results if (gate=="all" or k.endswith("/"+gate)) and
                    (region=="any" or ("_axis_" in k if region=="axis" else "_clear_" not in k))]
            best[gate+"/"+region] = {q:min(keys,key=lambda k:abs(results[k][q])) for q in
                                     ("worst","all","switch")}
    return dict(results=results,best=best,passing=[k for k,v in results.items() if not v["lost"]],
                flags=[k for k,v in results.items() if max(v["refine"],v["split"])>.001])


if __name__=="__main__":
    c.dispatch("world-cloud",PARTS,FILES,trial,compare)
