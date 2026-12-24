"""Declared preparations and exposures. Sector weights come from the same trapped Hamiltonian."""
import itertools
import json
from pathlib import Path
import sys
import time
import unittest
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq
import rip_queue
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from ... import environment
from ....tube import camera
from ...... import pump, trials
from . import dynamics as c

# Fig S3c. Measured points in tenths of a cycle, pixel centres and half lengths.
S3=((514,11),(515,24),(465,23),(432,28),(437,27),(407,24),(405,23),
    (391,23),(340,22),(339,28),(286,29),(285,54),(325,32),(300,43),
    (235,50),(171,36),(193,43),(148,45),(102,23),(144,30),(118,32))
# Fig S11. Pixel columns shared between trap settings. A few bars intersect markers.
S11=((153,431,14,431,7),(193,403,11,414,23),(236,350,13,376,27),
     (281,351,17,343,16),(327,309,28,310,25),(374,265,21,296,26),
     (421,245,10,269,20),(468,215,19,263,18),(514,158,18,227,22),(557,164,7,219,21))
EXTRAS=("trace","literal","weak","strong")
PREPS={"equal":(1.2,(10,20)),"ten":(1.2,(10,)),"twenty":(1.2,(20,)),
       "cool":(.9,(10,20)),"warm":(1.5,(10,20))}
WIDTH=4
KEEP=48
COUNT=72


def samples(drive):
    if drive in ("trace","literal"):
        return [i/10 for i in range(len(S3))]
    if drive in ("weak","strong"):
        return [0.]+[2+(x-198.5)*8/(537.-198.5) for x,*_ in S11]
    return list(range(7 if drive in pump.READINGS else 3))


def observations(drive):
    if drive in ("trace","literal"):
        return [((514-y)*2/428,err*2/428) for y,err in S3]
    if drive not in ("weak","strong"):
        raise ValueError("not a trace")
    i=1 if drive=="weak" else 3
    return [(0.,None)]+[(2+(395.-row[i])*8/(395.-131.5),row[i+1]*8/(395.-131.5)) for row in S11]


def config(drive,level):
    if drive in ("trace","literal"):
        duration,s,l=50. if drive=="trace" else 50/pump.RATE,20.,26.
    elif drive in ("weak","strong"):
        duration,s,l=50.,20.,36.
    elif drive in pump.READINGS:
        duration,s,l=50.,*environment.transfer.DEPTHS[drive]
    else:
        duration,s,l=float(drive),30.,30.
    if level not in ("main","time","fine","wide","zero","projected","thin","weaktrap","timing","inverse"):
        raise ValueError("setting")
    trap=.15
    if drive in ("weak","strong") or level=="weaktrap":
        trap=(500 if drive=="strong" else 140)*2*np.pi/(1000*pump.RATE)
    if level=="timing":
        from .... import two
        duration=two.point(drive)["x_ms"]
    n,h,p=(20,14,6) if level=="fine" else (16,10,4)
    r=32 if level=="wide" else (16 if drive=="strong" else 24)
    return dict(n=n,h=h,p=p,r=r,trap=trap,s=s,l=l,duration=duration,
                offset=0. if level=="zero" else None,sign=-1 if level=="inverse" else 1,
                local=.15 if level=="time" else .30,wave=1536 if level=="time" else 768)


def divide(E,width):
    bounds=[0]
    for j in range(width,KEEP+1,width):
        while j<len(E) and E[j]-E[j-1]<1.e-6:
            j+=1
        bounds.append(j)
    if max(bounds)>=len(E) or min(np.diff(bounds))<1:
        raise ArithmeticError("unresolved multiplet")
    return list(zip(bounds[:-1],bounds[1:]))


def occupation(E,N,T,cut,dimension):
    mu=brentq(lambda y:expit((y-E)/T).sum()-N,E[0]-200,E[-1]+200)
    w=expit((mu-E)/T)
    # Upper estimate with all omitted levels beyond COUNT at the last retained energy.
    tail=(w[cut:].sum()+(dimension-len(w))*w[-1])/N
    return w[:cut],float(tail)


def read(drive,y):
    if drive in pump.READINGS and len(y)==6:
        return trials.fitted(np.array(y))
    if drive not in EXTRAS and len(y)==2:
        return float(y[-1]*.5)
    raise ValueError("wrong exposure")


def measure(drive,y):
    return environment.measured(drive,float(y))


def build(q,k,level):
    def make(l):
        return c.grid(q["n"],q["h"],q["r"],q["p"],k,q["trap"],q["s"],l,offset=q["offset"])
    g=make(q["l"])
    if level=="projected":
        # One physical depth across twists. Use the zero-twist ground-mode overlap.
        ref=c.grid(q["n"],q["h"],q["r"],q["p"],0.,q["trap"],q["s"],q["l"])
        g=make(q["l"]/ref.eta)
    if level=="thin":
        raise ValueError("use the archived finite one-dimensional control")
    return g


def sector(drive,level,law,twist,block):
    then=time.monotonic()
    q=config(drive,level)
    g=build(q,float(twist)*np.pi,level)
    E,U,meta=c.prepare(g,KEEP+3,COUNT)
    bounds=divide(E,WIDTH)
    lo,hi=bounds[int(block)]
    if hi>U.shape[2]:
        raise ArithmeticError("multiplet beyond launch")
    launch=time.monotonic()
    y=c.evolve(g,E[lo:hi],U[:,:,lo:hi],q["duration"],samples(drive)[1:],law,q[law],q["sign"])
    solve=time.monotonic()
    # Store per-mode pixel counts. Sum over the ensemble before any Gaussian fit.
    density=y.pop("density")
    profiles={}
    for name,blur,shift,broad in (("normal",3.,0.,False),("left",3.,-.35,False),
                                  ("right",3.,.35,False),("broad",3.,0.,True)):
        a=density.transpose(0,2,1).reshape(-1,len(g.z))
        frame=camera.project(g.z,a,blur,shift,as_sigma=broad)
        profiles[name]=np.asarray(frame["counts"]).reshape(len(density),hi-lo,-1).tolist()
    return dict(drive=drive,level=level,law=law,twist=twist,block=block,config=q,
                E=E.tolist(),interval=[lo,hi],info=meta,profiles=profiles,depth=g.l,
                mass=density.sum(1).tolist(),edge=density[:,abs(g.z)>g.r-2].sum(1).tolist(),
                first=np.einsum("tzj,z->tj",density,g.z).tolist(),
                action=y["centres"].tolist(),side=y["side"].tolist(),phase=y["phase"],
                error=y["error"],steps=y["steps"],init_s=launch-then,solve_s=solve-launch)


def unpack(drive,level,law,items,*,expected_config=None):
    q=config(drive,level) if expected_config is None else expected_config
    E=np.array(items[0]["E"])
    ranges=divide(E,WIDTH)
    if len(items)!=len(ranges):
        raise ValueError("lost modes")
    for j,(b,y) in enumerate(zip(ranges,items)):
        if (tuple(y["interval"])!=b or y["config"]!=q or y["law"]!=law or
                y["phase"]!=items[0]["phase"] or y["block"]!=str(j)):
            raise ValueError("sector mismatch")
        np.testing.assert_allclose(E,y["E"],rtol=0.,atol=2.e-7)
    a={k:np.concatenate([y[k] for y in items],axis=1) for k in ("mass","first","action","edge","side")}
    a.update({k:np.concatenate([y["profiles"][k] for y in items],axis=1) for k in items[0]["profiles"]})
    if any(v.shape[:2]!=(len(samples(drive)),ranges[-1][1]) for v in a.values()):
        raise ValueError("frame size")
    result={}
    for key,(T,pops) in PREPS.items():
        occ=[occupation(E,N,T,ranges[-1][1],items[0]["info"]["dimension"]) for N in pops]
        w=np.mean([p for p,t in occ],axis=0)
        result[key]=dict(data={k:np.einsum("j,tj...->t...",w,x) for k,x in a.items()},
                         tail=max(t for p,t in occ),weight=w.sum())
    return result


def display(drive,groups,prep):
    packs=[g[prep] for g in groups]
    obs={k:np.mean([p["data"][k] for p in packs],axis=0) for k in packs[0]["data"]}
    weight=np.mean([p["weight"] for p in packs])
    def fit(name):
        shift={"left":-.35,"right":.35}.get(name,0.)
        frame=camera.fit(dict(pixels=np.arange(-12,13)+shift,counts=obs[name],mass=obs["mass"],first=obs["first"]))
        a=np.array(frame["fitted_centres_px"])
        return (a-a[0])/camera.PIXEL,frame
    y,frame=fit("normal")
    mu=obs["first"]/obs["mass"]
    mu-=mu[0]
    action=(obs["action"]-obs["action"][0])/weight
    packet=dict(image=y.tolist(),moment=mu.tolist(),action=action.tolist(),
                width=frame["width_px"],width_ok=bool(abs(frame["width_px"]-3.7)<=.5),
                fit_residual=frame["fit_residual_norm"],max_edge=float(np.max(obs["edge"]/obs["mass"])),
                tail=max(p["tail"] for p in packs),side=(obs["side"]/weight).tolist())
    if drive in EXTRAS:
        packet["residuals"]=[dict(observed=a,error=b,signed=t-a,z=None if b is None else (t-a)/b)
                             for t,(a,b) in zip(y,observations(drive),strict=True)]
    else:
        main=read(drive,y[1:])
        packet.update(score=measure(drive,main),raw_score=measure(drive,read(drive,mu[1:])),
                      action_value=read(drive,action[1:]),camera_effect=main-read(drive,mu[1:]),
                      alternatives={k:read(drive,fit(k)[0][1:]) for k in ("left","right","broad")})
    return packet


def combine(drive,level,law,twists,items):
    partitions=[[items[twist,str(i)] for i in range(KEEP//WIDTH)] for twist in twists]
    groups=[unpack(drive,level,law,g) for g in partitions]
    flat=sum(partitions,[])
    if len({tuple(y["phase"]) for y in flat})!=1:
        raise ValueError("unmatched phase")
    return dict(cases={p:display(drive,groups,p) for p in PREPS},
                twists={t:display(drive,[g],"equal") for t,g in zip(twists,groups)},
                depth=flat[0]["depth"],phase=flat[0]["phase"],steps=flat[0]["steps"],
                error=max(y["error"] for y in flat),residual=max(y["info"]["residual"] for y in flat))


def score(name):
    packets,hashes=parents(name)
    grid=json.loads((Path(rip_queue.__file__).parent/"studies"/(name+".json")).read_text())["stages"][0]["grid"]
    axes=[grid[k] for k in ("drive","level","law","twist","block")]
    data={}
    for p,files in packets:
        a=files["cloud.json"]
        key=tuple(p[k] for k in ("drive","level","law","twist","block"))
        if key in data or any(p[k]!=a[k] for k in p):
            raise ValueError("sector mismatch")
        data[key]=a
    if set(data)!=set(itertools.product(*axes)):
        raise ValueError("missing trial")
    out={}
    for d,l,m in itertools.product(*axes[:3]):
        g={(k,j):data[d,l,m,k,j] for k,j in itertools.product(*axes[3:])}
        out.setdefault(l,{}).setdefault(d,{})[m]=combine(d,l,m,axes[3],g)
    return dict(rows=out,inputs=hashes)


def checks():
    from . import test_detector
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_detector)).wasSuccessful():
        raise AssertionError("exposure rules")


if __name__=="__main__":
    if sys.argv[1]=="run":
        evidence("cloud",sector(*sys.argv[2:]))
    else:
        checks()
        evidence("summary",score(sys.argv[2]))
    verdict("diagnostic")
