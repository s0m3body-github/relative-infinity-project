"""Use the same measurements, signed errors and calibration mask in each diagnostic."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import distance as d
from ..balance import switch

HERE = Path(__file__).parent
p = d.p
OLD = switch.OLD
RUNS = switch.RUNS
H = np.array(switch.H)
R = np.searchsorted(H,[v["height"] for v in RUNS])
STAT = OLD["standard"]["nominal"]
Y,SE,POS,REF,REFPOS = [np.array([v[key] for v in STAT]) for key in
                        ("observed","se","local_position_se","reference","reference_position_se")]
PRIORITY = abs(REF-Y)<=2*np.hypot(SE,REFPOS)
REFERENCE = REF.reshape(-1,4)[:,:3]
_,YRAW,ERAW,_ = switch.inputs("corrected")
SCALE = np.array([1.,13.,13.])


def phases(mode):
    return np.array(OLD["results"][mode]["phase"]).reshape(-1,4)[:,:3]


BASE = phases("corrected")


def combined(triple):
    if triple.shape[-2:]==(6,3):
        triple = triple[...,R,:]
    assert triple.shape[-2:]==(9,3)
    # Subtract at each recorded run before pooling equal heights.
    ext = np.concatenate((triple,(triple[...,0:1]-triple[...,1:].mean(axis=-1,keepdims=True))),-1)
    w = 1/np.column_stack((ERAW**2,ERAW[:,0]**2+(ERAW[:,1:]**2).sum(axis=1)/4))
    return np.concatenate([np.sum(ext[...,R==i,:]*w[R==i],-2)/w[R==i].sum(0)
                           for i in range(6)],-1)


def pulls(triple,standard=False):
    return (combined(triple)-Y)/np.hypot(SE,REFPOS if standard else POS)


def switched(triple):
    a = triple[...,R,:] if triple.shape[-2]==6 else triple
    den = 13*a[...,0]-a[...,2]
    k = (a[...,1]-a[...,2])/np.where(abs(den)>1.e-12,den,np.inf)
    forecast = YRAW[:,2]+k*(13*YRAW[:,0]-YRAW[:,2])
    s = np.sqrt((13*k*ERAW[:,0])**2+((1-k)*ERAW[:,2])**2+ERAW[:,1]**2)
    return (forecast-YRAW[:,1])/s


def score(a,standard=False):
    v = combined(a)
    z = pulls(a,standard)
    fail = abs(z)>2
    raw = a[R] if a.shape==(6,3) else a
    return dict(phase=v.tolist(),residual=(v-Y).tolist(),pull=z.tolist(),
                raw_pull=((raw-YRAW)/ERAW).tolist(),switch=switched(a).tolist(),
                miss=np.flatnonzero(fail).tolist(),lost=np.flatnonzero(fail&PRIORITY).tolist(),
                worst=float(max(abs(z[PRIORITY]))),all=float(max(abs(z))))


def context():
    return dict(runs=RUNS,nominal=STAT,controls={k:score(phases(k)) for k in d.MODES},
                reference=score(REFERENCE,True),priority=np.flatnonzero(PRIORITY).tolist())


def tests(*names):
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k if "." not in k else k for k in names])
    z = unittest.TextTestRunner().run(suite)
    return dict(ok=z.wasSuccessful(),tests=z.testsRun)


def dispatch(name,parts,files,trial,reduce):
    sources = d.SOURCES | {k:sha(HERE/k) for k in
                           ("common.py","../distance_results.json","../balance/switch.py",*files)}
    if len(sys.argv)>1:
        key = sys.argv[1]
        assert key in parts
        row = trial(key)
        evidence("reading",dict(parameters=dict(part=key),sources=sources,row=row))
        verdict("diagnostic" if row.get("ok",True) else "gap")
    else:
        parents,ids = collect(name+"-run",dict(part=parts),lambda q:q["sources"]==sources)
        items = {k:v["row"] for (k,),v in parents.items()}
        flags = [k for k,v in items.items() if not v.get("ok",True)]
        result = reduce(items)
        flags.extend(result.pop("flags",[]))
        evidence("summary",dict(sources=sources,inputs=ids,flags=flags,original=context(),**result))
        verdict("gap" if flags else "diagnostic")
