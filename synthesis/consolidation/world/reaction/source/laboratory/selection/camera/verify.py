"""Audit rounded unitary reference probabilities and replay the recorded bound bins."""
import json
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import pulse
from . import envelope as m


def audit():
    prior = json.loads((m.HERE/"envelope_results.json").read_bytes())
    original = prior["sources"]
    for k,digest in m.SOURCES.items():
        if k!="test_envelope.py":
            assert original[k]==digest
    data,ids = collect("world-camera-envelope-run",m.GRID,lambda r:r["sources"]==original)
    assert ids==prior["inputs"]
    pts = json.loads((m.HERE.parent/"count_results.json").read_bytes())["observations"]
    summary = {}
    for mode,(_,density,n) in m.PROFILES.items():
        bins = np.concatenate([np.asarray(data[f"{mode}_{i}",]["row"]["bins"]) for i in range(n)],axis=2)
        assert np.all(bins[:,0]<=bins[:,1])
        summary[mode] = m.evaluate(bins,density,pts)
    def changes(a,b):
        if isinstance(a,dict):
            assert a.keys()==b.keys()
            return max(changes(v,b[k]) for k,v in a.items())
        if a is None:
            assert b is None
            return 0.
        return abs(a-b)
    maximum = changes(json.loads(json.dumps(summary)),prior["results"])
    tests = m.run("tests")
    flags = [] if tests["ok"] else ["tests"]
    if maximum>1.e-12:
        flags.append("replay discrepancy")
    excess = []
    for area,w in ((m.pi,60),(m.pi,300),(m.pi/2,30)):
        lo,hi = m.enclose(np.linspace(0,1.5,65),area,w,96)
        x = np.linspace(0,1.5,129)
        a,b = pulse.pulse(x*.001,area,w,1536)
        norm = abs(a)**2+abs(b)**2
        for j in range(64):
            for i in range(2*j,2*j+3):
                y = float(np.abs(b)[i]**2)
                if y>hi[j] or y<lo[j]:
                    excess.append(dict(width=w,velocity=x[i],bin=j,raw=y,norm=norm[i],
                                       normalized=y/norm[i],lo=lo[j],hi=hi[j]))
                    if hi[j]!=1 or abs(y-1)>1.e-11 or not lo[j]<=y/norm[i]<=hi[j]:
                        flags.append("raw")
    return dict(inputs=ids,sources=m.SOURCES|{k:sha(m.HERE/k) for k in ("verify.py","envelope_results.json")},
                original=original,tests=tests,flags=flags,raw_excursions=excess,results=summary,
                maximum_absolute_replay_difference=maximum)


if __name__=="__main__":
    z = audit()
    evidence("summary",z)
    verdict("diagnostic" if not z["flags"] else "gap")
