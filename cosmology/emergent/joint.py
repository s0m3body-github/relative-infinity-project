"""Audit the archived rows and the finite-box test without changing a trajectory."""
import json
from math import log2
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import reconstruct as m,universal as u,carrier as c


def audit():
    root = u.HERE
    old,fall,prior = [json.loads((root/f).read_bytes()) for f in
                      ("ruler_results.json","force_results.json","history_results.json")]
    if old["flags"]!=["tests"] or fall["flags"] or prior["flags"]:
        raise ValueError("unexpected prior decision")
    for k,v in m.SOURCES.items():
        if k!="test_reconstruct.py" and old["sources"][k]!=v:
            raise ValueError("wave source changed")
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_reconstruct"))
    checks = []
    for n in c.MESH:
        s = c.initial(n,"base","low",1.,.5)
        s.unit = np.exp(2j*np.pi*s.x/c.LENGTH)
        q = c.charge(s)
        a = np.array(c.ANGLES["base"])
        for lengths in (1,2):
            if lengths==2:
                s.x = np.arange(-48*n,48*n)/n
                s.unit = np.exp(2j*np.pi*s.x/96)
                s.z = np.stack([c.profile(s.x,x,.9,.9) for x in a])
                s.phi = np.full_like(s.x,-.1)
                q = c.charge(s)
            first,second = [m.read(s,z) for z in (q,4*a)]
            ratio = (1-np.cos(.9*a))/(1-np.cos(.9*q/4))
            checks.append(dict(n=n,length=48*lengths,missing=(4*a-q).tolist(),
                old=(first["ruler"]-first["frozen"]).tolist(),
                corrected=(second["ruler"]-second["frozen"]).tolist(),
                residual=(first["ruler"]/first["frozen"]-ratio).tolist()))
    joint = {}
    for key,eta in u.ETAS.items():
        k = format(eta,"g")
        rows = old["groups"][f"base_low_{k}_mid"]
        x = rows["96"]
        measures = {}
        for mode in u.MODES:
            f = fall["contrasts"][f"{key}_{mode}_weak"]
            measures[mode] = dict(prediction=f["fine"]["prediction"],clock=f["fine"]["clock"],
                impulse=f["fine"]["momentum"],delta=f["delta"]["momentum"],
                X=f["fine"]["X"],amount=f["fine"]["amount"])
        joint[k] = dict(contrast=measures,ratio=x["at_peak"],clock_errors=x["clock_error"],
                      clock_shift=abs(rows["48"]["at_peak"]["observed"]-x["at_peak"]["observed"]),
                      radar=x["growth"],delta=[abs(y-z) for y,z in zip(x["growth"],rows["48"]["growth"])],
                      acceleration=x["detectors"][3],echoes=x["independent"],measured=x["echoes"])
    all_cases = [v[str(n)] for v in old["groups"].values() for n in c.MESH]
    worst = max(x["replay"] for x in all_cases if "replay" in x)
    pair = prior["groups"]["pair_12_rest_0_mid"]
    a,b,d = [-pair[str(n)]["at96"] for n in c.MESH]
    power = log2((a-b)/(b-d))
    agreement = (tests.wasSuccessful() and worst<1.e-9 and
                 all(max(abs(y) for y in z["corrected"]+z["residual"])<1.e-13 for z in checks))
    return dict(ok=agreement,tests=tests.testsRun,old_flags=old["flags"],
        inputs={k:sha(root/k) for k in ("joint.py","test_reconstruct.py","ruler_results.json",
               "force_results.json","history_results.json")},checks=checks,
        max_replay=worst,joint=joint,order=power,extrapolated=d+(d-b)/(2**power-1),
        fixed_second_order=d+(d-b)/3,corrected_profile_only=True)


if __name__=="__main__":
    row = audit()
    evidence("summary",row)
    verdict("diagnostic" if row["ok"] else "gap")
