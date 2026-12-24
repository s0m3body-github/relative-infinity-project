"""Audit the second publication of Karski's walk and the pulse convention."""
from pathlib import Path
import unittest

import numpy as np

from .. import vibration as v
from rip_queue.science import evidence, verdict

HERE = Path(__file__).parent
OBS = v.t.OBS["4B"]
ERR = v.BAR["4B"]
# Thesis Fig. 5.1b. Marker centre and radius, in vector graphics units.
RAMSEY = (6110.039062-5974.335938)/(7328.359375-5974.335938)
RADIUS = (6132.617188-6110.039062)/(7328.359375-5974.335938)


def compare(p):
    p = np.asarray(p)
    pull = (p-OBS)/ERR
    return dict(p=p.tolist(), signed=(p-OBS).tolist(), pull=pull.tolist(),
                missed=(np.flatnonzero(abs(pull)>2+1e-10)-6).tolist())


def curves():
    lines = (HERE/"figure66.txt").read_text().splitlines()
    def above(line):
        return [float(z.split()[1]) for z in line.split(" L ")]
    bars = [above(z)[1] for z in lines[2:15]]
    if any(len(z)!=13 for z in (bars,above(lines[15]),above(lines[16]))):
        raise ValueError("Figure 6.6 axes")
    return {key: compare(.5*(np.asarray(heights)-5721.015625)/(7528.476562-5721.015625))
            for key,heights in zip(("measured","fit","inhomogeneous"),
                                   (bars,above(lines[15]),above(lines[16])))}


def transitions(op,w):
    prob = abs(op)**2
    joint = prob*w
    return dict(ground_any=float(1-prob[0,0]),ground_one=float(prob[1,0]),
                up=float(np.tril(joint,-1).sum()),down=float(np.triu(joint,1).sum()),
                thermal_change=float(1-np.trace(joint)))


def pulses():
    out = {}
    for key,pulse in (("archived",16.25),("duration_only",12.),("paper_maximum",12.5)):
        for mode,load in (("shared",.05),("spin",.05),("off",0.)):
            rows,width,_,_ = v.predict(pulse,.18,.015,mode,load,64)
            out[key if mode=="shared" else key+"_"+mode] = dict(
                pulse=pulse, counts=v.summary(rows,width)[-6:],
                long=compare(rows["long"]), short=compare(rows["short"]))
    return out


if __name__=="__main__":
    from . import test_protocol
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_protocol)).wasSuccessful():
        raise AssertionError("protocol replay")
    evidence("protocol",dict(curves=curves(),pulses=pulses(),ramsey=RAMSEY,
                             marker_radius=RADIUS, transitions={
                                 str(a):transitions(*v.modes(a,64)[:2]) for _,a in v.GRID[:14]}))
    verdict("diagnostic")
