"""Paired checks on the three on-axis settings that passed the calibration screen."""
import json
from itertools import product
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import common as c, steer

HERE = c.HERE
FILES = ("isolate.py","steer.py","common.py","steer_results.json","coupled_results.json",
         "review_coupled.json","review_steer.json")


def timing():
    # Cross the two mechanical changes, holding the narrow midpoint prescription fixed.
    # Integrate the axial radial coordinate analytically, without the previous spline.
    z,w = np.polynomial.legendre.leggauss(16)
    def field(distance):
        def sample(h):
            return 1/(np.hypot(distance-h,c.p.INNER)+np.hypot(distance-h,c.p.OUTER))
        return sum(weight*sample(y*c.p.HEIGHT/2) for weight,y in zip(w,z))
    old = json.loads((HERE/"steer_results.json").read_text())["checks"]
    result = {}
    for pair,kick in product((0,2500),repeat=2):
        separation = steer.baseline("brake",pair*1.e-6)
        g = steer.flight("nominal",kick*1.e-6,"mid",160)
        q = steer.measure((*g[:-1],separation),field,0.,np.zeros((1,2)))[0]
        s = c.score(q)
        if not pair or pair==kick:
            name = ("brake" if pair else "nominal")+f"_{kick}_mid_fine"
            np.testing.assert_allclose(s["pull"],old[name]["control"],rtol=0.,atol=2.e-6)
        result[f"{pair}/{kick}"] = dict(base=separation,score=s,upper=s["phase"][21],
            pull=s["pull"][21],last=s["raw_pull"][8][1])
    return result


def selection():
    old = json.loads((HERE/"coupled_results.json").read_text())
    review = json.loads((HERE/"review_coupled.json").read_text())["result"]
    records,ids = parents("world-coupled-run")
    assert len(records)==4 and all(old["inputs"][k]==v for k,v in ids.items())
    data = {}
    for pars,packet in records:
        payload = packet["reading.json"]
        assert payload["parameters"]==pars and payload["sources"]==old["sources"]
        stem,seed,mesh = pars["part"].rsplit("_",2)
        assert stem=="main_axis_long"
        data[mesh,seed] = payload["row"]["readings"]
    assert len(data)==4
    result = {}
    for design in ("pair","single"):
        def calc(bias,mode):
            key = f"central/{bias}/{design}/open/{mode}"
            samples = [data[grid,seed][key] for grid,seed in
                       product(("low","fine"),("3901","4211"))]
            a,b,u,v = np.array([s["phase"] for s in samples])
            mean = (u+v)/2
            score = c.score(mean)
            passed = (stem+"/"+key in review["groups"]["axis"]["successful"])
            assert passed==(mode=="near")
            return mean,dict(score=score,amplitude=min(x["coherence"] for x in samples),
                  variation=float(max(abs(u-v).max(),abs(mean-(a+b)/2).max())),
                  upper=score["phase"][21],last=score["raw_pull"][8][1])
        a,nominal = calc(0,"common")
        b,common = calc(-2,"common")
        d,changed = calc(-2,"near")
        # A change in the removed-source denominator alone adds the same phase at all heights.
        step = (d-b)/c.SCALE
        np.testing.assert_allclose(step,np.tile(step[0],(6,1)),atol=1.e-10)
        np.testing.assert_allclose(step[:,1],step[:,2],atol=1.e-10)
        result[design] = dict(nominal=nominal,common=common,near=changed,
            delta_selected=float(b[5,1]-a[5,1]),source_change=float(d[5,1]-b[5,1]),
            physical_mrad=(step[0]*1000).tolist())
    return result,ids


if __name__=="__main__":
    opt,inputs = selection()
    repeat = c.YRAW[-2:,1]
    error = c.ERAW[-2:,1]
    allowed = np.column_stack((repeat-2*error,repeat+2*error))
    evidence("summary",dict(sources={name:sha(HERE/name) for name in FILES},
             inputs=inputs,selection=opt,timing=timing(),repeat=allowed.tolist(),
             separation=float(allowed[0,0]-allowed[1,1])))
    verdict("diagnostic")
