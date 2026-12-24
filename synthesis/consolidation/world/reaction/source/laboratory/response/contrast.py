"""Recheck the original finite meshes with two round coefficients and no optimizer."""
import json
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import mixture as m

HERE = Path(__file__).parent
PREVIOUS = json.loads((HERE/"mixture_results.json").read_text())


def verify(q):
    # Only the grid endpoint assertion was corrected. Also require the exact prior
    # parent digests from the original reduction, including the failed test.
    return (q["sources"].keys()==m.SOURCES.keys() and
            all(q["sources"][k]==v for k,v in m.SOURCES.items() if k!="test_mixture.py"))


def audit(rows,mesh):
    # Use only the arm contribution and the two moving cylinder layers.
    def select(field):
        s = np.array(rows[mesh+"_s_5_1"][field])
        f = sum(np.array(rows[f"{mesh}_f_{i}"][field]) for i in range(8))
        return f,s
    f,s = select("signed")
    fc,sc = select("absolute")
    nominal,sigma = m.transfer.analyse.published_transfer()
    observed = m.transfer.analyse.MEASURED
    r = m.D["standard"]["nominal"][21]
    target = r["observed"]+2*np.hypot(r["se"],r["local_position_se"])
    # The constant ellipse term stays outside the common gravitational multiplier.
    fixed = .000007
    bottom = observed-2*sigma-fixed
    florence = nominal-fixed-f[1:-1]
    stanford = r["local"]-s[1:-1]
    contrasts = {}
    for name,k in (("two_thirds",2/3),("eleven_sixteenths",11/16)):
        weights = fc+k*sc
        curvature = np.diff(weights,n=2)
        assert np.min(curvature)>-m.ROUND
        # A looser bound than the optimized study. For each cell, at least
        # one secant term has coefficient <= 1/2. Use a uniform global limit.
        pad = float(max(curvature)/2+(1+k)*m.ROUND)
        val = florence-k*stanford
        upper = float(max(val)+pad)
        lhs = float(bottom-k*target)
        gap = lhs-upper
        contrasts[name] = dict(k=k,minimum=lhs,maximum=upper,pad=pad,
                               knot_max=float(max(val)),mm=float(m.MM[val.argmax()]),
                               gap=gap,necessary=lhs/upper,required_stanford=gap/k,
                               required_florence=gap,required_raw=gap/(13*k))
    return dict(target_max=float(target),florence_min=float(bottom),contrasts=contrasts)


def main():
    parents,ids = collect("world-mixture-run",m.GRID,verify)
    assert ids==PREVIOUS["inputs"]
    rows = {k:v["row"] for (k,),v in parents.items()}
    tests = m.run("tests")
    flags = [] if tests["ok"] else ["endpoint"]
    assert PREVIOUS["flags"]==["tests"]
    reports = {}
    for mesh in m.MESH:
        q = audit(rows,mesh)
        reports[mesh] = q
        if any(z["gap"]<=0 for z in q["contrasts"].values()):
            flags.append(mesh+"/gap")
        for key,z in PREVIOUS["results"][mesh]["cases"].items():
            if not z["excludes_unit"] or (not key.endswith("/upper") and z["possible_single"]):
                flags.append(mesh+"/"+key)
    return dict(inputs=ids,sources=m.SOURCES|{k:sha(HERE/k) for k in
                ("contrast.py","mixture_results.json")},tests=tests,flags=flags,results=reports)


if __name__=="__main__":
    z = main()
    evidence("summary",z)
    verdict("gap" if z["flags"] else "diagnostic")
