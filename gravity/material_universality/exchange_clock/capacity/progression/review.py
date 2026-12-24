"""One report, preserving the distinct calibration rules of the seven studies."""
import json
from pathlib import Path
import sys

from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict

HERE = Path(__file__).parent


def summarize(results):
    from .star import LAWS, CASES
    from .revisit import ATOMS
    h = results["progress-revisit"]
    angular = {}
    for atom in ATOMS:
        a = h["atoms"][atom]
        lines = {}
        for label,info in a["comparisons"].items():
            old = info["rows"][0]
            z = info["rows"][-1]
            lines[label] = dict(start=old,limit=z,maximum_difference_2048=info["maximum_step"][-2])
        angular[atom]=lines
    e = results["progress-echo"]
    pulses = []
    for row in e["outcomes"]:
        vals = row["rows"]
        if vals[0]["coefficient"]!=0:
            raise ValueError("lost empty control")
        pulses.append(dict(config=row["config"],balance=row["balance"],resolution_ns=row["change_ns"],
            no_load=vals[0],nominal_both=[z["coefficient"] for z in vals if
                abs(z["signed"][0])<=2 and abs(z["signed"][1])<=8],
            any_rate_draw=[z["coefficient"] for z in vals if z["boxes"]["2"]["both"]]))
    v = results["progress-vibration"]
    walks = {k:dict(point=z["point"],penalty=z["relative_worst"],intersection=z["intersections"],
              levels=[dict(n=x["levels"],score=x["score"],excitation=x["excitation"]) for x in z["predictions"]])
             for k,z in v["selection"].items()}
    stellar = {}
    for case in CASES:
        ref = results["progress-star-0"]["panels"][case]
        levels = {}
        for i in range(4):
            panel = results["progress-star-"+str(i)]["panels"][case]
            if any(panel[k]!=ref[k] for k in ("measured","errors","covariance")):
                raise ValueError("different stellar observations")
            for law in LAWS:
                if law not in panel:
                    continue
                z = panel[law]
                info = {k:z[k] for k in ("n","scored","missing","worst_kms","spread")}
                if z["scored"]:
                    info.update(tails={k:z["scores"][k]["tail"] for k in ("joint","astrometry","spectra")},
                                passed=z["passed"],conditional95=z["conditional95"])
                levels[law] = info
        if set(levels)!=set(LAWS):
            raise ValueError("clock missing")
        stellar[case]=levels
    return dict(hydrogen=angular,flux=h["flux"],pulses=pulses,walks=walks,stellar=stellar)


def collect():
    manifest = json.loads((HERE/"studies.json").read_text())
    out,receipts = {},{}
    for item in manifest["studies"]:
        name = item["study"]
        tag = name.split("-")[1]
        path = Path("/parents")/(item["score"]+".json")
        d = json.loads(path.read_bytes())
        r = d["run"]
        if (r["id"]!=item["score"] or r["revision"]!=item["revision"]
                or r["status"]!="completed" or r["recipe"]!=name+"-score"
                or not verified_steps(r,d["receipts"])):
            raise ValueError("wrong report "+name)
        out[name]=d["files"][tag+".json"]["data"]
        if len(out[name]["inputs"])+1!=item["total"]:
            raise ValueError("missing inputs "+name)
        receipts[name]=dict(item,sha256=sha(path))
    if len(receipts)!=7:
        raise ValueError("expected seven reductions")
    evidence("review",dict(summarize(out),sources=receipts))


def exercise():
    # Synthetic packet shapes test serialization and the complete reviewer only.
    from itertools import product
    from unittest.mock import patch
    import numpy as np
    from . import star as s, vibration as v, echo as e, revisit as h

    def bundle(i,name,value):
        return dict(block=str(i)),{name+".json":value}
    samples = {}
    trials = ((0.,"off",0.),(.03,"spin",.02),(.03,"shared",.02))
    with patch.object(v,"GRID",((12.5,.04),)), patch.object(v,"TRIAL",trials):
        samples["progress-vibration"] = v.reduce([bundle(0,"vibration",v.packet(0,trials))])
    values = [[i,j,0.,18.,0.,0.,0.,-14.,0.,0.,0.] for i,j in product(range(256),range(len(e.K)))]
    with patch.object(e,"GRID",e.GRID[:16]):
        samples["progress-echo"]=e.reduce([bundle(i,"echo",
            dict(block=i,config=cfg,rows=values[176*i:176*(i+1)],balance=0.,calibrations=[],
                 change_ns=0.,change_nv=0.)) for i,cfg in enumerate(e.GRID)])
    with patch.object(h,"ATOMS",("H7",)),patch.object(h,"GRID",(("H7",5,12,"s"),("H7",5,13,"s"))), \
         patch.object(h,"SECTORS",(5,)),patch.object(h,"MODES",("s",)),patch.object(h,"ORDER",(1,16,0)):
        samples["progress-revisit"]=h.reduce([bundle(i,"revisit",h.packet(i,h.ORDER)) for i in (0,1)])
        with patch.object(s,"CASES",{"primary":4}),patch.object(s,"GRID",tuple(("primary",i) for i in range(4))):
            a=s.joint.configuration("primary")
            measured=s.joint.observed(a)
            rng=np.random.default_rng(20261219)
            for pair in range(4):
                packets=[]
                for i in range(4):
                    by_name={law:dict(pred=measured.tolist(),base={},worst=0.,
                             errors=rng.normal(size=(s.SIZE,len(measured))).tolist()) for law in s.PAIRS[pair]}
                    packets.append(bundle(i,"star",dict(case="primary",results=by_name,block=i,index=i)))
                samples["progress-star-"+str(pair)]=dict(panels=s.reduce(packets,pair))
            test = summarize(samples)
            if len(test["stellar"]["primary"])!=8 or test["flux"]>1e-7:
                raise ValueError("combined check failed")
    json.dumps(samples,allow_nan=False)
    json.dumps(test,allow_nan=False)
    evidence("checks", dict(reductions=7,mode="synthetic and reduced grids only"))


if __name__=="__main__":
    (exercise if sys.argv[1]=="test" else collect)()
    verdict("diagnostic")
