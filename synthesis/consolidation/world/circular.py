"""Feed the sealed optical preparations to the reduced circular orbit."""
from collections import Counter, defaultdict
from fractions import Fraction as F
import json
from pathlib import Path

from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from simulator import world
from synthesis.relativity.individual.tide import coverage, optical, source

HERE = Path(__file__).parent
r = optical.r
m = optical.m


def reduced(state,spin,coefficients):
    a,b,p,q,_ = state
    masses = (a*r.EC.T_SUN,b*r.EC.T_SUN)
    orbit = world.Orbit(*masses,r.P)
    moment = sum(k*u*(radius*r.EC.R_SUN_SECONDS)**2
                 for k,u,radius in zip(coefficients,masses,(p,q),strict=True))
    return orbit.rate(spin*moment)*1.e12


def history():
    prior = coverage.read("result.json")
    if not coverage.brown_pass(prior):
        raise ValueError("lost registered controls")
    base = prior["original"]["original"]
    inputs = {k:v["bounds"]["state"] for k,v in prior["inputs_by_calibration"].items()}
    v = base["witness"]
    inputs["broad_only"] = [*v["masses"],*v["radii"],84.4]
    lo,hi = r.band()
    result = {}
    for key,state in inputs.items():
        rows = []
        for spin in (0,.25,.5,.75,1):
            value = reduced(state,spin,(.2,.2))
            full = source.circular(r.P,state[:2],state[2:4],spin)
            if abs(full["tidal"]-value)>1.e-10:
                raise ArithmeticError("fixed point")
            clocks = r.clocks(value)
            if clocks["eleven"]["joint_square"]<=clocks["eleven"]["threshold"]:
                raise ArithmeticError("journal control")
            rows.append(dict(spin=spin,rate=value,residual=value-prior["original"]["observed"],
                       survey=lo<=value<=hi,clocks=clocks,frozen=full["fixed"],
                       old_survey=lo<=full["fixed"]<=hi,tidal=full["tidal"]))
        result[key] = dict(state=state,trials=rows)
    for k,t in (("inherited","prior_prompt_witness"),("broad_only","witness")):
        row = result[k]["trials"][0]
        if (abs(row["rate"]-base[t]["reference"])>1.e-10 or
            abs(row["frozen"]-base[t]["rate"])>1.e-10):
            raise ArithmeticError(k)
    if (not all(x["survey"] for x in result["inherited"]["trials"]) or
        any(x["survey"] for x in result["central"]["trials"])):
        raise ArithmeticError("changed Brown timing outcome")
    return dict(observed=prior["original"]["observed"],survey=[lo,hi],period=r.P,
                historical=base,controls=result)


def evaluate():
    archive = json.loads(optical.MATCHED.read_bytes())
    original = coverage.read("optical.json")
    packets,ids = parents("j0651-matched-trials")
    if (ids!=archive["inputs"] or ids!=original["inputs"] or len(ids)!=400 or
            archive["sources"]!=m.SOURCE):
        raise ValueError("changed optical evidence")
    counts = defaultdict(Counter)
    measured = coverage.read("result.json")["original"]["observed"]
    delta = 0.
    clearance = float("inf")
    samples = {}
    for param,files in packets:
        sealed,reading = files["optical.json"], files["reading.json"]
        if sealed["parameters"]!=param or reading["parameters"]!=param or reading["sources"]!=m.SOURCE:
            raise ValueError("mismatched parent")
        row = sealed["row"]
        spin = row["spin"]
        stage = "full" if row["fold"]=="all" else "fold"
        groups = [counts[stage],counts[f'{stage}/{row["name"]}/{spin}']]
        for tag,item in row["results"].items():
            pick = min((i for i,t in enumerate(item["trials"]) if t["success"]),
                       key=lambda i:item["trials"][i]["cost"])
            best = item["trials"][pick]
            if item["pick"]!=pick or best!=reading["row"]["results"][tag]["trials"][0]:
                raise ValueError("optical selection")
            state = list(map(float,r.b.geometry(best["theta"][9],best["k2"],*best["theta"][:3])))
            z = reading["clock"][tag]
            if state!=z["state"]:
                raise ValueError("changed geometry")
            rate = reduced(state,spin/100,tuple(map(float,m.t.K)))
            gr = z["rates"]["prompt"]
            delta = max(delta,abs(rate-gr["signed"]))
            clocks = r.clocks(rate)
            flags = {}
            for band,(low,high) in optical.BOUNDS.items():
                clearance = min(clearance,abs(rate+float(low)),abs(rate+float(high)))
                passed = low<=-F(rate)<=high
                if passed!=gr["passes"][band]:
                    raise ArithmeticError("survey or eclipse regression")
                flags[band] = passed
            for name in ("eight","eleven"):
                v = clocks[name]
                if abs(v["joint_square"]-gr[name])>1.e-7:
                    raise ArithmeticError("arrival regression")
                flags[name] = v["joint_square"]<=v["threshold"]
            flags["total"] = True
            for group in groups:
                group.update({k:int(v) for k,v in flags.items()})
            if stage=="full":
                key = f'{row["name"]}/{spin}/{tag}'
                if key in samples or archive["full"][key]["state"]!=state:
                    raise ValueError("optical label")
                samples[key] = dict(rate=rate,reference=gr["signed"],residual=rate-measured)
    for stage,total in (("full",320),("fold",1280)):
        v = counts[stage]
        check = original["counts"][stage]
        if (v["total"]!=total or v["eleven"] or v["eight"]!=check["prompt_eight"] or
            any(v[k]!=check[k+"_prompt"] for k in optical.BOUNDS)):
            raise ValueError("incomplete replay")
    if delta>1.e-9 or clearance<1.e-9:
        raise ArithmeticError("optical boundary")
    paths = [HERE/"circular.py", Path(world.__file__),optical.MATCHED,optical.HERE/"optical.json",
             optical.HERE/"result.json",Path(source.__file__),Path(m.__file__)]
    return dict(inputs=ids,sources={p.name:sha(p) for p in paths},counts=dict(counts),
                samples=samples,maximum_delta=delta,minimum_clearance=clearance,**history())


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
