"""Directly test the eight-reading candidate and forecast its energy dependence."""

from pathlib import Path
import sys
import numpy as np
from quantum.electron_current.collision_light import generate, readout, scattering
from quantum.electron_current.collision_light.response.spectral_target import solve
from .backward_comparison import intervals
from .interior_detector import observables
from .interior_intervals import decode
from .matrix_detector import WAVES, project
from .matrix_search import Detector
from .matrix_witness import direct
from .pair_matrix import sector
from .parallel_reductions import parents
from .science import evidence, verdict
from .progress import report
from .shape_beams import candidates
from .target_response import outgoing

ENERGIES = ("49","49.5","49.9","50","50.1","50.5","51","52","53","53.8",
            "54","54.2","54.3","54.35","54.4","54.45","54.5","54.6","55.2","55.5","56")
ARCHIVED = {"50","54","54.4"}
GROUPS = [(3,), (4,), *(tuple(range(j,j+4)) for j in range(5,33,4)),
          *(tuple(range(j,j+16)) for j in range(33,113,16))]
ANGLES = (10,20,30,40,50,60,70,80,90,100,107,112,117,122,125,140)
LOW = ("hydrogen-energy-low","hydrogen-energy-low-small","hydrogen-energy-low-large")
HIGH = ("hydrogen-energy-tail","hydrogen-energy-middle","hydrogen-energy-large")


def low_wave(model,energy,j,archived):
    hashes = {}
    if archived:
        packets,hashes = parents(WAVES)
        ((_,files),) = packets
        w = files["pair-matrix.json"]
    else:
        w = sector(model,energy,j)
    if (w["model"],w["energy"],w["j"])!=(model,energy,j):
        raise ValueError("Wrong incoming wave")
    seed = candidates()["eight"]
    cal = dict(model="joint",energy=54.4,best={"spin-matrix":seed})
    check = direct(w,cal,"joint")
    return dict(**check,seed=seed["summary_sha256"],base_open=w["base"]["open"],
                base_flux=w["base"]["flux_defect"],inputs=hashes)


def high_block(model,energy,b, *, cfg=None):
    if cfg is None:
        if model not in ("34","36"):
            raise ValueError(model)
        cfg = solve.configuration(int(model),40,Path("."))
    generate.initialize(cfg)
    total = generate.TARGET[0].energy+energy/readout.HARTREE_EV
    records = {}
    report(0, len(GROUPS[b]), "partial waves")
    for i, j in enumerate(GROUPS[b], 1):
        raw = scattering.partial(generate.GRID,generate.TARGET,energy,j,poisson=generate.GREEN,
                                exchange=j<=cfg.exchange_through,direct_exchange=j<=cfg.direct_through,
                                factorize=generate.FACTORIZE)
        records[str(j)] = outgoing(raw,generate.TARGET,generate.LOW,total)
        report(i, len(GROUPS[b]), "partial waves")
    return dict(model=model,energy=energy,block=b,sectors=records)


def check_waves(low,model,energy):
    if sorted(r["j"] for r in low)!=[0,1,2]:
        raise ValueError("Missing or repeated low waves")
    seed = candidates()["eight"]
    if any((r["model"],r["energy"],r["seed"],r["parameters"])!=
           (model,energy,seed["summary_sha256"],seed["strengths"]) for r in low):
        raise ValueError("Inconsistent frozen interaction")


def curve(packet,low,energy):
    base = {str(a):readout.intensities(packet,energy,a) for a in ANGLES}
    changed = dict(packet["partials"][str(energy)])
    for r in low:
        changed[str(r["j"])] = {"columns":r["check"]["columns"]}
    altered = dict(packet,partials={str(energy):changed})
    fitted = {str(a):readout.intensities(altered,energy,a) for a in ANGLES}
    for group in (base,fitted):
        for v in group.values():
            v["s_over_p"] = v["two_s"]/v["two_p"]
    return dict(base=base,fitted=fitted)


def archive_score(record,low):
    angle = record["angles"]
    amps = decode(record["base"]) + sum(project(w,w["check"]["columns"],angle)-
                                        project(w,w["base"],angle) for w in low)
    table = [observables(a[None],np.array(s)) for a,s in zip(amps,record["speed"])]
    rows = record["rows"]
    blind = all("data" not in r for r in rows)
    if blind:
        rows = [dict(r,channel=c) for r in rows
                for c in ("excitation","two_s","two_p","s_over_p","lam","real","imag")]
    values = np.array([table[angle.index(r["angle"])][r["channel"]][0] for r in rows])
    matrix = Detector(record,rows).predict("spin-matrix",np.array(candidates()["eight"]["strengths"]))[0]
    defect = float(np.max(abs(values-matrix)/(1+abs(values))))
    if defect > 1e-7:
        raise ArithmeticError("Direct angular detector disagrees with matrix response")
    result = dict(rows=rows,predictions=values.tolist(),blind=blind,detector_defect=defect)
    if not blind:
        lo,hi = intervals(rows)
        ref = np.array([np.nan if r.get("reference") is None else r["reference"] for r in rows])
        priority = (lo<=ref)&(ref<=hi)
        passed = (lo<=values)&(values<=hi)
        result.update(bands=np.column_stack((lo,hi)).tolist(),passes=passed.tolist(),
                      signed=(values-[r["data"]["observed"] for r in rows]).tolist(),
                      priority_pass=int((priority&passed).sum()),priority_total=int(priority.sum()))
    return result


def reduce(model,e,archived):
    energy = float(e)
    packets,hs = parents((*LOW,*HIGH,"hydrogen-matrix-detector"),
                         revision_group=lambda p: "j" in p or "block" in p)
    low = [f["energy-low.json"] for p,f in packets if "j" in p]
    check_waves(low,model,energy)
    result = dict(model=model,energy=energy,inputs=hs,seed=low[0]["seed"],
                  max_open_defect=max(r["max_open_defect"] for r in low))
    if archived:
        (record,) = [f["matrix-detector.json"] for _,f in packets if "matrix-detector.json" in f]
        if (record["model"],record["energy"])!=(model,energy):
            raise ValueError("Unexpected measured detector")
        result["archive"] = archive_score(record,low)
        if model not in ("34","36") or e not in ARCHIVED:
            return result
        from . import exit_campaign as camp
        from .orbital_shape import raw_target
        camp.stage(camp.groups()[f"n{model}-e{e}"])
        packet = raw_target(int(model),energy,camp.ROOT/"incident")
    else:
        cols = {str(r["j"]):dict(columns=r["base"]) for r in low}
        flux = max(max(r["base_flux"]) for r in low)
        for p,f in packets:
            if "block" not in p:
                continue
            r = f["energy-high.json"]
            if ((r["model"],r["energy"],r["block"])!=(model,energy,p["block"]) or
                set(map(int,r["sectors"]))!=set(GROUPS[p["block"]])):
                raise ValueError("Inconsistent outer waves")
            for j,data in r["sectors"].items():
                if j in cols:
                    raise ValueError("Repeated angular momentum")
                flux = max(flux,*data["flux_defect"])
                cols[j] = dict(columns=data["columns"])
        if set(map(int,cols))!=set(range(113)):
            raise ValueError("Incomplete angular detector")
        packet = dict(settings={"lmax":112},target=low[0]["target"],partials={str(energy):cols})
        result["max_base_flux_defect"] = flux
    result.update(curve(packet,low,energy))
    if archived:
        for r,v in zip(result["archive"]["rows"],result["archive"]["predictions"]):
            if r["angle"] in ANGLES:
                check = result["fitted"][str(int(r["angle"]))][r["channel"]]
                if abs(check-v)>1e-7*(1+abs(v)):
                    raise ArithmeticError("Independent full detector disagrees at measured energy")
    return result


def derivative(x1,y1,x2,y2):
    return (y2-y1)/(x2-x1)


def summarize(model):
    packets,hs = parents(("hydrogen-energy-counts","hydrogen-energy-archive"))
    results = [f["energy-counts.json"] for _,f in packets]
    by_e = {r["energy"]:r for r in results}
    if (set(by_e)!=set(map(float,ENERGIES)) or len(results)!=len(ENERGIES) or
        any(r["model"]!=model or r["seed"]!=candidates()["eight"]["summary_sha256"] for r in results)):
        raise ValueError("Missing or mixed energy curve")
    slopes = []
    for e,low,high,angles in [(50,49.9,50.1,(107,112,117,122,125)),(54.4,54.35,54.45,(60,90))]:
        for a in angles:
            ch = ("excitation" if e==50 else "s_over_p" if a==60 else "two_p")
            for kind in ("base","fitted"):
                vals = [by_e[x][kind][str(a)][ch] for x in (low,e,high)]
                slopes.append(dict(energy=e,angle=a,channel=ch,preparation=kind,
                                   energies=[low,e,high],values=vals,
                                   slope_per_eV=derivative(low,vals[0],high,vals[2])))
    return dict(model=model,inputs=hs,slopes=slopes,
                curves=[{k:by_e[e][k] for k in ("energy","base","fitted","max_open_defect")}
                        for e in sorted(by_e)])


if __name__ == "__main__":
    mode,model,*args = sys.argv[1:]
    if mode=="low":
        e,j,source = args
        result = low_wave(model,float(e),int(j),source=="archive")
        name = "low"
    elif mode=="high":
        e,b = args
        result = high_block(model,float(e),int(b))
        name = "high"
    elif mode in ("archive","counts"):
        result = reduce(model,args[0],mode=="archive")
        name = "counts"
    elif mode=="summary":
        result = summarize(model)
        name = "summary"
    else:
        raise ValueError(mode)
    evidence("energy-"+name,result)
    verdict("diagnostic")
