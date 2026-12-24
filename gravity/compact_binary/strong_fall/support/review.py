"""Join the two star coordinates, then compare the same law at every detector."""
import csv
from itertools import product
import json
from math import pi
from pathlib import Path
import sys

from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from rip_queue.parallel_reductions import parents
from . import laws,stars

HERE = Path(__file__).parent
LIMITS = HERE.parent/"limits.csv"
METHODS = ("radius","enthalpy")


def campaigns():
    with LIMITS.open() as stream:
        rows = list(csv.DictReader(stream))
    if [float(r["abs95_ppm"]) for r in rows]!=[2.60,2.29,1.46]:
        raise ArithmeticError("changed pulsar controls")
    return rows


def assessment(name,coarse,fine,limits):
    """Isolated star at zero ambient load, with common dwarf response bracketed."""
    n,k = laws.pieces(name)
    u = fine["surface"]
    f,h,*_ = laws.field(name,u)
    # Minimum active length and maximum spin period. Feasible is necessary only.
    spin = u*(f/h)*299792458*.003/(2*pi)
    # With positive pressure, matched terminal and 0 <= u <= bound,
    # 0 <= sum p/q <= bound/2. Bound W_I/q_I - 1 on each side.
    def bracket(bound):
        low,high = (-bound**2/(4*n*n),k*bound**2/(4*n*n)) if n else (0.,0.)
        return [1e6*((1+d)/fine["moment_ratio"]-1) for d in (low,high)]
    weak = bracket(1.e-4)
    wider = bracket(.001)
    # The earlier generous white dwarf concentration assumption. This looser
    # cap on u comes from the extremal filled core, not the measured surface.
    core = (3*350*299792458**2/(4*pi*6.675e-11*1e15))**(1/3)
    broad = bracket(1.e-5+1.5*350/core)
    ppm = 1e6*(1/fine["moment_ratio"]-1)
    disagreement = max(abs(coarse["excess_ppm"]-fine["excess_ppm"]),
                       abs(coarse["excess_ppm"]-ppm),abs(fine["excess_ppm"]-ppm))
    scale = abs(coarse["surface"]-u)
    resolved = (disagreement<=.02 and scale<=2e-7 and
                max(abs(x["virial_error"]) for x in (coarse,fine))<=2e-7 and
                max(abs(x["boundary_error"]) for x in (coarse,fine))<=2e-9)
    valid = resolved and spin>=1900
    def classify(pair,cap):
        if not valid:
            return "unresolved" if not resolved else "below_spin_requirement"
        if pair[0]-disagreement>cap or pair[1]+disagreement < -cap:
            return "outside"
        if max(map(abs,pair))+disagreement<=cap:
            return "inside"
        return "straddles"
    observed = []
    for row in limits:
        cap = float(row["abs95_ppm"])
        center = float(row["signed_center_ppm"])
        observed.append(dict(candidate_minus_center=ppm-center,gr_minus_center=-center,
                             weak=classify(weak,cap),wider=classify(wider,cap),
                             broad=classify(broad,cap)))
    return dict(depth=fine["depth"],surface=u,center=fine["center"],
                K1_charge=fine["charge"],K1_radius=fine["coordinate_radius"],
                corotation_max_charge_m=spin,spin_possible=spin>=1900,
                signed_ppm=ppm,weak=weak,wider=wider,broad=broad,measurements=observed,
                method_change_ppm=disagreement,surface_change=scale,resolved=resolved,
                moment=fine["charge_mean_u2"],stress=fine["stress_moment"])


def structure(packets,hashes):
    raw = {}
    for p,files in packets:
        data = files["fluid.json"]
        key = tuple(p[a] for a in ("law","gas","band","method"))
        if (key!=(data["name"],data["gas"],data["band"],data["method"]) or
            tuple(r["depth"] for r in data["rows"])!=stars.BANDS[p["band"]] or key in raw):
            raise ValueError("unmatched star inputs")
        raw[key] = data["rows"]
    if set(raw)!=set(product(laws.NAMES,stars.GAMMAS,stars.BANDS,METHODS)):
        raise ValueError("incomplete star study")
    limits = campaigns()
    result = {}
    for name in laws.NAMES:
        result[name] = {}
        for gas in stars.GAMMAS:
            series = []
            for band in stars.BANDS:
                methods = (raw[name,gas,band,method] for method in METHODS)
                series.extend(assessment(name,a,b,limits) for a,b in zip(*methods,strict=True))
            result[name][gas] = series
    return dict(inputs=hashes,campaigns=limits,limits_sha=sha(LIMITS),stars=result)


def evaluate(law,body,study,benchmark):
    sky = body["sky"]
    if sky["name"]!=law or body["layers"]["name"]!=law:
        raise ValueError("inconsistent optical and material law")
    rec = sky["record"]
    s2 = {case:dict(tail=row["tail_on_gr_errors"],distance=row["separation"],
                    change_kms=max(abs(a-b) for a,b in zip(row["residual"][-19:],
                         benchmark["s2"][case]["residual"][-19:],strict=True)))
          for case,row in rec["s2"].items()}
    if set(s2)!={"primary","correlated","flagged"}:
        raise ValueError("missing S2 assessment")
    sequence = body["layers"]["sequence"]
    if len(sequence)!=120:
        raise ValueError("incomplete shell sequence")
    shells = {r["kind"]:r for r in sequence
              if r["exponent"]==3 and r["count"]==8192 and r["compactness"]==.1}
    if set(shells)!={"volume","surface"}:
        raise ValueError("missing matched pair")
    material = {}
    for gas,rows in study["stars"][law].items():
        ok = [r for r in rows if r["resolved"] and r["spin_possible"]]
        def spans(key):
            return [min(r[key] for r in ok),max(r[key] for r in ok)] if ok else []
        # Keep the actual enthalpy intervals and every campaign. Endpoints
        # of a sampled span say nothing about unsampled central enthalpies.
        def viable(which,index):
            return [r["depth"] for r in ok if r["measurements"][index][which]!="outside"]
        material[gas]=dict(used=len(ok),unresolved=[r["depth"] for r in rows if not r["resolved"]],
                           max_change_ppm=max(r["method_change_ppm"] for r in rows),
                           signed_span_ppm=spans("signed_ppm"),
                           compatible_or_unresolved_dwarf={key:[viable(key,i) for i in range(3)]
                                                          for key in ("weak","wider","broad")})
    return dict(law=law,shadow=sky["shadow_delta"],priors=sky["priors"],
                variants_inside=sum(x["within68"] for x in sky["variants"].values()),
                s2=s2,s2_resolution_kms=rec["max_change_kms"],
                s2_resolution_mas=rec["max_change_mas"],s2_origin=sky["origin"],
                mercury_signed_beta=sky["mercury_signed_beta"],uniform_shells=shells,
                stars=material)


def review():
    from .sky import BASE
    packets, hashes = parents(("support-body","support-structure"))
    laws_in = {p["law"]:f["body.json"] for p,f in packets if p}
    if set(laws_in)!=set(laws.NAMES) or len(packets)!=len(laws.NAMES)+1:
        raise ValueError("missing law or structure review")
    study, = [f["structure.json"] for p,f in packets if not p]
    if study["campaigns"]!=campaigns() or study["limits_sha"]!=sha(LIMITS):
        raise ValueError("timing input mismatch")
    control = laws_in["once1"]["sky"]["record"]
    result = {k:evaluate(k,laws_in[k],study,control) for k in laws.NAMES}
    tracking = json.loads((BASE/"results/tracking.json").read_text())
    if tracking["counts"]!={"early":593,"later":220} or tracking["later"]["linear_clock"]["rms"]<8500:
        raise ValueError("old Mercury failure lost")
    files = ("results/grid.json","results/tracking.json","data/sgra.csv","data/shadow_variants.csv")
    evidence("comparison",dict(inputs=hashes,reference_hashes={p:sha(BASE/p) for p in files},
             timing=study["campaigns"],tracking_control=tracking["later"],laws=result))
    verdict("diagnostic")


def main():
    mode,*args = sys.argv[1:]
    if mode=="fluid":
        evidence("fluid",stars.run(*args))
    elif mode=="body":
        from . import sky,layers
        law, = args
        evidence("body",dict(sky=sky.forecast(law),layers=layers.audit(law)))
    elif mode=="structure":
        evidence("structure",structure(*parents("support-fluid")))
    elif mode=="review":
        return review()
    else:
        raise ValueError(mode)
    verdict("diagnostic")


if __name__=="__main__":
    main()
