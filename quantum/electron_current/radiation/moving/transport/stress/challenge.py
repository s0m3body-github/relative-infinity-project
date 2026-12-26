"""Larger rings, clock comparison and closed continuum calculation."""
from decimal import Decimal as D, localcontext
import json
from math import log
from pathlib import Path

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import edges
from .spectrum import Ring
from .splitting import field,STEPS

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("test_edges.py","challenge.md","challenge-push.json","edges.py",
                                 "records/stress.json","records/splitting.json","protocol.md",
                                 "rule.py","spectrum.py","splitting.py","response.py","continuum.py")]
PARTS = ["tests","box-256","box-192","box-96","edges","asymptotic",
         *(f"{law}-{n}-{j}" for law in ("bare","half") for n in (48,24) for j in (99,101))]


def previous(name):
    return json.loads((HERE/"records"/(name+".json")).read_bytes())


def closed():
    prior = previous("stress")["results"]["stress"]["rows"]
    answers = []
    for row in prior:
        actual = edges.forms(D(".98")**2,D(str(row["Q"])))
        delta = max(abs(float(actual[k])-row[k]) for k in ("minimal","half","electric"))
        answers.append(dict(Q=row["Q"],error=delta,values={k:str(v) for k,v in actual.items()}))
    states = edges.levels()
    targets = {k:float(edges.interval(states,k)) for k in ("minimal","half")}
    return dict(rows=answers,targets=targets,levels=[{k:str(v) for k,v in z.items()} for z in states],
                flags=[] if max(r["error"] for r in answers)<1e-9 else ["edge"])


def asymptotic():
    weak = [edges.weak(j) for j in (12,16)]
    outer = [edges.large(j) for j in (32,64,128)]
    original = previous("stress")["results"]["roots"]["high"]
    log_error = max(abs(log(float(outer[0][key])/root))
                    for key,root in zip(("inner","outer"),original,strict=True))
    flags = []
    if not (weak[0]["error"]<1e-4 and weak[1]["error"]<1e-6):
        flags.append("binding coefficient")
    if log_error>=1e-7 or any(z["error"]>=1e-6 or not z["signs"][0]<0<z["signs"][1] for z in outer):
        flags.append("outer branch")
    return dict(weak=weak,outer=outer,log_error=log_error,flags=flags)


def clock(law,n,j):
    ring = Ring(float(edges.STAR),n,128)
    # Prepare the second bare strength before any solve. Never retune in the field.
    ring.lam *= j/100
    flat = ring.solve(0.,law)
    parity = abs(flat["even"]-flat["odd"])
    samples = []
    rates = []
    for eps in STEPS:
        a,b = [ring.solve(sign*eps,law) for sign in (1,-1)]
        samples.extend((a,b))
        parity = max(parity,abs(a["even"]-b["odd"]),abs(a["odd"]-b["even"]))
        rates.append(((a["even"]-a["odd"])-(b["even"]-b["odd"]))/(2*eps))
    coarse,fine = [(4*b-a)/3 for a,b in zip(rates,rates[1:])]
    return dict(flat=flat,lam=ring.lam,multiplier=j/100,samples=samples,rates=rates,
                coarse=coarse,fine=fine,parity=parity,flags=[] if parity<1e-9 else ["parity"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_edges")
    if part.startswith("box-"):
        return field("half",2.65,48,int(part.split("-")[1]))
    if part in ("edges","asymptotic"):
        with localcontext() as ctx:
            ctx.prec = 64
            return closed() if part=="edges" else asymptotic()
    law,n,j = part.split("-")
    return clock(law,int(n),int(j))


def compare(low,high):
    def energy(row):
        return (row["flat"]["even"]+row["flat"]["odd"])/2
    interval = energy(high)-energy(low)
    fine,coarse = [(high[key]-low[key])/interval for key in ("fine","coarse")]
    return dict(interval=interval,fine=fine,coarse=coarse,field=abs(fine-coarse))


def review(rows):
    flags = []
    old = previous("splitting")["audit"]
    if old["flags"]!=["half-high"]:
        raise ValueError("the original box miss must remain")
    prior = old["comparisons"]["half-high"]["levels"][-1]
    new = rows["box-256"]
    box = abs(new["fine"]-prior["slope"])
    zone = abs(new["fine"]-prior["zone"])
    if max(box,zone)>=1e-8 or any(rows["box-"+str(n)]["field_error"]>=1e-7 for n in (96,192,256)):
        flags.append("larger ring")
    intervals = {}
    for law,key in (("bare","minimal"),("half","half")):
        target = rows["edges"]["targets"][key]
        coarse,fine = [compare(rows[f"{law}-{n}-99"],rows[f"{law}-{n}-101"]) for n in (24,48)]
        error = abs(fine["fine"]-target)
        pitch = abs(fine["fine"]-coarse["fine"])
        intervals[law] = dict(target=target,error=error,pitch=pitch,coarse=coarse,fine=fine)
        if max(error,pitch)>=5e-5 or max(coarse["field"],fine["field"])>=1e-6:
            flags.append(law)
        if law=="bare" and min(abs(fine["fine"]),abs(target))<=1e-4:
            flags.append("clock discrimination")
    return dict(flags=flags,original=prior["box"],box=box,zone=zone,intervals=intervals)


if __name__=="__main__":
    run("emitter-interval",PARTS,FILES,evaluate,review)
