"""Physical replays at both close cuts, with separate measured controls."""
from fractions import Fraction
import json
from unittest.mock import patch
import numpy as np
from ..reflector.batch import run, tests
from ..reflector import noise
from . import catalogue, writer_check, tandem, common_power

HERE = catalogue.HERE
FILES = catalogue.FILES+writer_check.FILES+common_power.FILES+[HERE/f for f in (
    "catalogue.py","writer_check.py","common_power.py","test_ppm.py","observer-catalogue.json")]
CASES = [(i,n) for i in range(5) for n in (91,108)]
PARTS = ["tests","control","jitter",*noise.PREPS]+[
    f"{mode}-{i}-{n}" for mode in ("flow","ode","contact") for i,n in CASES]


def expected(i,n):
    w = catalogue.GAINS[i]
    region = sum(w>Fraction(hi) for _,hi,_,_ in catalogue.CODES["cuts"])
    return int(catalogue.CODES["patterns"][region][n])


def intersection(bank,radius):
    indices = range(-radius,radius+1)
    if any(bank[i]["weights"] is None or bank[i]["rms"]>=.05 for i in indices):
        return dict(radius=radius,range=None)
    lo,i = max((bank[j]["weights"][0],j) for j in indices)
    hi,k = min((bank[j]["weights"][1],j) for j in indices)
    return dict(radius=radius,limits=[lo,hi],centidB=[i,k],range=[lo,hi] if lo<=hi else None)


def fixed_jitter():
    # Exploratory use of published controls. One central weight fixed across
    # every offset in a symmetric set, not a new delay fit for every draw.
    packet = json.loads((HERE/"observer-common-power.json").read_bytes())
    bank = {p["centidB"]:p for r in packet["results"].values() for p in r.get("points",[])}
    if packet["flags"] or sorted(bank)!=list(range(-100,101)):
        raise ValueError("archive")
    bands = [intersection(bank,k) for k in range(101)]
    valid = [b for b in bands if b["range"]]
    reach = valid[-1]["radius"]
    equal = max(b["radius"] for b in valid if b["range"][0]<=1/3<=b["range"][1])
    return dict(common=bands[reach],adverse=bands[reach+1:reach+2],equal=equal,
                order="hundredths of a dB",flags=[] if equal==5 else ["baseline"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_ppm",__package__+".test_tandem",
                     __package__+".test_writer_check",__package__+".test_common_power",
                     noise.__package__+".test_noise","simulator.test_hoi")
    if part=="control" or part in noise.PREPS:
        return common_power.evaluate(part)
    if part=="jitter":
        return fixed_jitter()
    mode,i,n = part.split("-")
    i,n = int(i),int(n)
    w = float(catalogue.GAINS[i])
    if mode=="contact":
        result = writer_check.trial(n,w)
    else:
        # Supply the preparation to the archived driver. It constructs every
        # writer at initialization with unit total action, imbalance w.
        with patch.dict(tandem.CASES,{"near":(n,w)}):
            result = tandem.evaluate(mode+"-near")
    return dict(gain=w,**result)


def review(rows):
    flags,summary = [],{}
    for i,n in CASES:
        key = f"{i}-{n}"
        a,b = [rows[k+"-"+key]["levels"] for k in ("flow","ode")]
        last,other = a[-1],b[0]
        short = rows["contact-"+key]
        records = last["records"]+other["records"]
        bits = [r["decision"] for r in records]+[short["decision"]]
        diff = max(float(np.max(abs(tandem.vector(last)-tandem.vector(other)))),
                   *(abs(r[k]-short[u]) for r in records
                     for k,u in (("collector","collector"),("target","velocity"))))
        if any(y!=expected(i,n) for y in bits) or diff>=1.e-5:
            flags.append(key)
        summary[key] = dict(bits=bits,expected=expected(i,n),difference=diff,
                            rejected=sum(bool(z["flags"]) for z in a[:-1]),
                            steps=last["resolution"],margin=short["collector"]-1/24,
                            target=short["velocity"])
    return dict(cases=summary,max_difference=max(v["difference"] for v in summary.values()),
                rejected=sum(v["rejected"] for v in summary.values()),flags=flags)


if __name__=="__main__":
    run("observer-ppm",PARTS,FILES,evaluate,review)
