"""Check full relevance envelopes with the previous forward simulator."""
from fractions import Fraction as F

from . import demand as d
from .batch import submit,tests

RATES = (10,12,13,14,15,16)
PARTS = [f"c{i}" for i in range(len(RATES)*8)]
LIMITS = ("6/7","4117/4739","1997658/2644985","247793449/368416391",
          "4250694723/6661460533","4383518109519/7133481629890",
          "2246408556865071/3729126484879607","143680971247426518/241485830017313609")


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_call")
    block,j=divmod(int(k[1:]),8)
    q,h = RATES[block],j+1
    family = d.Plans(q).contracts(h)
    flags = []
    cuts = {name:[str(z) for z in d.crossings(family["skip"],family[name])]
            for name in ("full","old","later")}
    if family["select"]!=family["write"]:
        flags.append("origin")
    if q==14:
        if family["bit"]!=family["full"] or cuts["full"]!=[LIMITS[j]]:
            flags.append("threshold")
        if h==2 and (cuts["old"]!=["2069/2359"] or family["later"]!=family["old"]):
            flags.append("timing")
        if h==8 and cuts["old"]!=["143687114032845462/241490632474110089"]:
            flags.append("narrow")
    probes = (F(7,8),F(119,200))
    scores = {str(r):{name:str(d.pay(front,h,r)) for name,front in family.items()}
              for r in probes}
    if q==14 and h in (2,8):
        s,t,n = [F(scores[str(probes[h==8])][k]) for k in ("skip","full","old")]
        if not t>s>n:
            flags.append("reversal")
    return dict(flags=flags,q=q,h=h,cuts=cuts,scores=scores,
                bit=family["bit"]==family["full"],selection=family["select"]==family["old"],
                early=family["old"]==family["later"],sizes={k:len(v) for k,v in family.items()},
                lines={k:[[str(F(a,4*h*d.D**h)),str(F(b,4*h*d.D**h))] for a,b in front]
                       for k,front in family.items() if h<=2 and k in ("skip","full","old")})


def review(rows):
    chosen = [rows[k] for k in PARTS if rows[k]["q"]==14]
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                thresholds=[(r["h"],r["cuts"]) for r in chosen],
                changes={name:[k for k in PARTS if not rows[k][name]]
                         for name in ("bit","selection","early")})


if __name__=="__main__":
    submit("demand",PARTS,["demand.py","test_call.py","../lifetime/forward.py",
           "../lifetime/cell.py","../lifetime/mark.py"],evaluate,review)
