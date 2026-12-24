"""Independently score both preparations. Retain the J2222 endpoint rounding."""
from collections import Counter
from decimal import Decimal as D, localcontext
import json
from math import nextafter
from pathlib import Path

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import replay as p

r = p.r
CASE = "j2222-structured-radiation"
INPUT = r.study.HERE/"j2222.json"


def fast_endpoint():
    with localcontext() as ctx:
        ctx.prec = 70
        data = json.loads(INPUT.read_bytes(),parse_float=D)
        def pick(name,side=1):
            x,w = map(D,data[name])
            return x+side*2*w
        # Apply the published decimals at the original fast corner.
        day = pick("days",-1)
        e = pick("eccentricity")
        scale = D(str(r.binaries.eclipses.T_SUN))
        m,n = [scale*pick(k) for k in ("wd_mass_solar","pulsar_mass_solar")]
        pi = D("3.1415926535897932384626433832795028841971693993751058209749445923078164")
        a = 2*pi/(day*86400)
        f = (1+73*e**2/24+37*e**4/96)/(1-e**2)**D("3.5")
        return -D(192)*pi/5*a**(D(5)/3)*m*n/(m+n)**(D(1)/3)*f*10**15


def split(rows,kind,ref):
    a,b = [rows[k][CASE]["details"] for k in r.PREPS]
    x,y = a["endpoints"][0],b["endpoints"][0]
    # Remove just that number when checking identity of every other field.
    def retained(row):
        return {**row,CASE:{**row[CASE],"details":{**row[CASE]["details"],
                "endpoints":[None,row[CASE]["details"]["endpoints"][1]]}}}
    if retained(rows["ideal"])!=retained(rows["stage-survival"]):
        raise ValueError(f"{kind} other preparation difference")
    if x!=y and (kind!="direct" or nextafter(x,y)!=y):
        raise ValueError("unexpected endpoint shift")
    if kind=="direct":
        for v in (x,y):
            if abs(D.from_float(v)-ref)>D("1e-12"):
                raise ValueError("discrepant closed-form check")
    return dict(ideal=x,stage_survival=y,identical=x==y,unit="fs/s")


def score():
    data,ids = p.s.collect("world-source-run",p.GRID,lambda z:z["sources"]==p.SOURCES)
    check = data.pop(("field",))["row"]
    flags = [] if check["ok"] else ["field"]
    old = r.archive("edition")
    entries = r.coverage.read("coverage.json")["entries"]
    if len(entries)!=82 or data["tests",]["row"]!=old["tests"] or data["laboratory",]["row"]!=old["laboratory"]:
        raise ValueError("original test or laboratory results changed")
    output = {}
    high = fast_endpoint()
    for kind in p.KINDS:
        views,report = {},{}
        for prep in r.PREPS:
            rows = views[prep] = {}
            for group,names in p.ed.GROUPS.items():
                group_rows = data[prep+"."+group,]["row"]
                if group in p.GROUPS:
                    group_rows = group_rows[kind]
                if set(group_rows)!=set(names) or rows.keys() & group_rows.keys():
                    raise ValueError("changed selection")
                rows.update(group_rows)
            review = r.partition(entries,rows)
            if (review["remaining"] or review["counts"]!=old["review"]["counts"] or
                rows.keys()!=old["readings"].keys() or any(
                z["standard"]=="PASS" and not z["passed"] for z in rows.values())):
                flags.append([kind,prep,"selection"])
            changes = {}
            for case,z in rows.items():
                prior = old["readings"][case]
                if any(z[k]!=prior[k] for k in z if k not in ("points","details")):
                    flags.append([kind,prep,case,"status or protocol"])
                for x,y in zip(z["points"],prior["points"],strict=True):
                    if any(x[k]!=y[k] for k in x if k not in ("reduced","reduced_minus_observed")):
                        flags.append([kind,prep,case,"reference"])
                    diff = abs(x["reduced"]-y["reduced"])
                    if diff:
                        changes[case] = max(diff,changes.get(case,0))
                    if (case not in p.CHANGED or kind=="stored") and diff>1.e-6:
                        flags.append([kind,prep,case,"prediction"])
            scores = Counter(("PASS" if z["passed"] else "GAP")+"/"+z["standard"] for z in rows.values())
            report[prep] = dict(review=review,statuses=dict(scores),deviations=changes,
                                replacements={k:rows[k] for k in sorted(p.CHANGED)})
        output[kind] = dict(rounding=split(views,kind,high),results=report)
    return dict(sources={**p.SOURCES,"audit":sha(Path(__file__)),"j2222":sha(INPUT)},
                inputs=ids,flags=flags,field=check,tests=old["tests"],results=output,
                j2222_fast_direct_fs=str(high))


if __name__=="__main__":
    z = score()
    evidence("summary",z)
    verdict("gap" if z["flags"] else "diagnostic")
