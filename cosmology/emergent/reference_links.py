"""Separate changes in return date and mean material rate. Require fixed station identities."""
import json
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import scheduled


def factors(initial,current,s,k):
    path = (current[k+"_end"]-s)/initial[k+"_end"]
    growth = current[k]/initial[k]
    return dict(growth=growth-1.,path=path-1.,rate=growth/path-1.)


def edges(far,d):
    return [j for j in far if (j+d)%8 in far]


def span(values):
    seq = list(values)
    return [min(seq),max(seq)] if seq else None


def measure(rows,mask):
    out = {}
    for key,panel in mask.items():
        if not key.endswith("_576"):
            continue
        case = key.rsplit("_",1)[0]
        if panel["full"].get("bad") or panel["full"].get("incomplete"):
            out[case] = dict(blocked=True)
            continue
        far = panel["full"]["far"]
        def site(a,j):
            return rows[f"{case}_{a}_0_32"]["stations"][j]
        histories = {}
        for i,s in enumerate((144,288,432,576),1):
            pairs = [(a,j) for a in "ABC" for j in far]
            places = [site(a,j) for a,j in pairs]
            laps = [factors(p["readings"][0],p["readings"][i],s,k) for p in places for k in ("plus","minus")]
            values = {k:span(l[k] for l in laps) for k in ("path","rate","growth")}
            values["mean"] = span(p["growth"][str(s)]["mean"] for p in places)
            values["instantaneous"] = span(p["growth"][str(s)]["rate"] for p in places)
            values["fixed_b"] = span(p["fixed"]["b"][i] for p in places)
            for k,offset in (("right",1),("left",-1),("opposite",4),("other",-4)):
                eligible = edges(far,offset)
                links = {}
                for a,j in pairs:
                    if j not in eligible:
                        continue
                    p = site(a,j)
                    g = p["growth"][str(s)]
                    reading = p["readings"][i]
                    link = dict(echo=g.get(k))
                    if k=="right":
                        link.update(reception=reading.get("frequency"),crossed=reading.get("crossed"))
                    links[f"{a}_{j}"] = link
                values[k] = dict(links=links,span=span(l["echo"] for l in links.values() if l["echo"] is not None))
            histories[str(s)] = values
        out[case] = dict(far=far,history=histories)
    return out


if __name__=="__main__":
    root = scheduled.AREA
    files = ("reference_array_results.json","reference_compare_results.json",
             "reference_links.py","test_reference_links.py")
    raw,mask = [json.loads((root/f).read_bytes()) for f in files[:2]]
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("reference_links","reference_array")])
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    flags = list(raw["flags"])
    if not result.wasSuccessful():
        flags.append("tests")
    panels = measure(raw["rows"],mask["panels"])
    evidence("summary",dict(sources={k:sha(root/k) for k in files},panels=panels,
                            tests=result.testsRun,flags=flags))
    verdict("gap" if flags else "diagnostic")
