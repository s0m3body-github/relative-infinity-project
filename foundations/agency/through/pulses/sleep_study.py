"""One arm per subject. Report categories enter only after forecasting."""
from collections import Counter, defaultdict
import json
from struct import unpack
from rip_queue.science import dataset
from .batch import ROOT,submit,tests
from .acquire import PATH,INDEX,LEADS,digest
from .sleep import DE,NE,WHITE,UNKNOWN,score,contrast
from ..screen import common,evaluate_pair
from ..reproduce import equal

FILES = json.loads(INDEX.read_text())
PARTS = sorted({key.split("-")[0] for key in FILES})


def load_trials(person,root):
    cases = []
    error = 0.
    for key,item in FILES.items():
        who,run = key.split("-")
        if who!=person:
            continue
        data = (root/PATH/(key+".bin")).read_bytes()
        if digest(data)!=item["pack"]:
            raise ValueError("archive slice changed")
        header,raw = data.split(b"\n",1)
        h = json.loads(header)
        if tuple(h["labels"])!=LEADS or h["event"]!=item["event"] or h["edf"]!=item["edf"]:
            raise ValueError("recording identity")
        if h["epoch"]!="N2":
            raise ValueError("sleep stage")
        counts = unpack("<80000h",raw)
        scores = {"order":int(run)}
        scale = json.dumps(h["scales"]).encode()
        hashes = {}
        for w,prefix in enumerate(("early_","")):
            chans = [counts[i:i+10000] for i in range(w*10000,80000,20000)]
            hashes["late" if w else "early"] = digest(scale+b"".join(
                    raw[i:i+20000] for i in range(w*20000,160000,40000)))
            z,delta = score(chans,h["scales"])
            error = max(error,delta)
            if z:
                scores.update({prefix+k:v for k,v in z.items()})
        cases.append(dict(label=h["category"],values=scores,source=item["edf"],
                          signal=digest(scale+raw),**hashes))
    return dict(flags=["sign check"] if error>1e-12 else [],cases=cases,discrepancy=error)


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.pulses.test_sleep",
                     "foundations.agency.through.test_screen")
    return load_trials(k,dataset("agency-n2"))


def overlap(rows):
    """Compare equivalence classes of source identifiers and extracted samples."""
    data = [(person,c) for person in rows for c in rows[person]["cases"]]
    def groups(key):
        seen = defaultdict(list)
        for i,(_,c) in enumerate(data):
            seen[c[key]].append(i)
        return sorted(tuple(indices) for indices in seen.values() if len(indices)>1)
    duplicates = groups("source")
    affected = [data[i] for block in duplicates for i in block]
    bad = {c["source"] for _,c in affected}
    people = {k for k,_ in affected}
    counts = dict(sources=len({c["source"] for _,c in data}),
                  repeated=len(bad),affected=len(affected),people=len(people),
                  label_conflicts=sum(len({data[i][1]["label"] for i in block})>1 for block in duplicates),
                  matched=all(groups(k)==duplicates for k in ("signal","early","late")))
    return bad,people,counts


def compare(rows,ignored=()):
    comparisons = {}
    for value in ("main","coarse","reverse","entropy","order","early_main","early_coarse","early_entropy"):
        data = [[(c["label"],c["values"][value]) for c in rows[k]["cases"]
                 if c["source"] not in ignored and value in c["values"] and
                 (value!="order" or "main" in c["values"])] for k in rows]
        comparisons[value] = dict(report=contrast(data,{DE},{NE}),
                                  any_experience=contrast(data,{DE,WHITE},{NE}),
                                  no_recall=contrast(data,{WHITE},{NE}),
                                  recall=contrast(data,{DE},{WHITE}))
    return comparisons


def review(rows):
    flags = []
    cohort = {k:rows[k] for k in PARTS}
    cases = [v for k in PARTS for v in cohort[k]["cases"]]
    labels = Counter(c["label"] for c in cases)
    bad,people,counts = overlap(cohort)
    if (len(cases)!=287 or len(PARTS)!=39 or len(bad)!=5 or len(people)!=2
            or counts["affected"]!=10 or not counts["matched"]):
        flags.append("source overlap changed")
    if set(labels)-{DE,WHITE,NE,UNKNOWN}:
        flags.append("unrecognized category")
    comparisons = compare(cohort)
    original = json.loads((ROOT/"sleepfirst.json").read_text())["audit"]
    if not equal(original["comparisons"],comparisons):
        flags.append("changed original contrasts")
    clean = compare({k:v for k,v in cohort.items() if k not in people})
    omit = [compare({k:v for k,v in cohort.items() if k!=x})["main"]["report"]
            for x in sorted(people)]
    return dict(flags=flags,tests=rows["tests"]["tests"],labels=labels,people=len(PARTS),
                invalid={k:sum(k not in c["values"] for c in cases) for k in ("main","early_main")},
                max_difference=max(rows[k]["discrepancy"] for k in PARTS),
                overlap=counts,omit_each=omit,omit_files=compare(cohort,bad)["main"]["report"],
                clean=clean,
                common=evaluate_pair(*common()),comparisons=comparisons)


if __name__=="__main__":
    submit("pulsesleep",PARTS,["acquire.py","windows.json","sleep.py","test_sleep.py",
           "integrity.md","sleepfirst.json","../reproduce.py","../screen.py","../audit.py","../test_screen.py",
           "../../../../rip_queue/datasets/agency-n2.sha256"],evaluate,review)
