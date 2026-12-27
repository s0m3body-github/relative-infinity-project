"""Worst per-length probabilities, simultaneous failures and predecessor controls."""
import json
from pathlib import Path
from . import watch as h
from .. import path_study, recorder_study, contacts_study
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-watch"
SPEC = Path(f"rip_queue/studies/{NAME}.json")
PARTS = json.loads(SPEC.read_text())["stages"][0]["grid"]["part"]
PRIOR = [(path_study,"path.json"),(recorder_study,"recorder.json"),
         (contacts_study,"issued/contacts.json")]
FILES = [SPEC,f"rip_queue/recipes/{NAME}-run.json",f"rip_queue/recipes/{NAME}-score.json",
         *(D / p for p in ("watch-protocol.md","watch.py","test_watch.py",
         "protocol.md","wire.py","test_wire.py","wire_study.py","learn.py",
         "learn_study.py","test_learn.py","test_noise.py","noise.py","noise.json")),
         *(x for mod,name in PRIOR for x in (D.parent/name,mod.__file__,*mod.FILES))]


def replay(chunk):
    flags = []
    counts = {}
    for mod,name in PRIOR:
        old = json.loads((D.parent/name).read_text())["results"]
        cases = mod.PARTS[1+chunk::12]  # The current tests run separately.
        for p in cases:
            if json.loads(json.dumps(mod.evaluate(p)))!=old[p]:
                flags.append([name,p])
        counts[name] = len(cases)
    return dict(replays=counts,flags=flags)


def fair(label,value):
    fixed = label=="fixed"
    delay = (lambda _:value) if fixed else (lambda n:h.wait(n,value))
    flags = []
    samples = []
    first = {}
    peak = {}
    # Summaries round down to parts per billion. Scoring uses exact integers.
    survival = h.surviving(2048,delay)
    if list(survival)!=list(range(4,2049,2)):
        raise ValueError("Incomplete fair trials")
    for n,counts in survival.items():
        row = dict(n=n,extra=delay(n))
        for kind,count in counts.items():
            total = 1<<(2*h.w.width(kind,n))
            failed = total-count
            row[kind] = 10**9*failed//total
            if (not 0<=failed<=total or
                    (not fixed and failed*value>total)):
                flags.append([kind,n])
            if failed*4>total:
                first.setdefault(kind,n)
            if kind not in peak or row[kind]>peak[kind][0]:
                peak[kind] = [row[kind],n]
        if n & (n-1)==0 or n in (6,12,30,62,126):
            samples.append(row)
    if fixed and value<2 and len(first)!=2:
        flags.append("missing adverse")
    return dict(count=len(survival),first_over_quarter=first,peak_ppb=peak,
                samples_ppb=samples,flags=flags)


def evaluate(part):
    if part=="tests":
        base = __package__.rsplit(".",1)[0]
        return tests(*[__package__+".test_"+k for k in ("wire","learn","noise","watch")],
                     *[base+".test_"+k for k in ("path","contacts","recorder")])
    if part=="roster":
        return h.roster(16)
    head,*nums = part.split("-")
    if head=="prior":
        return replay(int(nums[0]))
    if head in ("fixed","risk"):
        return fair(head,int(nums[0]))
    n,r = map(int,nums)
    trials = [h.private(head,n,r,i) for i in (0,4,n-4)]
    return dict(trials=trials,flags=[t["flags"] for t in trials if t["flags"]])


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Missing trials")
    trials = [t for r in rows.values() for t in r.get("trials",[])]
    fields = {k:sum(t[k] for t in trials) for k in ("tapes","errors","earlier","cross")}
    old = {name:sum(r["replays"][name] for r in rows.values() if "replays" in r)
           for mod,name in PRIOR}
    flags = [k for k,r in rows.items() if r["flags"]]
    if any(old[name]!=len(mod.PARTS)-1 for mod,name in PRIOR):
        flags.append("earlier trials")
    if not fields["cross"] or not fields["errors"] or any(
            t["errors"] for t in trials if not t["first"]):
        flags.append("controls")
    return dict(tests=rows["tests"]["tests"],prior=old,roster=rows["roster"]["wrong"],
                private=len(trials),fair=2*sum(r.get("count",0) for r in rows.values()),
                **fields,flags=flags)


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
