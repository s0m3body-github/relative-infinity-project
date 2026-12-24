"""Retrospective check on the nine existing integer-phase records. No adjustments."""
from pathlib import Path
import cmath as cm
import csv
import json
from math import exp, sin

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from rip_queue.study_inputs import load

REC = Path("synthesis/consolidation/returns/pattern/outgoing-nodes.csv")
FORECAST = Path("repo/publication/drafts/hidden-phase-review/data/outgoing.json")
OLD = "25e5f3f2b63a6ec01800f44b391f45b88fc25206"
TAGS = ("corrected","prior","bare","without_zero")


def profile(row,x,t,tag):
    a,h = row["a"],row["h"]
    shift = row["shift"+("_"+tag if tag in ("prior","bare") else "")]
    phase = row["phase"+("_"+tag if tag!="corrected" else "")]
    y = x-row["b"]*t-shift
    factor = sin(a)*cm.exp(1j*(phase-row["rate"]*t+row["carrier"]*y))
    return shift,factor*(exp(h/2)/cm.cosh(row["kappa"]*y-.5j*a)+
                         exp(-h/2)/cm.cosh(row["kappa"]*y+.5j*a))


def audit():
    expected = {}
    with REC.open() as f:
        for record in csv.DictReader(f):
            p = json.loads(record["parameters"])
            if (record["study"]=="recurring-outgoing-12" and record["stage"]=="cases"
                and p["law"]=="0" and p["phase"] in ("13","14","15")):
                expected[record["job"]] = dict(recipe="recurring-outgoing-run",parameters=p,
                                                revision=OLD,after=[])
    if len(expected)!=9:
        raise ValueError("nine frozen parents required")
    data,hashes = load(expected)
    predictions = {r["j"]:r for r in json.loads(FORECAST.read_text())["rows"]}
    records,misses = [],[]
    for key,spec in expected.items():
        p = spec["parameters"]
        record = data[key]["reading.json"]
        if record["parameters"]!=p or [f["t"] for f in record["frames"]]!=[200,400,600,800]:
            raise ValueError("unexpected inputs")
        j,n = int(p["phase"]),int(p["resolution"])
        row = predictions[j]
        for frame in record["frames"]:
            for side in (-1,1):
                t = frame["t"]
                peak = next((p for p in frame["strongest"] if side*p[0]>12),None)
                if not peak:
                    misses.append([j,n,t,side])
                    continue
                x,q,arg,width,amp = peak
                obs = amp*cm.exp(1j*arg)
                record = dict(j=j,n=n,time=t,side=side,x=x,arg=arg,amp=amp,
                              charge_error=frame["integrals"]["Q"]-2.4)
                for tag in TAGS:
                    shift,signal = profile(row,abs(x),t,tag)
                    record[tag] = dict(phase=cm.phase(obs/signal),signal=abs(obs-signal),
                                       position=abs(x)-row["b"]*t-shift)
                records.append(record)
    by_mesh = {}
    for n in (16,32,64):
        by_mesh[n] = {}
        for t in (200,400,600,800):
            group = [r for r in records if r["n"]==n and r["time"]==t]
            by_mesh[n][t] = {tag:{k:max((abs(r[tag][k]) for r in group),default=None)
                                  for k in ("phase","signal","position")} for tag in TAGS}
    return dict(records=records,misses=misses,inputs=hashes,forecast=sha(FORECAST),
                prior_revision=OLD,max_abs=by_mesh)


if __name__=="__main__":
    evidence("summary",audit())
    verdict("diagnostic")
