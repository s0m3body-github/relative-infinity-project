"""Audit the published universe of measurements, separately from any working-tree simulator."""
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import tarfile

from repo.publication.diligence.reconcile import RELEASE, HERE
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.relativity.parity import audit


def ledger():
    with tarfile.open(RELEASE) as f:
        data = f.extractfile("simulator/measurement-results.csv").read()
    raw = list(csv.DictReader(io.StringIO(data.decode())))
    baseline = json.loads((audit.HERE/"baseline.json").read_text())
    out = {}
    for prep in ("ideal","stage-survival"):
        path = Path(__file__).with_name("parity-"+prep+".json.gz")
        payload = gzip.decompress(path.read_bytes())
        digest = hashlib.sha256(payload).hexdigest()
        excerpt = json.loads((HERE/(prep+".json")).read_text())
        if digest!=baseline[prep]["inputs"]["parity-"+prep+".json"] or digest!=excerpt["sha256"]:
            raise ValueError("unverified full priority register")
        meta = json.loads(payload)
        rows = [r for r in raw if r["preparation"]==prep]
        cases = {r["case"]:r for r in rows}
        if meta["preparation"]!=prep or len(rows)!=len(cases) or len(cases)!=meta["cases"]:
            raise ValueError("publication inputs changed")
        targets = meta["targets"]
        whole = {r["case"]:r for r in targets if r["scope"]=="case"}
        if set(whole)!={k for k,r in cases.items() if r["reference_verdict"]=="PASS"}:
            raise ValueError("target list and publication disagree")
        def family(key):
            return cases[key]["reference_family"]
        def group(key):
            f = family(key)
            return "label" if f in audit.LABELS else "extended" if f in audit.EXTENDED else "other"
        lines = []
        counts = Counter()
        for row in targets:
            key = row["case"]
            bucket = group(key)
            counts[bucket+"/"+row["scope"]+"/"+row["status"]] += 1
            if row["scope"]=="case":
                if row["candidate"]!=(cases[key]["hajduch_verdict"]=="PASS"):
                    raise ValueError("decision mismatch "+key)
                if row["status"]=="replayed" and cases[row["replay"]]["hajduch_verdict"]!="PASS":
                    raise ValueError("lost replacement "+key)
            if bucket!="other":
                lines.append(dict(**row,selection=bucket,family=family(key)))
        if counts!={k:v for k,v in baseline[prep]["counts"].items() if "/no-target/" not in k}:
            raise ValueError("target counts differ from the parity campaign")
        def tally(rows):
            return dict(Counter(r["status"] for r in rows))
        selected = [r for r in lines if r["scope"]=="case"]
        out[prep] = dict(register=digest,cases=len(cases),reference_passing=len(whole),
            whole=tally(whole.values()),all_open_by_scope=dict(Counter(
                r["scope"] for r in targets if r["status"]=="open")),
            tagged=tally(r for r in selected if r["selection"]=="label"),
            literal_sr=tally(r for r in selected if r["family"]=="SR"),
            added=tally(r for r in selected if r["selection"]=="extended"),
            wider={scope:tally(r for r in lines if r["scope"]==scope)
                   for scope in ("case","component","calibration")},
            replay_already_listed=[r["case"] for r in selected if r.get("replay") in
                                   {z["case"] for z in selected if z["status"]=="pass"}],
            others=sorted({family(r["case"]) for r in whole.values() if group(r["case"])=="other"}),
            targets=lines)
    if out["ideal"]["targets"]!=out["stage-survival"]["targets"]:
        raise ValueError("relativity preparations differ")
    return dict(edition=sha(RELEASE),csv=hashlib.sha256(data).hexdigest(),preparations=out)


if __name__=="__main__":
    evidence("ledger",ledger())
    verdict("diagnostic")
