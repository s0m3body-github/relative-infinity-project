"""One job per participant. Apply the conditional labels only at reduction."""
from collections import Counter
import json
from hashlib import sha256
from pathlib import Path
from rip_queue.science import dataset
from .batch import ROOT, submit, tests
from .prepare import SLICES
from .screen import common, evaluate_pair, recording, sensitivity, summarize

MANIFEST = json.loads((ROOT/"files.json").read_text())
PARTS = sorted(MANIFEST["episodes"])


def read(person, root):
    valid, exclusions = {}, {}
    for key, spec in MANIFEST["files"].items():
        if not key.startswith(person+"."):
            continue
        name = key.split(".")[1]
        if "short_bytes" in spec:
            exclusions[name] = "short"
            continue
        data = (root/SLICES/(key+".bin")).read_bytes()
        if sha256(data).hexdigest() != spec["raw"]:
            raise ValueError("input digest")
        row = recording(data)
        if row is None:
            exclusions[name] = "invalid"
        else:
            valid[name] = row
    return dict(flags=[], valid=valid, exclusions=exclusions)


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.through.test_screen","foundations.agency.test_reports")
    return read(k, dataset("agency-eeg"))


def review(rows):
    flags = []
    labels = MANIFEST["conditional_keys"]
    valid = {p:rows[p]["valid"] for p in PARTS}
    losses = Counter(k for p in PARTS for k in rows[p]["exclusions"].values())
    sessions = Counter(k[:2] if k in ("EC","EO") else k[:-1] for z in valid.values() for k in z)
    if sum(sessions.values())+sum(losses.values()) != len(MANIFEST["files"]):
        flags.append("missing files")
    def columns(ms, key):
        return {p:{k:v[ms][key] for k,v in z.items()} for p,z in valid.items()}
    def mismatches(task):
        return sorted([MANIFEST["episodes"][p],sum(k[:-1]==task for k in z)]
                      for p,z in valid.items() if MANIFEST["episodes"][p]!=sum(k[:-1]==task for k in z))
    main = columns("20","score")
    summaries = {ms+"_"+key:summarize(columns(ms,key),labels)
                 for ms in ("20","40")
                 for key in ("fp","pf","adjusted_fp","adjusted_pf","score","entropy")}
    return dict(flags=flags, tests=rows["tests"]["tests"], included=len(PARTS),
                episodes=sum(MANIFEST["episodes"].values()), losses=losses,
                records=sessions, script=Counter(labels.values()),
                unmatched={task:mismatches(task) for task in ("sed","sed2")},
                common=evaluate_pair(*common()), scores=summaries, sensitivity=sensitivity(main,labels))


if __name__ == "__main__":
    submit("throughscreen", PARTS, ["prepare.py","files.json","screen.py","test_screen.py",
                                    "../../../rip_queue/datasets/agency-eeg.sha256",
                                    "../reports.py","../test_reports.py"],evaluate,review)
