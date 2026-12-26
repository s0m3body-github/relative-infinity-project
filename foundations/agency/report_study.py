"""Retrospective checks. Separate original PCI from the later PCIst."""
from pathlib import Path
from . import reports as r
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-reports"
FILES = [*(D / p for p in ["reports.json","report-protocol.md","reports.py","test_reports.py"]),
         f"rip_queue/studies/{NAME}.json", f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]

PARTS = ["tests","contrast"]+[f"{k}-{i}" for k in ("pcist","lzc") for i in (3,5,32)]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_reports")
    if part=="contrast":
        data = r.read()
        a = data["contrast_2015"]
        z = data["labels"]
        if sum(z[k] for k in ("yes","no","unknown"))!=z["total"]:
            raise ValueError("Missing awakening")
        gap = a["ketamine"][1]-max(a[k][2] for k in ("propofol","xenon"))
        return dict(range_gap=gap, reports=z, flags=[])
    name, error = part.split("-")
    return r.panel(name, int(error))


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Partial retrieval")
    return dict(tests=rows["tests"]["tests"], selected_minima={
        part:rows[part]["minimum"] for part in PARTS[2:]}, flags=[])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
