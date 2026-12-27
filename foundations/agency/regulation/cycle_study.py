"""Audit the endpoint, retained history and closed returns on the same contacts."""
from collections import Counter
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import cycle as c
from ..boundaries.contacts_study import FILES as PRIOR

D = Path(__file__).parent
FILES = [*PRIOR, *(D/f for f in ("__init__.py", "protocol.md", "forecast-push.json", "cycle.py",
         "test_cycle.py", "../boundaries/contacts_study.py", "../boundaries/issued/contacts.json")),
         f"rip_queue/studies/agency-cycle.json", f"rip_queue/recipes/agency-cycle-run.json",
         f"rip_queue/recipes/agency-cycle-score.json"]
PARTS = ["tests", *(f"right-{i}" for i in range(64))]
COLUMNS = ["snapshot", "transcript", *c.MODES, "error_pairs", "incoming_pairs"]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_cycle", __package__.rsplit(".", 1)[0]+".boundaries.test_contacts")
    return c.group(int(part.split("-")[1]))


def review(rows):
    flags, totals, joint = [], {}, Counter()
    def entry(r, l, h):
        return rows[f"right-{r}"]["cases"][6*l+h-1]
    for h in range(1, 7):
        sample = [entry(r, l, h) for r in range(64) for l in range(64)]
        report = {name: dict(Counter(v[i] for v in sample)) for i, name in enumerate(COLUMNS[:5])}
        report["agreement"] = {f"{COLUMNS[i]}-{COLUMNS[j]}": sum(v[i] == v[j] for v in sample)
                               for i, j in ((0, 2), (1, 2), (0, 3), (1, 3), (2, 3))}
        if any(v[4] != "1234" for v in sample):
            flags.append([h, "constant gate"])
        joint.update("/".join(v[:4]) for v in sample)
        totals[h] = report
    return dict(flags=flags, columns=COLUMNS, horizons=totals, joint=dict(joint), cases=sum(joint.values()),
                tests=rows["tests"]["tests"], examples={f"{r}-{l}": [entry(r, l, h) for h in range(1, 7)]
                                                       for r, l in ((0, 0), (63, 0), (63, 63))})


if __name__ == "__main__":
    run("agency-cycle", PARTS, FILES, evaluate, review)
