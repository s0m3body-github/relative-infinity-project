"""Submit low-wave checks, complete J=0..112 curves and offline reductions."""

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys
from .client import Client
from .data import save
from .shape_energy_scan import ARCHIVED, ENERGIES, GROUPS, HIGH, LOW


def submit(revision, path):
    archive = json.loads(Path("repo/continuity/matrix-exchange-runs.json").read_bytes())["groups"]
    detectors = archive["matrix-detectors"]["jobs"]
    waves = archive["matrix-waves"]["jobs"]
    receipt = json.loads(path.read_bytes()) if path.exists() else dict(revision=revision,jobs={})
    if receipt["revision"]!=revision:
        raise ValueError("Submission revision differs from saved receipt")
    jobs = receipt["jobs"]

    def stage(specs):
        def post(t):
            name,recipe,params,deps = t
            job = Client().json("/api/runs",dict(recipe=recipe,revision=revision,parameters=params,
                                after=deps,key=f"eight-scan-{revision}-{name}"))
            return name,job["id"]
        with ThreadPoolExecutor(max_workers=5) as pool:
            for name,run in pool.map(post,[s for s in specs if s[0] not in jobs]):
                jobs[name] = run
                save(path,receipt)

    def detectors_at(groups):
        pending,reads = [],[]
        for m,e in groups:
            key = "matrix-det-"+m+"-"+e
            archived = key in detectors
            ids = []
            for j in range(3):
                name = f"low-{m}-{e}-{j}"
                recipe = LOW[1] if m=="12" else LOW[2] if m in ("angular","radial") and j==2 else LOW[0]
                pending.append((name,recipe,dict(model=m,energy=e,j=j,source="archive" if archived else "fresh"),
                                [waves[f"matrix-{m}-{e}-{j}"]] if archived else []))
                ids.append(name)
            if not archived:
                for b,js in enumerate(GROUPS):
                    name = f"high-{m}-{e}-{b}"
                    recipe = HIGH[2] if js[0]<=4 else HIGH[1] if js[0]<=32 else HIGH[0]
                    pending.append((name,recipe,dict(model=m,energy=e,block=b),[]))
                    ids.append(name)
            reads.append((m,e,archived,ids))
        stage(pending)
        stage([(f"read-{m}-{e}", "hydrogen-energy-archive" if archived else "hydrogen-energy-counts",
                dict(model=m,energy=e),[jobs[k] for k in ids]+([detectors[f"matrix-det-{m}-{e}"]] if archived else []))
               for m,e,archived,ids in reads])

    # Give early queue positions to the two measured anchors and one complete new curve.
    priority = [(m,e) for e in ("54.4","50") for m in ("34","36")]
    detectors_at(priority)
    detectors_at([("34","54.35")])
    other = [tuple(k.removeprefix("matrix-det-").split("-")) for k in detectors]
    detectors_at([t for t in other if t not in priority])
    for e in ENERGIES:
        if e not in ARCHIVED:
            detectors_at([(m,e) for m in ("34","36") if (m,e)!=("34","54.35")])
    stage([(f"summary-{m}","hydrogen-energy-summary",dict(model=m),
            [jobs[f"read-{m}-{e}"] for e in ENERGIES]) for m in ("34","36")])


if __name__ == "__main__":
    submit(sys.argv[1],Path(sys.argv[2]))
