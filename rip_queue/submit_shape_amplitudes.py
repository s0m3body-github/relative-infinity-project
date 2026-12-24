"""Submit the 12-orbital control and two extended targets to Brain."""

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys
from .client import Client
from .data import save
from .shape_amplitudes import jobs


def main(revision, out):
    parents = json.loads(Path("repo/continuity/matrix-exchange-runs.json").read_bytes()
                         )["groups"]["matrix-detectors"]["jobs"]
    manifest = json.loads(out.read_bytes()) if out.exists() else dict(revision=revision, jobs={})
    if manifest["revision"] != revision:
        raise ValueError("Receipt belongs to another revision")
    def submit(item):
        key, model, mask, spin, panel, shard = item
        p = dict(model=model, mask=mask, spin=spin, panel=panel, shard=shard)
        r = Client().json("/api/runs", dict(recipe="hydrogen-shape-amplitudes", revision=revision,
                          key=f"amplitude-{revision}-{key}", parameters=p,
                          after=[parents[f"matrix-det-{model}-54.4"]]))
        return key, r["id"]
    specs = []
    for mask, spin, panel, shard in sorted(jobs(), key=lambda j:(j[3],-j[0])):
        for model in ("12","angular","radial"):
            key = f"{model}-{mask}-{spin}-{panel}-{shard}"
            if key not in manifest["jobs"]:
                specs.append((key,model,mask,spin,panel,shard))
    with ThreadPoolExecutor(max_workers=5) as pool:
        for key, run in pool.map(submit, specs):
            manifest["jobs"][key] = run
            save(out, manifest)
    print(len(manifest["jobs"]), "accepted", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]))
