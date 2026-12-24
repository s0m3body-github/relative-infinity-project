"""Prepare the published campaign's detector packets for the satellite machines."""

from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path

from rip_queue.client import Client
from rip_queue.data import atomic, save


def fetch(item):
    key, run = item
    raw, headers = Client().request(f"/api/runs/{run}/evidence")
    digest = hashlib.sha256(raw).hexdigest()
    if digest != headers["X-Content-SHA256"]:
        raise ValueError(f"Evidence checksum mismatch for {key}")
    env = json.loads(raw)
    if env["run"]["id"] != run or env["run"]["status"] != "completed":
        raise ValueError(f"Unexpected run for {key}")
    data = env["files"]["matrix-detector.json"]["data"]
    name = f"{data['model']}-{data['energy']:g}"
    if key != "matrix-det-" + name:
        raise ValueError(f"Detector name mismatch for {key}")
    file = name + ".json"
    atomic(OUTPUT / file, raw)
    return file, dict(run=run, sha256=digest)


OUTPUT = Path("build/brain-compute/satellites/inputs")
if __name__ == "__main__":
    campaign = json.loads(Path("repo/continuity/matrix-exchange-runs.json").read_bytes())
    with ThreadPoolExecutor(max_workers=5) as pool:
        manifest = dict(pool.map(fetch, sorted(campaign["groups"]["matrix-detectors"]["jobs"].items())))
    save(OUTPUT / "manifest.json", manifest)
