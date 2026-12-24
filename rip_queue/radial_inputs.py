"""Reconstruct full collision waves before any proposed secondary interaction."""

import json
from pathlib import Path
import numpy as np

from . import g_return, replay_g_return, encounter_forecast
from .backward_ladder import values
from .data import save, sha
from .interior_intervals import decode
from .orbital_shape import raw_target
from .parallel_reductions import verified_steps
from .satellite_hydrogen import packet
from .withheld_wave import INPUTS

ROOT = Path("build/brain-compute/radial-2683de1")
ALL = (16.5, 30.0, 50.0, 54.0, 54.4, 100.0)


def archived_thirty(paths):
    jobs = {34: [], 36: []}
    provenance = {}
    for path in paths:
        d = json.loads(path.read_bytes())
        run = d["run"]
        p = run["parameters"]
        if float(p["energy"]) != 30:
            continue
        if run["status"] != "completed" or not verified_steps(run, d["receipts"]):
            raise ValueError("Unverified 30 eV source")
        record = d["files"]["forecast-waves.json"]["data"]
        jobs[int(p["atom"])].append((p, {"forecast-waves.json": record}))
        provenance[run["id"]] = sha(path)
    return {
        str(n): encounter_forecast.reconstruct(n, 30.0, entries, raw=True)[0]
        for n, entries in jobs.items()
    }, provenance


def build():
    packets = {}
    paths = (ROOT / "old-forecasts.txt").read_text().splitlines()
    thirty, old = archived_thirty(map(Path, paths))
    low, high, checks = replay_g_return.collect(replay_g_return.WORK)
    previous = json.loads(
        Path("repo/continuity/hydrogen-phase-tests.json").read_bytes()
    )
    for name, r in checks["receipts"].items():
        if previous["wave_inputs"][r["host"]][name] != r["sha256"]:
            raise ValueError("Different incident calculation")
    for e in ALL:
        for atom in ("34", "36", "12", "g2"):
            if (atom, e) in (("12", 30.0), ("g2", 54.0)):
                continue
            d = packet("34" if atom == "g2" else atom, e, INPUTS)
            if atom == "g2":
                parts = g_return.high_columns(high[e], e)
                for j in range(3):
                    parts[str(j)] = {
                        "columns": low[e, j]["models"]["g2"]["coulomb"]["columns"]
                    }
                run = dict(
                    settings={"lmax": 112},
                    target=low[e, 0]["target"],
                    partials={str(e): parts},
                )
                prior = previous["native"][str(e)]["coulomb"]["native"]["predictions"]
                np.testing.assert_allclose(
                    values(run, e, d["rows"])[1], prior, rtol=0, atol=1e-8
                )
            else:
                run = thirty[atom] if e == 30 else raw_target(int(atom), e)
                actual = replay_g_return.detector(run, d["rows"], atom, e)
                np.testing.assert_allclose(
                    decode(actual["base"]), decode(d["base"]), rtol=0, atol=1e-7
                )
            if set(map(int, run["partials"][str(e)])) != set(range(113)):
                raise ValueError("Missing sector")
            packets[f"{atom}-{e:g}"] = dict(energy=e, rows=d["rows"], run=run)
            print(atom, e, flush=True)
    save(ROOT / "inputs.json", g_return.jsonable(packets))
    save(
        ROOT / "sources.json",
        dict(
            thirty=old,
            detectors=sha(INPUTS / "manifest.json"),
            prior=sha("repo/continuity/hydrogen-phase-tests.json"),
            inputs=sha(ROOT / "inputs.json"),
        ),
    )


if __name__ == "__main__":
    build()
