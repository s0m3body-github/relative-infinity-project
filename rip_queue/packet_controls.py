"""Reimpose the unchanged incident-energy and independent calibration controls."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)
import json
from pathlib import Path
import numpy as np
from . import packet_study as st, packet_joint as joint, packet_screen as scan
from . import packet_threshold as pt
from .data import save, sha
from .g_return import jsonable

KEYS = (
    "34-100",
    "36-100",
    "34-50",
    "36-50",
    "34-54",
    "36-54",
    "34-16.5",
    "36-16.5",
    "34-30",
    "36-30",
)


def controls(root):
    m = st.p.ds.sw.Model(st.h.LIVE)
    old, g = joint.original()
    dest = root / "controls"
    dest.mkdir(exist_ok=True, parents=True)
    metadata = dict(
        code=sha(__file__), direct=sha(st.p.__file__), batch=sha(st.__file__), files={}
    )
    for key in KEYS:
        file = dest / (key + ".npy")
        d = st.detector(m, key)
        old_counts = []
        for event in old:
            delta, rel, _ = st.p.scatter(d.packets, *event)
            old_counts.append(d.counts(delta, rel))
        parts = [np.stack(old_counts)]
        for coupled, folder in [(False, root), (True, root / "coupled")]:
            with np.load(folder / "nominal/34-100.npz") as data:
                if key == "34-100":
                    parts.append(data["counts"])
                else:
                    parts.append(
                        st.evaluate(d, data["spec"], coupled=coupled)["counts"]
                    )
        y = np.concatenate(parts)
        np.save(file, y)
        metadata["files"][key] = sha(file)
        save(dest / "manifest.json", metadata)
        print(key, y.shape, flush=True)


def extra(root):
    info = json.loads((root / "controls/manifest.json").read_bytes())
    for name in KEYS:
        file = root / "controls" / (name + ".npy")
        if sha(file) != info["files"][name]:
            raise ValueError("Altered controls")
        y = np.load(file)
        energy = name.split("-")[1]
        rows = st.p.ds.rows()[energy]
        for j, r in enumerate(rows):
            if (energy == "100" and j < 25) or r["priority"]:
                n, d = y[:, j].T
                if min(d) <= 0:
                    raise ValueError("Invalid denominator")
                yield name + f"/{j}", n - r["lower"] * d, r["upper"] * d - n


if __name__ == "__main__":
    controls(st.ROOT)
