"""Transfer the six earlier fits to every scheduled offset with fixed weights."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
from pathlib import Path
import numpy as np
from . import finite_replay as fr
from .data import save, sha
from .g_return import jsonable

ROOT = Path("build/causal-return")
OLD = fr.ROOT
st = fr.st
CASES = {
    "finite": "finite/free/both",
    "combined": "all/free/both",
    "direct": "williams/direct/both",
    "omit-finite": "finite/merged/both",
    "omit-combined": "all/merged/both",
    "omit-direct": "all/williams/both",
}


def source(k):
    return OLD / (
        "without" if k.startswith("omit-") else "williams" if k == "direct" else ""
    )


def read(path):
    return json.loads(path.read_bytes())


def original():
    late = read(OLD / "sector.json")["late"]
    records = {}
    for k, name in CASES.items():
        f = source(k)
        r = read(f / "replay.json")
        if r["source"] != sha(f / "transfer.json"):
            raise ValueError("Changed fit")
        entry = r["tests"][name]
        entry["fresh"].update(
            read(f / "late.json")["tests"][name]
            if f.name == "without"
            else {a: b["tests"][name] for a, b in late.items()}
        )
        records[k] = entry
    return records


def study():
    records = original()
    events = {i: (g, args) for t in records.values() for i, w, g, args in t["events"]}
    cat = fr.catalog()
    for i, (g, args) in events.items():
        if g != cat[i][0] or list(cat[i][1]) != args:
            raise ValueError("Different event order")
    out = dict(
        code=sha(__file__),
        sources={k: sha(source(k) / "replay.json") for k in CASES},
        reports={},
        checked=0,
        maximum=0.0,
        tests={k: {} for k in CASES},
    )
    for key, d, digest in fr.fresh(st.p.ds.sw.Model(st.h.LIVE), ROOT):
        out["reports"][key] = digest
        y = {i: d.counts(*fr.scatter(d.packets, event)) for i, event in events.items()}
        for name, t in records.items():
            a = st.h.read(sum(w * y[i] for i, w, *_ in t["events"]))
            before = t["fresh"].get(key)
            if before:
                err = np.max(abs(a["counts"] - np.array(before["counts"])))
                if err >= 2.0e-10 or before["missed"] != a["missed"]:
                    raise ArithmeticError("Offset replay changed")
                out["maximum"] = max(err, out["maximum"])
                out["checked"] += 1
            out["tests"][name][key] = a
        print(
            key,
            [
                out["tests"][k][key]["original" if "direct" in k else "merged"]
                for k in CASES
            ],
            flush=True,
        )
        save(ROOT / "offsets.json", jsonable(out))
    if len(out["reports"]) != 32 or out["checked"] != 156:
        raise ValueError("Incomplete offset panel")


if __name__ == "__main__":
    study()
