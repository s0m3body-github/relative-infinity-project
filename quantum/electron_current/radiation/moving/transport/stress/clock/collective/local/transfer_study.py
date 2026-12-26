"""Audit the new and transferred launches on all receiving compositions."""
import json
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .copies_study import HERE, FILES as EARLIER
from .pump_study import FILES as PUMP
from .uniform_study import FILES as SPRING
from . import transfer as t

FILES = [*EARLIER, *PUMP, *SPRING, *(HERE/f for f in ("copies_study.py", "pump_study.py",
          "uniform_study.py", "loads.json", "retuned.json", "parity.json", "transfer.md",
          "transfer-push.json", "transfer.py", "test_transfer.py"))]
NEW = [f"transfer-{k}-{v}-{j}-{n}" for k in ("local", "internal") for v in ("free", "shared")
       for j in (0, 1) for n in (16, 32)]
OLD = [f"saved-{k}-{v}-{int(k == 'local')}-layer-16-{n}" for k in ("local", "internal")
       for v in ("free", "shared") for n in (16, 32)]
OLD.extend(f"saved-local-shared-1-{p}-{d}-32" for p in ("layer", "patch") for d in (0, 2, 8, 16)
           if p != "layer" or d != 16)
ORDERS = (1152, 1536)
PARTS = ["tests", "control"]+[f"{s}-{q}" for s in NEW+OLD for q in ORDERS]


def evaluate(part):
    if part in ("control", "tests"):
        return tests(__package__+(".test_copies" if part == "control" else ".test_transfer"))
    key, q = part.rsplit("-", 1)
    q = int(q)
    if key in NEW:
        _, kind, tag, j, n = key.split("-")
        source = t.launch(kind, tag, int(j), int(n))
    else:
        source = json.loads((HERE/"loads.json").read_bytes())["results"][key[6:]]
    rows = [t.measure(source, i, q) for i in range(3)]
    # Retain deployed field histories once. Saved launches remain pinned.
    if q != max(ORDERS) or key in OLD:
        del source["field"]
    flags = []
    if source["defect"] >= 1e-8:
        flags.append("work")
    for i, r in enumerate(rows):
        if r["common_error"] >= 1e-5:
            flags.append("common-"+str(i))
        if max(max(abs(np.subtract(r["joint"], r[tag]))) for tag in ("diagonal", "matched")) >= 1e-6:
            flags.append("read-"+str(i))
    return dict(order=q, source=source, readings=rows, flags=flags)


def review(rows):
    flags, comparison = [], {}
    def get(key, q=1536):
        return rows[f"{key}-{q}"]
    for tag in ("free", "shared"):
        group = [k for k in NEW if tag in k and k.endswith("-32")]
        readings = [r for k in group for r in get(k)["readings"]]
        comparison[tag] = dict(
            work=[get(k)["source"]["work"] for k in group],
            departure=max(max(abs(np.subtract(r["joint"], r["mechanical"]["mean"]))) for r in readings),
            beat=max(max(abs(np.subtract(r["joint"], r["mechanical"]["beat"]))) for r in readings),
            late=max(abs(r["joint"][-1]-r["mechanical"]["mean"][-1]) for r in readings),
            common=max(r["common_error"] for r in readings),
            pitch=max(max(abs(np.subtract(r["joint"], s["joint"]))) for k in group
                      for r, s in zip(get(k)["readings"], get(k[:-2]+"16")["readings"])))
    example = get("transfer-local-shared-1-32")["readings"][2]
    selected = {k: get(k)["readings"][2]["joint"] for k in NEW+OLD
                if "local-shared-1-" in k and k.endswith("-32")}
    if any(selected[k][-1] >= 0 for k in ("transfer-local-shared-1-32",
            "saved-local-shared-1-patch-16-32", "saved-local-shared-1-layer-16-32")):
        flags.append("sign")
    if comparison["free"]["departure"] <= .01 or comparison["shared"]["departure"] < 1e-8:
        flags.append("difference")
    grid = max(max(abs(np.subtract(r["joint"], s["joint"]))) for k in NEW+OLD
               for r, s in zip(get(k)["readings"], get(k, 1152)["readings"]))
    time = max(max(abs(np.subtract(r["joint"], r["half"]))) for k in NEW+OLD for r in get(k)["readings"])
    return dict(comparison=comparison, selected=selected, shots=example["shots"], grid=grid, time=time,
                flags=flags)


if __name__ == "__main__":
    run("scale-transfer", PARTS, FILES, evaluate, review)
