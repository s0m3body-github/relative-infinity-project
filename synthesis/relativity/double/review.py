"""One local reproduction. Keep the 261-case primary register unchanged."""

import csv
import hashlib
import json
from collections import Counter
from . import orbit as o, study as s
from ..parity.audit import LABELS, ROOT
from simulator import job_budget


def save(name, data):
    dest = s.BUILD / (name + ".json")
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, sort_keys=True, allow_nan=False, indent=2) + "\n")
    tmp.replace(dest)


def ledger(prep):
    with (ROOT / "simulator/measurement-results.csv").open() as f:
        rows = {r["case"]: r for r in csv.DictReader(f) if r["preparation"] == prep}
    source = (s.BUILD / ("parity-" + prep + ".json")).read_bytes()
    obj = json.loads(source)
    if obj["preparation"] != prep or len(rows) != obj["cases"]:
        raise ValueError("wrong preparation")
    wanted = {
        k
        for k, r in rows.items()
        if r["reference_family"] in LABELS and r["reference_verdict"] == "PASS"
    }
    targets = [
        t for t in obj["targets"] if rows[t["case"]]["reference_family"] in LABELS
    ]
    cases = {t["case"]: t for t in targets if t["scope"] == "case"}
    if cases.keys() != wanted:
        raise ValueError("missing case")
    return dict(
        sha256=hashlib.sha256(source).hexdigest(),
        case_counts=dict(Counter(t["status"] for t in cases.values())),
        component_counts=dict(
            Counter(t["status"] for t in targets if t["scope"] == "component")
        ),
        unverified_common_law=sorted(wanted),
        replacements={k: t["replay"] for k, t in cases.items() if t["replay"]},
        targets=targets,
    )


def reference():
    settings = {
        "full": {},
        "truncated": o.TRUNCATED,
        "no_spin": dict(spin=0),
        "no_transport": dict(transport=0),
        "no_current": dict(current=0),
        "no_second": dict(second=0),
        "no_loss": dict(loss=0),
        "no_mass_function_correction": dict(mf=0),
        "no_wave_correction": dict(wave=0),
        "leading": dict(spin=0, second=0, loss=0, wave=0, mf=0),
    }
    return dict(
        campaigns={
            source: s.describe(1.28, o.solve(1.28, **o.controls(source)))
            for source in ("kramer", "hu", "common")
        },
        omissions={
            key: s.describe(1.28, o.solve(1.28, **o.controls("common"), **opts))
            for key, opts in settings.items()
        },
        geometry={
            str(x): s.describe(1.28, o.solve(1.28, angle=x))
            for x in (0.01, 0.29, 0.501, 0.55, 0.65, 0.75, 0.9, 1.6, 1.9, 2.9)
        },
        blind=s.inverse(1.28),
        bounds=o.spin_bounds(),
        eclipse=o.eclipse_geometry(),
    )


def local():
    job_budget.enter()
    s.BUILD.mkdir(exist_ok=True, parents=True)
    save("reference", reference())
    for prep in ("ideal", "stage-survival"):
        save("register-" + prep, ledger(prep))
    packets = []
    for law, shape, radius in s.GRID:
        key = f"{law}-{shape}-{radius}"
        row = s.trial(law, shape, radius)
        save(key, row)
        packets.append((dict(law=law, shape=shape, radius=radius), {"orbit.json": row}))
    result = s.reduce(packets)
    save("local-orbit", result)
    print(json.dumps(result["summary"]["all"], indent=2))


if __name__ == "__main__":
    local()
