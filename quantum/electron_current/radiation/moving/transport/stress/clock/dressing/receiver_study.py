"""A signed interval is read only after the physical channel pulse."""
import json
from .spectra import HERE, SOURCES, TAGS, run, tests
from . import readout as r

FILES = SOURCES+[HERE/f for f in ("spectra.py", "spectra.json", "readout.py", "test_readout.py")]
PARTS = ["tests", "inactive"]+[f"{name}-{tag}-{n}-{box}" for n, box in r.GRIDS
                               for tag in TAGS for name in r.CASES]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_readout")
    if part == "inactive":
        return r.inactive()
    name, tag, n, box = part.split("-")
    return r.run(name, tag, int(n), int(box))


def review(rows):
    spectra = json.loads((HERE/"spectra.json").read_bytes())
    forward = json.loads((HERE/"results.json").read_bytes())
    flags, grids, controls, transfer = [], {}, [], {}
    for n, box in r.GRIDS:
        grid = f"{n}-{box}"
        readings = {}
        for tag in TAGS:
            old = spectra["results"][tag]["grids"][grid]
            readings[tag] = {}
            for name, (mode, m) in r.CASES.items():
                sample = rows[f"{name}-{tag}-{grid}"]
                value = sample["dressed"]
                if mode in old:
                    controls.append(abs(old[mode]["beat"]-value))
                readings[tag][name] = dict(dressed=value, sudden=sample["sudden"],
                                            bias=sample["sudden"]-sample["stationary"])
            if abs(readings[tag]["strain"]["dressed"]-readings[tag]["frozen"]["dressed"]) <= .01:
                flags.append("frozen-"+tag+"-"+grid)
        if not readings["left"]["half"]["dressed"] > 0 > readings["right"]["half"]["dressed"]:
            flags.append("flank-"+grid)
        grids[grid] = readings
    if max(controls) >= 1e-5:
        flags.append("metric")
    for tag in TAGS:
        transfer[tag] = {}
        for name, (mode, m) in r.CASES.items():
            samples = [rows[f"{name}-{tag}-{n}-{box}"] for n, box in r.GRIDS]
            a, b, d, e = samples
            row = dict(pitch=d["dressed"]-b["dressed"], volume=e["dressed"]-a["dressed"])
            if mode not in ("half", "lapse", "strain", "frozen"):
                target = forward["results"][tag+"-2"]["groups"][mode]["ratios"][0][int(m == .35)]
                if any(abs(s["mean"]) < 1e-6 for s in samples):
                    raise ValueError("unresolved mean")
                row.update(continuum=target, ratios=[s["dressed"]/s["mean"] for s in samples])
                if abs(row["ratios"][2]-1) <= .01:
                    flags.append("unit-"+tag+"-"+name)
            transfer[tag][name] = row
    raw = [v for k, v in rows.items() if k not in ("tests", "inactive")]
    checks = {k: max(abs(s[k]-s["prediction"]["beat"]) for s in raw)
              for k in ("stationary", "sudden", "dressed")}
    return dict(grids=grids, transfer=transfer, metric=max(controls), checks=checks,
                fringe=min(s["fringe"] for s in raw), balance=max(s["balance"] for s in raw),
                tangent=max(abs(s["analytic"]-s["sudden"]) for s in raw), flags=flags)


if __name__ == "__main__":
    run("interval-readout", PARTS, FILES, evaluate, review)
