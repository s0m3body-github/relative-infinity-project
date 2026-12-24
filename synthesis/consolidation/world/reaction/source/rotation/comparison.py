"""Read the completed rotation experiments together, without rerunning the solver."""
import json
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence, verdict

HERE = Path(__file__).parent
TOL = 1.e-10
FILES = ("results.json", "local_results.json", "boundary_results.json")


def read(name):
    study = json.loads((HERE/name).read_bytes())
    for source, digest in study["sources"].items():
        if sha(HERE/source) != digest:
            raise ValueError(f"source mismatch in {name} for {source}")
    if study["flags"] or not study["tests"]["ok"]:
        raise ValueError(f"unresolved checks in {name}")
    return study


def span(data):
    low = min(data, key=data.get)
    high = max(data, key=data.get)
    return dict(count=len(data), minimum=data[low], maximum=data[high], low=low, high=high)


def local_control(study):
    rows = study["rows"]
    adverse = {k for k in rows if "-old-" in k and "-axis-" not in k}
    if set(study["displaced"]) != adverse:
        raise ValueError("unaccounted displaced profile")
    def partition(keys):
        return {key:span({k:rows[k]["errors"][key] for k in keys}) for key in
                ("path", "angular", "inertia", "continuity", "momentum")}
    return dict(centred=partition(sorted(k for k in rows if "-old-" not in k)),
                axial=partition(sorted(k for k in rows if "-old-axis-" in k)),
                displaced=partition(sorted(adverse)),
                displaced_path_misses=sum(rows[k]["errors"]["path"]>TOL for k in adverse))


def comparison(rows):
    # Each entry is a peak norm over every tick and preparation in one comparison.
    reports = {}
    for i,name in enumerate(("displacement","mechanical")):
        by_change = {}
        for case in ("raw","B","D","both","reverse"):
            values = {k:r[case][i] for k,r in rows.items()}
            out = span(values)
            out["over_tolerance"] = sum(x>TOL for x in values.values())
            if case in ("B","D"):
                out["fraction_remaining"] = span({k:x/rows[k]["raw"][i] for k,x in values.items()})
            by_change[case] = out
        reports[name] = by_change
    return reports


def match(turn,local,rows):
    # A boundary row contains a signed peak. The original release retains its magnitude.
    j = turn["columns"].index("tilted_mechanical")
    unit,short,local_turn = {},{},{}
    direct_only = []
    for k,row in rows.items():
        n,w,shape,place,step,_,mass = k.split("-")
        base = "-".join((n,w,shape,place,"axis",step))
        key = base+"-"+mass
        if key in unit and unit[key] != row["small"]:
            raise ValueError(f"inconsistent unit box {key}")
        unit[key] = row["small"]
        if mass=="0" and (base+"-still") in local["rows"]:
            short[key] = abs(local["rows"][base+"-still"]["signed_peak"]-row["small"])
    for k,row in local["rows"].items():
        if not k.endswith("-still") or k in local["displaced"]:
            continue
        # The original grid used the old placement only for the product profile.
        if "-skew-" in k or "-sphere-old-axis-" in k:
            direct_only.append(k)
            continue
        key = k.removesuffix("-still")+"-0"
        local_turn[k] = abs(row["peak_material_J"]-turn["rows"][key][j])
    return dict(box_vs_turn=span({k:abs(abs(v)-turn["rows"][k][j]) for k,v in unit.items()}),
                box_vs_direct_signed=span(short),direct_vs_turn=span(local_turn)), sorted(direct_only)


def review():
    turn,local,boxes = map(read,FILES)
    rows = boxes["rows"]
    direct = local_control(local)
    controls = comparison(rows)
    overlap,direct_only = match(turn,local,rows)
    flags = [label for label,s in overlap.items() if s["maximum"]>TOL]
    if boxes["remainder"]:
        flags.append("static exchange")
    # These are descriptive counts. A larger domain can either raise or lower the peak.
    peaks = {}
    for shape in ("sphere","product"):
        group = [r for k,r in rows.items() if "-"+shape+"-" in k]
        peaks[shape] = dict(count=len(group),
                            larger=sum(abs(r["large"])>abs(r["small"]) for r in group),
                            smaller=sum(abs(r["large"])<abs(r["small"]) for r in group),
                            sign_change=sum(r["large"]*r["small"]<0 for r in group))
    return dict(sources={k:sha(HERE/k) for k in (*FILES,"comparison.py")},
                tolerance=TOL,flags=flags,overlap=overlap,direct=direct,
                direct_only=direct_only,volume=controls,tilted_peaks=peaks)


if __name__=="__main__":
    result = review()
    evidence("summary",result)
    verdict("gap" if result["flags"] else "diagnostic")
